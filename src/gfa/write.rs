//! Output from a [`Gfa`]: subgraphs written line for line from the input,
//! and the sequences that paths spell, streamed with no copy of the graph.
//!
//! ```
//! use gfatk::{gfa::write, Gfa, Orientation};
//!
//! let gfa = Gfa::from_bytes(b"S\ta\tAAAACC\nS\tb\tCCGGTT\nL\ta\t+\tb\t+\t2M\n")?;
//! let lookup = gfa.link_lookup()?;
//! let (a, b) = (gfa.id(b"a").unwrap(), gfa.id(b"b").unwrap());
//! let mut out = Vec::new();
//! let steps = [(a, Orientation::Forward), (b, Orientation::Forward)];
//! write::path_sequence(&gfa, &lookup, steps.into_iter().map(Ok), &mut out)?;
//! assert_eq!(out, b"AAAACCGGTT\n");
//! # Ok::<(), gfatk::Error>(())
//! ```

use super::{
    fields, lines, path_steps, show, walk_steps, Gfa, LinkLookup, Orientation, SegmentId,
    SegmentSet,
};
use crate::error::{Error, ErrorKind, Result};
use crate::utils::write_reverse_complement;
use std::io::Write;

/// Lines [`subgraph`] left out because only part of them was in the
/// subgraph, or because gfatk doesn't know their type.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Dropped {
    /// P lines with segments both inside and outside the subgraph.
    pub paths: usize,
    /// W lines with segments both inside and outside the subgraph.
    pub walks: usize,
    /// Lines of other types (comments are dropped without counting).
    pub other: usize,
}

/// Of a P or W line's steps: whether any, and whether all, are kept.
fn kept<'s>(
    gfa: &Gfa,
    keep: &SegmentSet,
    steps: impl Iterator<Item = Result<(&'s [u8], Orientation)>>,
) -> Result<(bool, bool)> {
    let (mut any, mut all) = (false, true);
    for step in steps {
        let (name, _) = step?;
        if keep.contains(gfa.id_or_err(name)?) {
            any = true;
        } else {
            all = false;
        }
    }
    Ok((any, all))
}

/// Write, byte for byte, the lines of `gfa` that lie within `keep`: H
/// lines, the S lines of kept segments, L and C lines between two kept
/// segments, and P and W lines all of whose segments are kept. Paths and
/// walks only partly in the subgraph, comments, and lines of other types
/// are left out, and counted.
pub fn subgraph(gfa: &Gfa, keep: &SegmentSet, out: &mut impl Write) -> Result<Dropped> {
    let links = gfa.links();
    let (mut segment, mut link) = (0u32, 0usize);
    let mut dropped = Dropped::default();
    for line in lines(gfa.bytes()) {
        let b = line.bytes;
        let at = |e: Error| e.at_line(line.number);
        let missing = |what: &str| Error::parse(line.number, what.to_string());
        let write = match b {
            [b'H', b'\t', ..] | [b'H'] => true,
            [b'S', b'\t', ..] => {
                segment += 1;
                keep.contains(SegmentId(segment - 1))
            }
            [b'L', b'\t', ..] => {
                let l = links[link];
                link += 1;
                keep.contains(l.from()) && keep.contains(l.to())
            }
            [b'C', b'\t', ..] => {
                let mut f = fields(b).skip(1);
                let container = f
                    .next()
                    .ok_or_else(|| missing("a C line without its container"))?;
                let contained = f
                    .nth(1)
                    .ok_or_else(|| missing("a C line without its contained segment"))?;
                keep.contains(gfa.id_or_err(container).map_err(at)?)
                    && keep.contains(gfa.id_or_err(contained).map_err(at)?)
            }
            [b'P', b'\t', ..] => {
                let list = fields(b)
                    .nth(2)
                    .ok_or_else(|| missing("a P line without its segment list"))?;
                let (any, all) = kept(gfa, keep, path_steps(list)).map_err(at)?;
                dropped.paths += usize::from(any && !all);
                all
            }
            [b'W', b'\t', ..] => {
                let walk = fields(b)
                    .nth(6)
                    .ok_or_else(|| missing("a W line without its walk (7th field)"))?;
                let (any, all) = kept(gfa, keep, walk_steps(walk)).map_err(at)?;
                dropped.walks += usize::from(any && !all);
                all
            }
            [] | [b'#', ..] => false,
            _ => {
                dropped.other += 1;
                false
            }
        };
        if write {
            out.write_all(b)?;
            out.write_all(b"\n")?;
        }
    }
    Ok(dropped)
}

/// Write `seq` read on strand `orient`, without its first `skip` bases
/// (as read on that strand).
pub fn oriented(seq: &[u8], orient: Orientation, skip: usize, out: &mut impl Write) -> Result<()> {
    if skip > seq.len() {
        return Err(Error::invalid(format!(
            "An overlap of {skip} bases is longer than the {} base segment it overlaps",
            seq.len()
        )));
    }
    match orient {
        Orientation::Forward => out.write_all(&seq[skip..])?,
        Orientation::Backward => write_reverse_complement(&seq[..seq.len() - skip], out)?,
    }
    Ok(())
}

/// Write the sequence spelled by walking `steps` through `gfa`, and a
/// newline: the first segment in full, then each next one without the
/// bases its link overlaps the one before by. Each pair of steps must be
/// joined by a link, written either way round.
pub fn path_sequence(
    gfa: &Gfa,
    lookup: &LinkLookup,
    steps: impl Iterator<Item = Result<(SegmentId, Orientation)>>,
    out: &mut impl Write,
) -> Result<()> {
    let mut previous: Option<(SegmentId, Orientation)> = None;
    for step in steps {
        let (id, orient) = step?;
        let skip = match previous {
            None => 0,
            Some((p, p_orient)) => {
                let link = lookup.get(p, p_orient, id, orient).ok_or_else(|| {
                    Error::new(
                        ErrorKind::MissingLink,
                        format!(
                            "This link: {}{}|{}{} - does not occur in the input GFA. Perhaps re-consider the input path?",
                            show(gfa.name(p)),
                            p_orient,
                            show(gfa.name(id)),
                            orient
                        ),
                    )
                })?;
                gfa.overlap_of(link)?
            }
        };
        oriented(gfa.seq(id), orient, skip, out).map_err(|e| {
            Error::new(
                e.kind(),
                format!(
                    "Writing segment {}{orient}: {}",
                    show(gfa.name(id)),
                    e.message()
                ),
            )
        })?;
        previous = Some((id, orient));
    }
    out.write_all(b"\n")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use Orientation::{Backward as B, Forward as F};

    const GFA: &[u8] = b"H\tVN:Z:1.1\n\
# a comment\n\
S\ta\tAAAACC\n\
S\tb\tCCGGTT\n\
S\tc\tTTA\n\
L\ta\t+\tb\t+\t2M\n\
L\tb\t+\tc\t+\t2M\n\
C\ta\t+\tc\t+\t1\t3M\n\
P\tab\ta+,b+\t2M\n\
P\tabc\ta+,b+,c+\t*\n\
W\tsample\t1\tchr\t0\t6\t>a>b\n";

    fn id(i: u32) -> SegmentId {
        SegmentId(i)
    }

    #[test]
    fn test_subgraph_keeps_lines_inside_and_counts_the_rest() {
        let gfa = Gfa::from_bytes(GFA).unwrap();
        let mut out = Vec::new();
        let keep = SegmentSet::from_mask(vec![true, true, false]);
        let dropped = subgraph(&gfa, &keep, &mut out).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "H\tVN:Z:1.1\nS\ta\tAAAACC\nS\tb\tCCGGTT\nL\ta\t+\tb\t+\t2M\nP\tab\ta+,b+\t2M\nW\tsample\t1\tchr\t0\t6\t>a>b\n"
        );
        assert_eq!(
            dropped,
            Dropped {
                paths: 1,
                walks: 0,
                other: 0
            }
        );
    }

    #[test]
    fn test_subgraph_says_what_a_short_line_lacks() {
        let gfa = Gfa::from_bytes(b"S\ta\tA\nW\ts\t1\tc\t0\t1\n").unwrap();
        let e = subgraph(&gfa, &SegmentSet::full(1), &mut Vec::new()).unwrap_err();
        assert_eq!(
            e.to_string(),
            "Line 2: a W line without its walk (7th field)"
        );
    }

    #[test]
    fn test_path_sequence_trims_overlaps_on_either_strand() {
        let gfa = Gfa::from_bytes(GFA).unwrap();
        let lookup = gfa.link_lookup().unwrap();
        let mut out = Vec::new();
        let steps = [(id(0), F), (id(1), F), (id(2), F)].map(Ok);
        path_sequence(&gfa, &lookup, steps.into_iter(), &mut out).unwrap();
        assert_eq!(out, b"AAAACCGGTTA\n");
        // the same path read on the other strand, through the links' reverse complements
        let mut out = Vec::new();
        let steps = [(id(2), B), (id(1), B), (id(0), B)].map(Ok);
        path_sequence(&gfa, &lookup, steps.into_iter(), &mut out).unwrap();
        assert_eq!(out, b"TAACCGGTTTT\n");
        let steps = [(id(0), F), (id(2), F)].map(Ok);
        let e = path_sequence(&gfa, &lookup, steps.into_iter(), &mut Vec::new()).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::MissingLink);
    }
}
