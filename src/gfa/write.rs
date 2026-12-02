//! Output from a [`Gfa`]: subgraphs written line for line from the input,
//! and the sequences that paths spell, streamed with no copy of the graph.

use super::{fields, lines, show, Gfa, LinkLookup, Orientation};
use crate::utils::write_reverse_complement;
use anyhow::{bail, Context, Result};
use std::io::Write;

/// Lines [`write_subgraph`] left out because only part of them was in the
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

impl Dropped {
    /// Say on STDERR what was left out, if anything.
    pub fn report(&self) {
        if self.paths + self.walks > 0 {
            eprintln!(
                "[-]\tLeft out {} path(s) (P) and {} walk(s) (W) that leave the subgraph.",
                self.paths, self.walks
            );
        }
        if self.other > 0 {
            eprintln!(
                "[-]\tLeft out {} line(s) of a type gfatk doesn't read.",
                self.other
            );
        }
    }
}

/// The steps of a P line's segment list, `a+,b-,...`.
pub fn path_steps(list: &[u8]) -> impl Iterator<Item = Result<(&[u8], Orientation)>> {
    list.split(|&b| b == b',').map(|step| match step {
        [name @ .., o] if !name.is_empty() => match Orientation::from_byte(*o) {
            Some(o) => Ok((name, o)),
            None => bail!("Path step {} doesn't end in + or -", show(step)),
        },
        _ => bail!("Empty or one-character path step {}", show(step)),
    })
}

/// The steps of a W line's walk, `>a<b...`.
pub fn walk_steps(walk: &[u8]) -> impl Iterator<Item = Result<(&[u8], Orientation)>> {
    let mut rest = walk;
    std::iter::from_fn(move || {
        let (&marker, after) = rest.split_first()?;
        let orient = match marker {
            b'>' => Orientation::Forward,
            b'<' => Orientation::Backward,
            _ => {
                rest = &[];
                return Some(Err(anyhow::anyhow!(
                    "Walk step doesn't start with > or <: {}",
                    show(walk)
                )));
            }
        };
        let end = memchr::memchr2(b'>', b'<', after).unwrap_or(after.len());
        let name = &after[..end];
        rest = &after[end..];
        if name.is_empty() {
            return Some(Err(anyhow::anyhow!("Empty walk step in {}", show(walk))));
        }
        Some(Ok((name, orient)))
    })
}

/// Of a P or W line's steps: whether any, and whether all, are kept.
fn kept<'s>(
    gfa: &Gfa,
    keep: &[bool],
    steps: impl Iterator<Item = Result<(&'s [u8], Orientation)>>,
) -> Result<(bool, bool)> {
    let (mut any, mut all) = (false, true);
    for step in steps {
        let (name, _) = step?;
        if keep[gfa.id_or_err(name)? as usize] {
            any = true;
        } else {
            all = false;
        }
    }
    Ok((any, all))
}

/// Write, byte for byte, the lines of `gfa` that lie within the segments
/// marked in `keep`: H lines, the S lines of kept segments, L and C lines
/// between two kept segments, and P and W lines all of whose segments are
/// kept. Paths and walks only partly in the subgraph, comments, and lines
/// of other types are left out and counted.
pub fn write_subgraph(gfa: &Gfa, keep: &[bool], out: &mut impl Write) -> Result<Dropped> {
    let links = gfa.links();
    let (mut segment, mut link) = (0usize, 0usize);
    let mut dropped = Dropped::default();
    for line in lines(gfa.bytes()) {
        let b = line.bytes;
        let context = || format!("Line {}", line.number);
        let missing =
            |what: &str, field: &str| format!("Line {}: {what} without its {field}", line.number);
        let write = match b {
            [b'H', b'\t', ..] | [b'H'] => true,
            [b'S', b'\t', ..] => {
                segment += 1;
                keep[segment - 1]
            }
            [b'L', b'\t', ..] => {
                let l = links[link];
                link += 1;
                keep[l.from() as usize] && keep[l.to() as usize]
            }
            [b'C', b'\t', ..] => {
                let mut f = fields(b).skip(1);
                let container = f.next().with_context(|| missing("a C line", "container"))?;
                let contained = f
                    .nth(1)
                    .with_context(|| missing("a C line", "contained segment"))?;
                keep[gfa.id_or_err(container).with_context(context)? as usize]
                    && keep[gfa.id_or_err(contained).with_context(context)? as usize]
            }
            [b'P', b'\t', ..] => {
                let list = fields(b)
                    .nth(2)
                    .with_context(|| missing("a P line", "segment list"))?;
                let (any, all) = kept(gfa, keep, path_steps(list)).with_context(context)?;
                dropped.paths += usize::from(any && !all);
                all
            }
            [b'W', b'\t', ..] => {
                let walk = fields(b)
                    .nth(6)
                    .with_context(|| missing("a W line", "walk (7th field)"))?;
                let (any, all) = kept(gfa, keep, walk_steps(walk)).with_context(context)?;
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
pub fn write_oriented(
    seq: &[u8],
    orient: Orientation,
    skip: usize,
    out: &mut impl Write,
) -> Result<()> {
    if skip > seq.len() {
        bail!(
            "An overlap of {skip} bases is longer than the {} base segment it overlaps",
            seq.len()
        );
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
pub fn write_path_sequence(
    gfa: &Gfa,
    lookup: &LinkLookup,
    steps: impl Iterator<Item = Result<(u32, Orientation)>>,
    out: &mut impl Write,
) -> Result<()> {
    let mut previous: Option<(u32, Orientation)> = None;
    for step in steps {
        let (id, orient) = step?;
        let skip = match previous {
            None => 0,
            Some((p, p_orient)) => {
                let link = lookup.get(p, p_orient, id, orient).with_context(|| {
                    format!(
                        "This link: {}{}|{}{} - does not occur in the input GFA. Perhaps re-consider the input path?",
                        show(gfa.name(p)),
                        p_orient,
                        show(gfa.name(id)),
                        orient
                    )
                })?;
                gfa.overlap_of(link)?
            }
        };
        write_oriented(gfa.seq(id), orient, skip, out)
            .with_context(|| format!("Writing segment {}{orient}", show(gfa.name(id))))?;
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

    #[test]
    fn test_write_subgraph_keeps_lines_inside_and_counts_the_rest() {
        let gfa = Gfa::index(GFA).unwrap();
        let mut out = Vec::new();
        let dropped = write_subgraph(&gfa, &[true, true, false], &mut out).unwrap();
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
    fn test_write_subgraph_says_what_a_short_line_lacks() {
        let gfa = Gfa::index(b"S\ta\tA\nW\ts\t1\tc\t0\t1\n").unwrap();
        let e = write_subgraph(&gfa, &[true], &mut Vec::new()).unwrap_err();
        assert_eq!(
            format!("{e:#}"),
            "Line 2: a W line without its walk (7th field)"
        );
    }

    #[test]
    fn test_write_path_sequence_trims_overlaps_on_either_strand() {
        let gfa = Gfa::index(GFA).unwrap();
        let lookup = gfa.link_lookup().unwrap();
        let mut out = Vec::new();
        let steps = [(0, F), (1, F), (2, F)].map(Ok);
        write_path_sequence(&gfa, &lookup, steps.into_iter(), &mut out).unwrap();
        assert_eq!(out, b"AAAACCGGTTA\n");
        // the same path read on the other strand, through the links' reverse complements
        let mut out = Vec::new();
        let steps = [(2, B), (1, B), (0, B)].map(Ok);
        write_path_sequence(&gfa, &lookup, steps.into_iter(), &mut out).unwrap();
        assert_eq!(out, b"TAACCGGTTTT\n");
        let steps = [(0, F), (2, F)].map(Ok);
        assert!(write_path_sequence(&gfa, &lookup, steps.into_iter(), &mut Vec::new()).is_err());
    }

    #[test]
    fn test_steps() {
        let p: Vec<_> = path_steps(b"a+,bb-").map(Result::unwrap).collect();
        assert_eq!(p, vec![(&b"a"[..], F), (&b"bb"[..], B)]);
        assert!(path_steps(b"a+,b").any(|s| s.is_err()));
        let w: Vec<_> = walk_steps(b">a<bb>c").map(Result::unwrap).collect();
        assert_eq!(w, vec![(&b"a"[..], F), (&b"bb"[..], B), (&b"c"[..], F)]);
        assert!(walk_steps(b"a>b").any(|s| s.is_err()));
    }
}
