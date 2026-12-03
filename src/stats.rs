//! Statistics of each subgraph (weakly connected component) of a GFA, as
//! `gfatk stats` prints them, and the organelle subgraphs that
//! `gfatk extract-mito` and `gfatk extract-chloro` pick by GC and length.
//!
//! ```
//! use gfatk::{stats::Stats, Gfa};
//!
//! let gfa = Gfa::from_bytes(b"S\t1\tGGCA\tll:f:30\nS\t2\tATAT\tll:f:10\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t1\t+\t0M\n")?;
//! let stats = Stats::new(&gfa)?;
//! let s = &stats.stats[0];
//! assert_eq!((s.node_count, s.edge_count, s.total_sequence_length), (2, 2, 8));
//! assert_eq!((s.gc, s.cov, s.is_circular), (0.375, 20.0, true));
//! # Ok::<(), gfatk::Error>(())
//! ```

use std::io::Write;

use crate::error::Result;
use crate::gfa::graph::{on_or_after_cycle, Components};
use crate::gfa::{Gfa, Orientation, SegmentId, SegmentSet};
use crate::utils::gc_content;

/// The statistics of a subgraph (weakly connected component) of a GFA.
#[derive(Clone, Debug)]
pub struct Stat {
    /// Index of the subgraph, numbered in order of each one's first segment.
    pub index: usize,
    /// The mean of the segments' GC fractions (unweighted by length).
    pub gc: f32,
    /// The number of segments.
    pub node_count: usize,
    /// The number of links.
    pub edge_count: usize,
    /// The mean of the segments' `ll` and `SC` coverage tags.
    pub cov: f32,
    /// Total sequence length of all the segments.
    pub total_sequence_length: usize,
    /// Total overlap of all the links.
    pub total_overlap_length: usize,
    /// Whether a closed walk runs through it (on either strand; see
    /// [`on_or_after_cycle`]).
    pub is_circular: bool,
    /// Segments with links at one end only.
    pub dead_end_count: usize,
}

/// The statistics of every subgraph of a GFA.
pub struct Stats {
    /// One per subgraph.
    pub stats: Vec<Stat>,
    components: Components,
}

/// GC and length bounds for an organelle's subgraphs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrganelleBounds {
    /// Minimum total sequence length.
    pub size_lower: usize,
    /// Maximum total sequence length (raised by 20 kb when used, as
    /// segments overlap).
    pub size_upper: usize,
    /// Minimum GC fraction.
    pub gc_lower: f32,
    /// Maximum GC fraction.
    pub gc_upper: f32,
}

impl OrganelleBounds {
    /// A plant mitochondrion: 200 kb to 1 Mb, GC 0.42 to 0.50.
    pub fn mitochondrion() -> Self {
        OrganelleBounds {
            size_lower: 200_000,
            size_upper: 1_000_000,
            gc_lower: 0.42,
            gc_upper: 0.50,
        }
    }

    /// A plastid: 126 to 180 kb, GC 0.35 to 0.39.
    pub fn plastid() -> Self {
        OrganelleBounds {
            size_lower: 126_000,
            size_upper: 180_000,
            gc_lower: 0.35,
            gc_upper: 0.39,
        }
    }
}

const LEFT: u8 = 1;
const RIGHT: u8 = 2;

impl Stats {
    /// Compute the statistics of each weakly connected component of `gfa`.
    pub fn new(gfa: &Gfa) -> Result<Self> {
        let n = gfa.segment_count();
        let links = gfa.links();
        let components = Components::new(gfa);
        let cyclic = on_or_after_cycle(gfa)?;

        // which ends of each segment have links: GFA convention is that a
        // link leaves `from+` by its right end and `from-` by its left,
        // and enters `to+` by its left end and `to-` by its right
        let mut ends = vec![0u8; n];
        let mut edges = vec![0usize; components.count()];
        let mut overlap = vec![0usize; components.count()];
        for l in links {
            ends[l.from().index()] |= match l.from_orient() {
                Orientation::Forward => RIGHT,
                Orientation::Backward => LEFT,
            };
            ends[l.to().index()] |= match l.to_orient() {
                Orientation::Forward => LEFT,
                Orientation::Backward => RIGHT,
            };
            let c = components.of(l.from());
            edges[c] += 1;
            overlap[c] += gfa.overlap_of(l)?;
        }

        let mut stats = Vec::with_capacity(components.count());
        for (c, members) in components.iter().enumerate() {
            let (mut gc_sum, mut cov_sum, mut cov_n) = (0f32, 0f32, 0usize);
            let (mut length, mut dead_ends, mut circular) = (0usize, 0usize, false);
            for &v in members {
                let segment = gfa.segment(v);
                gc_sum += gc_content(segment.sequence());
                length += segment.len();
                for tag in segment.tags() {
                    if &tag.name == b"ll" || &tag.name == b"SC" {
                        cov_sum += tag.as_f32()?;
                        cov_n += 1;
                    }
                }
                circular |= cyclic.contains(v);
                let e = ends[v.index()];
                dead_ends += usize::from(e == LEFT || e == RIGHT);
            }
            stats.push(Stat {
                index: c,
                gc: gc_sum / members.len() as f32,
                node_count: members.len(),
                edge_count: edges[c],
                cov: cov_sum / cov_n as f32,
                total_sequence_length: length,
                total_overlap_length: overlap[c],
                is_circular: circular,
                dead_end_count: dead_ends,
            });
        }
        Ok(Stats { stats, components })
    }

    /// The segments of a subgraph, in file order.
    pub fn segments_of(&self, stat: &Stat) -> &[SegmentId] {
        self.components.members(stat.index)
    }

    /// Write the human-readable form `gfatk stats` prints.
    pub fn write_report(&self, gfa: &Gfa, out: &mut impl Write) -> Result<()> {
        for s in &self.stats {
            writeln!(out, "Subgraph {}:", s.index + 1)?;
            writeln!(out, "\tNumber of nodes/segments: {}", s.node_count)?;
            writeln!(out, "\tNumber of edges/links: {}", s.edge_count)?;
            writeln!(out, "\tCircular: {}", s.is_circular)?;
            writeln!(out, "\tDead-end nodes: {}", s.dead_end_count)?;
            write!(out, "\n\tSegment ID's:\n\t")?;
            for (i, &v) in self.segments_of(s).iter().enumerate() {
                if i > 0 {
                    out.write_all(b", ")?;
                }
                out.write_all(gfa.name(v))?;
            }
            write!(out, "\n\n")?;
            writeln!(out, "\tTotal sequence length:\t{}", s.total_sequence_length)?;
            writeln!(
                out,
                "\tTotal sequence overlap length:\t{}",
                s.total_overlap_length
            )?;
            writeln!(
                out,
                "\tSequence length minus overlaps:\t{}",
                s.total_sequence_length as i64 - s.total_overlap_length as i64
            )?;
            writeln!(out, "\tGC content of total sequence:\t{}", s.gc)?;
            writeln!(out, "\tAverage coverage of total segments:\t{}", s.cov)?;
        }
        writeln!(out, "Total number of subgraphs: {}", self.stats.len())?;
        Ok(())
    }

    /// Write the tab-separated form `gfatk stats -t` prints.
    pub fn write_tabular(&self, gfa: &Gfa, out: &mut impl Write) -> Result<()> {
        let headers = [
            "subgraph_index",
            "gc",
            "node_count",
            "edge_count",
            "coverage",
            "segments",
            "total_seq_len",
            "is_circular",
            "dead_end_count",
        ];
        writeln!(out, "{}", headers.join("\t"))?;
        for s in &self.stats {
            write!(
                out,
                "{}\t{}\t{}\t{}\t{}\t",
                s.index, s.gc, s.node_count, s.edge_count, s.cov
            )?;
            for (i, &v) in self.segments_of(s).iter().enumerate() {
                if i > 0 {
                    out.write_all(b",")?;
                }
                out.write_all(gfa.name(v))?;
            }
            writeln!(
                out,
                "\t{}\t{}\t{}",
                s.total_sequence_length, s.is_circular, s.dead_end_count
            )?;
        }
        Ok(())
    }

    /// The segments of every subgraph whose GC and total length fall
    /// within `bounds` (the upper length bound is raised by 20 kb, as
    /// segments overlap), or `None` if none do.
    pub fn organelle(&self, bounds: &OrganelleBounds) -> Option<SegmentSet> {
        let size_upper = bounds.size_upper + 20000;
        let n = self.components.iter().map(|m| m.len()).sum();
        let mut keep = SegmentSet::empty(n);
        for s in &self.stats {
            if (s.gc > bounds.gc_lower && s.gc < bounds.gc_upper)
                && (s.total_sequence_length > bounds.size_lower
                    && s.total_sequence_length < size_upper)
            {
                for &v in self.segments_of(s) {
                    keep.insert(v);
                }
            }
        }
        (!keep.is_empty()).then_some(keep)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_stats_of_two_subgraphs() {
        let gfa = Gfa::open("./tests/test_subgraphs.gfa").unwrap();
        let stats = Stats::new(&gfa).unwrap();
        assert_eq!(stats.stats.len(), 2);
        let s = &stats.stats[1];
        assert_eq!((s.node_count, s.edge_count), (3, 6));
        assert_eq!(s.total_sequence_length, 18);
        assert_eq!(s.total_overlap_length, 24);
        assert_eq!(s.cov, 40.0);
        assert_eq!(s.gc, 0.39523807);
        // 14+ -> 15- -> 16+ and the same read back: a line, not a circle
        assert!(!s.is_circular);
        let names: Vec<_> = stats.segments_of(s).iter().map(|&v| gfa.name(v)).collect();
        assert_eq!(names, vec![&b"14"[..], b"15", b"16"]);
        let bounds = OrganelleBounds {
            size_lower: 1,
            size_upper: 100,
            gc_lower: 0.3,
            gc_upper: 0.5,
        };
        assert_eq!(stats.organelle(&bounds).unwrap().len(), 6);
        assert!(stats.organelle(&OrganelleBounds::plastid()).is_none());
    }
}
