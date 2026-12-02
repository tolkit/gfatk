use std::io::Write;
use std::path::PathBuf;

use crate::gfa::graph::{components, on_or_after_cycle};
use crate::gfa::write::write_subgraph;
use crate::gfa::{tags, Gfa, Orientation};
use crate::load::gfa_input;
use crate::utils::{gc_content, stdout_writer};
use anyhow::{bail, Result};

/// Enumeration of the genomes we are interested in.
#[derive(PartialEq, Clone, Copy)]
pub enum GenomeType {
    /// The mitochondrial genome
    Mitochondria,
    /// The chloroplast/plastid genome
    Chloroplast,
    /// This will process the stats and return nothing
    None,
}

/// The statistics of a subgraph (weakly connected component) of a GFA.
#[derive(Clone, Debug)]
pub struct Stat {
    /// Index of the subgraph, numbered in order of each one's first segment.
    pub index: usize,
    /// The mean of the segments' GC fractions (unweighted by length).
    pub gc: f32,
    /// The node count of the graph.
    pub node_count: usize,
    /// The edge count of the graph.
    pub edge_count: usize,
    /// The mean of the segments' `ll` and `SC` coverage tags.
    pub cov: f32,
    /// Where the subgraph's segments are in [`Stats::segments`].
    pub segments: std::ops::Range<usize>,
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
    /// Every subgraph's segments, in file order within each.
    pub segments: Vec<u32>,
}

const LEFT: u8 = 1;
const RIGHT: u8 = 2;

impl Stats {
    /// Compute the statistics of each weakly connected component of `gfa`.
    pub fn new(gfa: &Gfa) -> Result<Self> {
        let n = gfa.segment_count();
        let links = gfa.links();
        let comps = components(n, links);
        let (offsets, segments) = comps.members();
        let cyclic = on_or_after_cycle(n, links)?;

        // which ends of each segment have links: GFA convention is that a
        // link leaves `from+` by its right end and `from-` by its left,
        // and enters `to+` by its left end and `to-` by its right
        let mut ends = vec![0u8; n];
        let mut edges = vec![0usize; comps.count()];
        let mut overlap = vec![0usize; comps.count()];
        for l in links {
            ends[l.from() as usize] |= match l.from_orient() {
                Orientation::Forward => RIGHT,
                Orientation::Backward => LEFT,
            };
            ends[l.to() as usize] |= match l.to_orient() {
                Orientation::Forward => LEFT,
                Orientation::Backward => RIGHT,
            };
            let c = comps.of(l.from()) as usize;
            edges[c] += 1;
            overlap[c] += gfa.overlap_of(l)?;
        }

        let mut stats = Vec::with_capacity(comps.count());
        for c in 0..comps.count() {
            let range = offsets[c] as usize..offsets[c + 1] as usize;
            let (mut gc_sum, mut cov_sum, mut cov_n) = (0f32, 0f32, 0usize);
            let (mut length, mut dead_ends, mut circular) = (0usize, 0usize, false);
            for &v in &segments[range.clone()] {
                gc_sum += gc_content(gfa.seq(v));
                length += gfa.seq_len(v);
                for tag in tags(gfa.segment_tags(v)) {
                    if &tag.name == b"ll" || &tag.name == b"SC" {
                        cov_sum += tag.as_f32()?;
                        cov_n += 1;
                    }
                }
                circular |= cyclic[v as usize];
                dead_ends += usize::from(ends[v as usize] == LEFT || ends[v as usize] == RIGHT);
            }
            stats.push(Stat {
                index: c,
                gc: gc_sum / range.len() as f32,
                node_count: range.len(),
                edge_count: edges[c],
                cov: cov_sum / cov_n as f32,
                segments: range,
                total_sequence_length: length,
                total_overlap_length: overlap[c],
                is_circular: circular,
                dead_end_count: dead_ends,
            });
        }
        Ok(Stats { stats, segments })
    }

    fn names<'g>(&'g self, gfa: &'g Gfa, stat: &Stat) -> impl Iterator<Item = &'g [u8]> + 'g {
        self.segments[stat.segments.clone()]
            .iter()
            .map(move |&v| gfa.name(v))
    }

    /// Print the human-readable form, which poa (for one) parses.
    pub fn print(&self, gfa: &Gfa, out: &mut impl Write) -> Result<()> {
        for s in &self.stats {
            writeln!(out, "Subgraph {}:", s.index + 1)?;
            writeln!(out, "\tNumber of nodes/segments: {}", s.node_count)?;
            writeln!(out, "\tNumber of edges/links: {}", s.edge_count)?;
            writeln!(out, "\tCircular: {}", s.is_circular)?;
            writeln!(out, "\tDead-end nodes: {}", s.dead_end_count)?;
            write!(out, "\n\tSegment ID's:\n\t")?;
            for (i, name) in self.names(gfa, s).enumerate() {
                if i > 0 {
                    out.write_all(b", ")?;
                }
                out.write_all(name)?;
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

    /// Print tabular form of [`Stats`].
    pub fn print_tabular(&self, gfa: &Gfa, out: &mut impl Write) -> Result<()> {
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
            for (i, name) in self.names(gfa, s).enumerate() {
                if i > 0 {
                    out.write_all(b",")?;
                }
                out.write_all(name)?;
            }
            writeln!(
                out,
                "\t{}\t{}\t{}",
                s.total_sequence_length, s.is_circular, s.dead_end_count
            )?;
        }
        Ok(())
    }

    /// Which segments belong to the putative mitochondrial/chloroplast
    /// genome: every subgraph whose GC and total length fall within the
    /// bounds (the upper length bound is raised by 20 kb, as segments
    /// overlap).
    pub fn extract_organelle(
        &self,
        n_segments: usize,
        size_lower: usize,
        mut size_upper: usize,
        gc_lower: f32,
        gc_upper: f32,
    ) -> Result<Vec<bool>> {
        // adjust because of overlaps between segments
        // kind of arbitrary...
        let seq_len_adj = 20000;
        size_upper += seq_len_adj;

        if self.stats.is_empty() {
            bail!("There were no segments to be extracted. Check input GFA file.");
        }
        let mut keep = vec![false; n_segments];
        let mut any = false;
        for s in &self.stats {
            if (s.gc > gc_lower && s.gc < gc_upper)
                && (s.total_sequence_length > size_lower && s.total_sequence_length < size_upper)
            {
                any = true;
                for &v in &self.segments[s.segments.clone()] {
                    keep[v as usize] = true;
                }
            }
        }
        if !any {
            bail!("No subgraphs within the bounds:\nsize_upper: {size_upper}\nsize_lower: {size_lower}\ngc_upper: {gc_upper}\ngc_lower: {gc_lower}\nTry changing limits?");
        }
        Ok(keep)
    }
}

/// Internal function called in `gfatk stats`.
///
/// Used in `gfatk stats`, `gfatk extract-mito`, and `gfatk extract-chloro`:
/// the last two write the subgraphs whose GC and length fit the organelle.
///
/// For example:
/// ```bash
/// gfatk stats in.gfa
/// ```
pub fn stats(matches: &clap::ArgMatches, genome_type: GenomeType) -> Result<()> {
    let gfa_file = matches.get_one::<PathBuf>("GFA");
    let tabular = matches.get_flag("tabular");
    let bounds = match genome_type {
        GenomeType::None => None,
        _ => Some((
            *matches
                .get_one::<usize>("size-lower")
                .expect("defaulted by clap"),
            *matches
                .get_one::<usize>("size-upper")
                .expect("defaulted by clap"),
            *matches
                .get_one::<f32>("gc-lower")
                .expect("defaulted by clap"),
            *matches
                .get_one::<f32>("gc-upper")
                .expect("defaulted by clap"),
        )),
    };
    let subcommand = match genome_type {
        GenomeType::Chloroplast => "extract-chloro",
        GenomeType::Mitochondria => "extract-mito",
        GenomeType::None => "stats",
    };

    let input = gfa_input(gfa_file, subcommand)?;
    let gfa = Gfa::index(&input)?;
    let stats = Stats::new(&gfa)?;

    let mut out = stdout_writer();
    if tabular {
        stats.print_tabular(&gfa, &mut out)?;
    } else if genome_type == GenomeType::None {
        stats.print(&gfa, &mut out)?;
    }

    if let Some((size_lower, size_upper, gc_lower, gc_upper)) = bounds {
        let keep = stats.extract_organelle(
            gfa.segment_count(),
            size_lower,
            size_upper,
            gc_lower,
            gc_upper,
        )?;
        let dropped = write_subgraph(&gfa, &keep, &mut out)?;
        out.flush()?;
        dropped.report();
        let kept = keep.iter().filter(|&&k| k).count();
        eprintln!("[+]\tExtracted {kept} of {} segments.", gfa.segment_count());
    }
    out.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_stats_of_two_subgraphs() {
        let bytes = std::fs::read("./tests/test_subgraphs.gfa").unwrap();
        let gfa = Gfa::index(&bytes).unwrap();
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
        let names: Vec<_> = stats.names(&gfa, s).collect();
        assert_eq!(names, vec![&b"14"[..], b"15", b"16"]);
    }
}
