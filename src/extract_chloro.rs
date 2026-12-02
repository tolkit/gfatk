use crate::{stats, stats::GenomeType};
use anyhow::Result;

/// Using the GC% of the subgraphs and the expected length of the plastid
/// genome, extract the putative plastid subgraph(s).
///
/// For example:
/// ```bash
/// gfatk extract-chloro in.gfa > out.gfa
/// ```
pub fn extract_chloro(matches: &clap::ArgMatches, genome_type: GenomeType) -> Result<()> {
    stats::stats(matches, genome_type)
}
