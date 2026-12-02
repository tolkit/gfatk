use crate::{stats, stats::GenomeType};
use anyhow::Result;

/// Using the GC% of the subgraphs and the expected length of the
/// mitochondrial genome, extract the putative mitochondrial subgraph(s).
///
/// For example:
/// ```bash
/// gfatk extract-mito in.gfa > out.gfa
/// ```
pub fn extract_mito(matches: &clap::ArgMatches, genome_type: GenomeType) -> Result<()> {
    stats::stats(matches, genome_type)
}
