use std::io::Write;
use std::path::PathBuf;

use crate::gfa::graph::neighbourhood;
use crate::gfa::write::write_subgraph;
use crate::gfa::Gfa;
use crate::load::gfa_input;
use crate::utils::stdout_writer;
use anyhow::{Context, Result};

/// Supply segment IDs from the GFA, and extract the GFA of every segment
/// within `--iterations` links of them (links followed either way round).
///
/// For example:
/// ```bash
/// gfatk extract in.gfa -s 1 > out.gfa
/// ```
pub fn extract(matches: &clap::ArgMatches) -> Result<()> {
    let sequence_ids = matches
        .get_many::<String>("sequence-ids")
        .expect("errored by clap")
        .collect::<Vec<_>>();
    let iterations = *matches
        .get_one::<i32>("iterations")
        .expect("defaulted by clap");

    let input = gfa_input(matches.get_one::<PathBuf>("GFA"), "extract")?;
    let gfa = Gfa::index(&input)?;

    let seeds = sequence_ids
        .iter()
        .map(|e| gfa.id_or_err(e.as_bytes()))
        .collect::<Result<Vec<u32>>>()
        .context("One of your input segment ID's does not exist in the graph.")?;

    eprintln!(
        "[+]\tRecursively searching around nodes {} at depth {}",
        sequence_ids
            .iter()
            .map(|s| s.as_str())
            .collect::<Vec<_>>()
            .join(", "),
        iterations
    );
    let keep = neighbourhood(gfa.segment_count(), gfa.links(), &seeds, iterations)?;

    let mut out = stdout_writer();
    let dropped = write_subgraph(&gfa, &keep, &mut out)?;
    out.flush()?;
    dropped.report();
    Ok(())
}
