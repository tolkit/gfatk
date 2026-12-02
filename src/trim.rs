use std::io::{BufWriter, Write};
use std::path::PathBuf;

use crate::gfa::graph::two_core;
use crate::gfa::write::write_subgraph;
use crate::gfa::Gfa;
use crate::load::gfa_input;
use crate::utils::stdout_writer;
use anyhow::Result;

/// Trim a GFA of segments linked to fewer than two other segments,
/// repeatedly, until none are left (what remains is the graph's 2-core).
/// Links are counted whichever way round they are written; links of a
/// segment to itself, and repeated links between the same two segments,
/// count once or not at all.
///
/// For example:
/// ```bash
/// gfatk trim in.gfa > out.gfa
/// ```
pub fn trim(matches: &clap::ArgMatches) -> Result<()> {
    let input = gfa_input(matches.get_one::<PathBuf>("GFA"), "trim")?;
    let gfa = Gfa::index(&input)?;

    let keep = two_core(gfa.segment_count(), gfa.links())?;

    let mut log = BufWriter::new(std::io::stderr().lock());
    for (id, _) in keep.iter().enumerate().filter(|(_, &k)| !k) {
        log.write_all(b"[+]\tRemoved segment ")?;
        log.write_all(gfa.name(id as u32))?;
        log.write_all(b" from GFA.\n")?;
    }
    log.flush()?;
    drop(log);

    let mut out = stdout_writer();
    let dropped = write_subgraph(&gfa, &keep, &mut out)?;
    out.flush()?;
    dropped.report();
    Ok(())
}
