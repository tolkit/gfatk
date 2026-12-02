use std::io::Write;
use std::path::PathBuf;

use crate::gfa::{lines, segment_fields};
use crate::load::gfa_input;
use crate::utils::stdout_writer;
use anyhow::Result;

/// Print a fasta representation of the sequences in a GFA.
///
/// The S lines are streamed straight from the input: nothing is indexed
/// or held.
///
/// For example:
/// ```bash
/// gfatk fasta in.gfa > out.fasta
/// ```
pub fn fasta(matches: &clap::ArgMatches) -> Result<()> {
    let input = gfa_input(matches.get_one::<PathBuf>("GFA"), "fasta")?;
    let mut out = stdout_writer();
    for line in lines(&input) {
        if let Some((name, seq)) = segment_fields(line)? {
            out.write_all(b">")?;
            out.write_all(name)?;
            out.write_all(b"\n")?;
            out.write_all(seq)?;
            out.write_all(b"\n")?;
        }
    }
    out.flush()?;
    Ok(())
}
