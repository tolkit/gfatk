use std::io::{BufWriter, Write};
use std::path::PathBuf;

use crate::gfa::{show, Gfa, Orientation};
use crate::load::gfa_input;
use crate::utils::{stdout_writer, write_reverse_complement};
use anyhow::Result;

/// Generate overlaps between segments, with an optional parameter of how large to make these overlaps.
///
/// For each link, writes the sequence across the join: the end of the
/// first segment (its overlap plus `--size` bases before it) and then
/// `--size` bases of the second segment after the overlap, each read on
/// the strand the link gives. Links are streamed; nothing is held.
///
/// For example:
/// ```bash
/// gfatk overlap in.gfa > out.fasta
/// ```
pub fn overlap(matches: &clap::ArgMatches) -> Result<()> {
    let extend_length = *matches.get_one::<usize>("size").expect("defaulted by clap");
    let input = gfa_input(matches.get_one::<PathBuf>("GFA"), "overlap")?;
    let gfa = Gfa::index(&input)?;

    let mut out = stdout_writer();
    let mut log = BufWriter::new(std::io::stderr().lock());
    for link in gfa.links() {
        let (from, to) = (link.from(), link.to());
        let (from_orient, to_orient) = (link.from_orient(), link.to_orient());
        let overlap = gfa.overlap_of(link)?;
        let (from_name, to_name) = (show(gfa.name(from)), show(gfa.name(to)));
        writeln!(
            log,
            "From segment {from_name} ({from_orient}) to segment {to_name} ({to_orient})\nOverlap: {overlap}"
        )?;
        writeln!(
            out,
            ">{from_name}({from_orient})->{to_name}({to_orient}): extend = {extend_length}"
        )?;

        // the last overlap + extend bases of the first segment, as read
        // on its strand (all of it if it is shorter)
        let seq = gfa.seq(from);
        let take = (overlap + extend_length).min(seq.len());
        match from_orient {
            Orientation::Forward => out.write_all(&seq[seq.len() - take..])?,
            Orientation::Backward => write_reverse_complement(&seq[..take], &mut out)?,
        }

        // then the extend bases after the overlap in the second segment
        let seq = gfa.seq(to);
        let start = overlap.min(seq.len());
        let end = (overlap + extend_length).min(seq.len());
        match to_orient {
            Orientation::Forward => out.write_all(&seq[start..end])?,
            Orientation::Backward => {
                write_reverse_complement(&seq[seq.len() - end..seq.len() - start], &mut out)?
            }
        }
        out.write_all(b"\n")?;
    }
    log.flush()?;
    out.flush()?;
    Ok(())
}
