//! The sequence across each link of a GFA.

use std::io::Write;

use crate::error::Result;
use crate::gfa::{show, Gfa, Orientation};
use crate::utils::write_reverse_complement;

/// For each link, write the sequence across the join as a FASTA record:
/// the end of the first segment (its overlap plus `extend` bases before
/// it) and then `extend` bases of the second segment after the overlap,
/// each read on the strand the link gives. Links are streamed; nothing is
/// held.
///
/// ```
/// use gfatk::{overlap::write_overlaps, Gfa};
///
/// let gfa = Gfa::from_bytes(b"S\ta\tAAAACC\nS\tb\tCCGGTT\nL\ta\t+\tb\t+\t2M\n")?;
/// let mut out = Vec::new();
/// write_overlaps(&gfa, 1, &mut out)?;
/// assert_eq!(out, b">a(+)->b(+): extend = 1\nACCG\n");
/// # Ok::<(), gfatk::Error>(())
/// ```
pub fn write_overlaps(gfa: &Gfa, extend: usize, out: &mut impl Write) -> Result<()> {
    for link in gfa.links() {
        let (from, to) = (link.from(), link.to());
        let (from_orient, to_orient) = (link.from_orient(), link.to_orient());
        let overlap = gfa.overlap_of(link)?;
        writeln!(
            out,
            ">{}({from_orient})->{}({to_orient}): extend = {extend}",
            show(gfa.name(from)),
            show(gfa.name(to))
        )?;

        // the last overlap + extend bases of the first segment, as read
        // on its strand (all of it if it is shorter)
        let seq = gfa.seq(from);
        let take = (overlap + extend).min(seq.len());
        match from_orient {
            Orientation::Forward => out.write_all(&seq[seq.len() - take..])?,
            Orientation::Backward => write_reverse_complement(&seq[..take], out)?,
        }

        // then the extend bases after the overlap in the second segment
        let seq = gfa.seq(to);
        let start = overlap.min(seq.len());
        let end = (overlap + extend).min(seq.len());
        match to_orient {
            Orientation::Forward => out.write_all(&seq[start..end])?,
            Orientation::Backward => {
                write_reverse_complement(&seq[seq.len() - end..seq.len() - start], out)?
            }
        }
        out.write_all(b"\n")?;
    }
    Ok(())
}
