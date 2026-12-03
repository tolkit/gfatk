//! Every segment of a GFA as FASTA.

use std::io::Write;

use crate::error::Result;
use crate::gfa::{lines, segment_fields};

/// Write each segment of the GFA in `bytes` as a FASTA record,
/// `>name\nsequence\n`, in file order. The S lines are streamed straight
/// from `bytes`: no index is built, and nothing is held.
///
/// ```
/// let mut out = Vec::new();
/// gfatk::fasta::write_fasta(b"H\tVN:Z:1.0\nS\ta\tACGT\nS\tb\tTT\n", &mut out)?;
/// assert_eq!(out, b">a\nACGT\n>b\nTT\n");
/// # Ok::<(), gfatk::Error>(())
/// ```
pub fn write_fasta(bytes: &[u8], out: &mut impl Write) -> Result<()> {
    for line in lines(bytes) {
        if let Some((name, seq)) = segment_fields(line.bytes).map_err(|e| e.at_line(line.number))? {
            out.write_all(b">")?;
            out.write_all(name)?;
            out.write_all(b"\n")?;
            out.write_all(seq)?;
            out.write_all(b"\n")?;
        }
    }
    Ok(())
}
