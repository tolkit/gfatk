//! Trimming a GFA of segments linked to fewer than two others.

use crate::error::Result;
use crate::gfa::graph::two_core;
use crate::gfa::{Gfa, SegmentSet};

/// The segments `gfatk trim` keeps: what is left after repeatedly
/// removing every segment linked (either way round) to fewer than two
/// other segments still present, the graph's 2-core. Links of a segment
/// to itself, and repeated links between the same two segments, count
/// once or not at all. Write them with [`crate::gfa::write::subgraph`].
///
/// ```
/// use gfatk::{trim::trim, Gfa};
///
/// // a triangle a - b - c, with d hanging off c
/// let gfa = Gfa::from_bytes(b"S\ta\tA\nS\tb\tC\nS\tc\tG\nS\td\tT\n\
/// L\ta\t+\tb\t+\t0M\nL\tb\t+\tc\t+\t0M\nL\tc\t+\ta\t+\t0M\nL\tc\t+\td\t+\t0M\n")?;
/// let kept = trim(&gfa)?;
/// assert_eq!((kept.len(), kept.contains(gfa.id(b"d").unwrap())), (3, false));
/// # Ok::<(), gfatk::Error>(())
/// ```
pub fn trim(gfa: &Gfa) -> Result<SegmentSet> {
    two_core(gfa)
}
