//! The subgraph around chosen segments, as `gfatk extract` writes it.

use crate::error::Result;
use crate::gfa::graph::neighbourhood;
use crate::gfa::{Gfa, SegmentId, SegmentSet};

/// The segments within `rounds` links (followed either way round) of
/// `seeds`. Write them with [`crate::gfa::write::subgraph`].
///
/// ```
/// use gfatk::{extract::extract, Gfa};
///
/// // a chain a - b - c
/// let gfa = Gfa::from_bytes(b"S\ta\tA\nS\tb\tC\nS\tc\tG\nL\ta\t+\tb\t+\t0M\nL\tc\t+\tb\t+\t0M\n")?;
/// let near_a = extract(&gfa, &[gfa.id(b"a").unwrap()], 1)?;
/// assert_eq!(near_a.iter().map(|s| gfa.name(s)).collect::<Vec<_>>(), [b"a", b"b"]);
/// # Ok::<(), gfatk::Error>(())
/// ```
pub fn extract(gfa: &Gfa, seeds: &[SegmentId], rounds: usize) -> Result<SegmentSet> {
    neighbourhood(gfa, seeds, rounds)
}
