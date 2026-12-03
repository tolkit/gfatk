//! `gfatk` reads, analyses and writes GFA (Graphical Fragment Assembly)
//! files: assembly and pangenome graphs. It began as a command line tool
//! for de-tangling and linearising plant mitochondrial genomes; this is
//! the library underneath it.
//!
//! The core is [`Gfa`], a read-only index of a GFA held in memory. A file
//! is memory-mapped and indexed in place, on several threads for large
//! inputs: 16 bytes per segment and 12 per link, with names, sequences
//! and tags read from the file when asked for, never copied. A
//! 10-million-segment pangenome graph indexes in a few seconds in about
//! 0.5 GB beside the mapped file. On top of it:
//!
//! - [`graph`]: components, circularity, trimming, neighbourhoods, all
//!   linear in the size of the graph;
//! - [`gfa::write`]: subgraphs written line for line from the input, and
//!   the sequences paths spell;
//! - one module per `gfatk` command: [`stats`], [`linear`], [`extract`],
//!   [`trim`], [`path`], [`rename`], [`overlap`], [`dot`], [`fasta`], and
//!   with the `resolve` feature (on by default), [`resolve`];
//! - [`gaf`]: reading GAF read alignments.
//!
//! ```
//! use gfatk::{graph, stats::Stats, Gfa, Orientation};
//!
//! // two segments joined into a circle
//! let gfa = Gfa::from_bytes(b"H\tVN:Z:1.0\n\
//! S\t1\tACGTACGT\tll:f:20\n\
//! S\t2\tTTGCA\tll:f:40\n\
//! L\t1\t+\t2\t+\t0M\n\
//! L\t2\t+\t1\t+\t0M\n")?;
//!
//! for segment in gfa.segments() {
//!     println!("{} is {} bp", String::from_utf8_lossy(segment.name()), segment.len());
//! }
//! let link = &gfa.links()[0];
//! assert_eq!((gfa.name(link.from()), link.to_orient()), (&b"1"[..], Orientation::Forward));
//!
//! let components = graph::Components::new(&gfa);
//! assert_eq!(components.count(), 1);
//! let stats = Stats::new(&gfa)?;
//! assert!(stats.stats[0].is_circular);
//! # Ok::<(), gfatk::Error>(())
//! ```
//!
//! Errors are [`Error`]s, which carry the GFA line they concern where
//! there is one. Nothing in the library prints, except [`resolve`], which
//! reports its progress on STDERR.

#![warn(missing_docs)]
// the crate docs link to `resolve`, which is only there with its feature
#![cfg_attr(not(feature = "resolve"), allow(rustdoc::broken_intra_doc_links))]

pub mod dot;
pub mod error;
pub mod extract;
pub mod fasta;
pub mod gaf;
pub mod gfa;
pub mod linear;
pub mod load;
pub mod overlap;
pub mod path;
pub mod rename;
#[cfg(feature = "resolve")]
pub mod resolve;
pub mod stats;
pub mod trim;
pub mod utils;

pub use error::{Error, ErrorKind, Result};
pub use gfa::graph;
pub use gfa::{
    Gfa, Link, LinkLookup, Orientation, PathKind, PathLine, Segment, SegmentId, SegmentSet,
};
pub use load::Input;
