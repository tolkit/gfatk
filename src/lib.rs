//! `gfatk` is a tool for Graphical Fragment Assembly (GFA) manipulation.
//!
//! It was designed for de-tangling and linearising plant mitochondrial
//! genomes on the command line, and reads GFAs of any size: the input is
//! memory-mapped and indexed in place by [`gfa::Gfa`] (a few tens of bytes
//! per segment and link, with nothing copied), and the commands other than
//! `resolve` and `linear` run in time linear in the size of the graph, so
//! they work on pangenome graphs with tens of millions of segments.
//!
//! The core functionality of `gfatk` resides in the [`gfatk::gfa`](./gfa/index.html)
//! module. The other modules are entry points for the command line application.

/// Make a DOT language representation of a GFA.
pub mod dot;
/// Extract a subgraph from a GFA.
pub mod extract;
/// Extract the putative plastid subgraph in a GFA.
pub mod extract_chloro;
/// Extract the putative mitochondrial subgraph in a GFA.
pub mod extract_mito;
/// Print all the sequences in a GFA to fasta format.
pub mod fasta;
/// Parsing of GAF (Graph Alignment Format) read-path records.
pub mod gaf;
/// The GFA index, graph algorithms over it, and output.
pub mod gfa;
/// Coerce a GFA into a fasta, finding the longest path through the graph.
pub mod linear;
/// Getting a GFA into memory, from a file or STDIN.
pub mod load;
/// Generate overlapping sequences between segments in a GFA.
pub mod overlap;
/// Extract a fasta given a path.
pub mod path;
/// Rename a GFA's segments to their order in the file, counting from 0.
pub mod rename;
/// Resolve a repeat-rich assembly graph into a circular genome using
/// PacBio HiFi read-path (GAF) evidence.
pub mod resolve;
/// Generate statistics about the input GFA file.
pub mod stats;
/// Utility to trim a GFA of isolated nodes.
pub mod trim;
/// Utility functions used throughout.
pub mod utils;
