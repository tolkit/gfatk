//! A linear representation of a GFA, as `gfatk linear` writes it.
//!
//! Walks greedily from every segment on both strands, always taking the
//! link with the highest edge coverage (`ec` tag), and keeps the walk with
//! the highest cumulative coverage; the segments it misses are written
//! after it, each on its own. With node coverage, a segment may be walked
//! through as many times as its `ll` coverage is a multiple of the lowest.
//!
//! ```
//! use gfatk::{linear, Gfa};
//!
//! let gfa = Gfa::from_bytes(b"S\ta\tACCTT\tll:f:30\nS\tb\tTCAAGG\tll:f:60\nL\ta\t+\tb\t-\t4M\tec:i:1\n")?;
//! let result = linear::linearise(&gfa, &linear::Options::default())?;
//! let mut out = Vec::new();
//! result.write(&gfa, &mut out)?;
//! assert_eq!(out, b">gfatk_linear:path=a+,b-:coverage=1\nACCTTGA\n");
//! # Ok::<(), gfatk::Error>(())
//! ```

use std::io::Write;

use crate::error::{Error, ErrorKind, Result};
use crate::gfa::graph::{cyclic, Components, LocalLink, WalkGraph};
use crate::gfa::write::path_sequence;
use crate::gfa::{show, Gfa, LinkLookup, Orientation, SegmentId};

/// How to linearise.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Options {
    /// Let a walk pass through a segment as many times as its `ll`
    /// coverage, over the lowest, rounded (`-i`).
    pub node_coverage: bool,
    /// Linearise each subgraph on its own (`-e`), rather than the graph as
    /// a whole (where the best walk comes from whichever subgraph holds it).
    pub per_subgraph: bool,
    /// Skip subgraphs (or, as a whole, refuse graphs) with more segments.
    pub node_threshold: usize,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            node_coverage: false,
            per_subgraph: false,
            node_threshold: 10000,
        }
    }
}

/// A walk through the graph and its summed edge coverage.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Walk {
    /// Segments and the strands they are read on.
    pub steps: Vec<(SegmentId, Orientation)>,
    /// The sum of the coverage (`ec`) of the links walked.
    pub coverage: i64,
}

/// The subgraph a [`Piece`] comes from, with `-e`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Subgraph {
    /// Its number, counting from 1.
    pub number: usize,
    /// Whether a closed walk runs through it.
    pub is_circular: bool,
}

/// What became of a subgraph (or of the whole graph, without `-e`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// It was walked; the segments the walk missed are written on their own.
    Walked {
        /// The best walk.
        walk: Walk,
        /// The segments not on it, in file order.
        others: Vec<SegmentId>,
    },
    /// It is a single segment, written as it is.
    Alone(SegmentId),
    /// It had more segments than the threshold, and was left out.
    Skipped {
        /// How many segments it had.
        segments: usize,
    },
}

/// One subgraph's (or the whole graph's) linear representation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Piece {
    /// The subgraph, with `-e`.
    pub subgraph: Option<Subgraph>,
    /// What became of it.
    pub outcome: Outcome,
}

/// The result of [`linearise`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Linear {
    /// How many subgraphs (weakly connected components) the graph has.
    pub subgraphs: usize,
    /// One per subgraph with `-e`; otherwise one for the whole graph.
    pub pieces: Vec<Piece>,
}

/// Linearise `gfa`. Without `-e`, a graph with more segments than the
/// threshold is an error.
pub fn linearise(gfa: &Gfa, options: &Options) -> Result<Linear> {
    let n = gfa.segment_count();
    let links = gfa.links();
    let components = Components::new(gfa);
    let subgraphs = components.count();
    // if we have only one node (segment) then all we can do is write it
    if n == 1 {
        return Ok(Linear {
            subgraphs,
            pieces: vec![Piece {
                subgraph: None,
                outcome: Outcome::Alone(SegmentId::new(0)),
            }],
        });
    }
    let coverages = gfa.link_coverages()?;
    let mut local = vec![u32::MAX; n];
    let mut pieces = Vec::new();

    if options.per_subgraph {
        // each subgraph's links, in file order
        let mut link_offsets = vec![0u32; subgraphs + 1];
        for l in links {
            link_offsets[components.of(l.from()) + 1] += 1;
        }
        for c in 0..subgraphs {
            link_offsets[c + 1] += link_offsets[c];
        }
        let mut fill = link_offsets.clone();
        let mut by_subgraph = vec![0u32; links.len()];
        for (i, l) in links.iter().enumerate() {
            let slot = &mut fill[components.of(l.from())];
            by_subgraph[*slot as usize] = i as u32;
            *slot += 1;
        }
        let circular = cyclic(n, links)?;
        for (c, nodes) in components.iter().enumerate() {
            let subgraph = Some(Subgraph {
                number: c + 1,
                is_circular: nodes.iter().any(|&v| circular.contains(v)),
            });
            let outcome = if nodes.len() == 1 {
                Outcome::Alone(nodes[0])
            } else if nodes.len() > options.node_threshold {
                Outcome::Skipped {
                    segments: nodes.len(),
                }
            } else {
                let ids = &by_subgraph[link_offsets[c] as usize..link_offsets[c + 1] as usize];
                walk_subgraph(
                    gfa,
                    nodes,
                    ids.iter().map(|&i| i as usize),
                    &coverages,
                    &mut local,
                    options,
                )?
            };
            pieces.push(Piece { subgraph, outcome });
        }
    } else {
        if n > options.node_threshold {
            return Err(Error::new(ErrorKind::Invalid, format!(
                "Detected {n} nodes in this graph! It may be possible to linearise some subgraphs (if present) with the `-e` flag. Exiting."
            )));
        }
        let nodes: Vec<SegmentId> = gfa.segment_ids().collect();
        let outcome = walk_subgraph(gfa, &nodes, 0..links.len(), &coverages, &mut local, options)?;
        pieces.push(Piece {
            subgraph: None,
            outcome,
        });
    }
    Ok(Linear { subgraphs, pieces })
}

/// Walk the (sub)graph of `nodes` (in file order) and the links numbered
/// `link_ids` among them. `local` is scratch space, one slot per segment,
/// left as it was found.
fn walk_subgraph(
    gfa: &Gfa,
    nodes: &[SegmentId],
    link_ids: impl Iterator<Item = usize>,
    coverages: &[Option<i64>],
    local: &mut [u32],
    options: &Options,
) -> Result<Outcome> {
    for (i, &v) in nodes.iter().enumerate() {
        local[v.index()] = i as u32;
    }
    let links = gfa.links();
    let written: Vec<LocalLink> = link_ids
        .map(|i| {
            let l = &links[i];
            (
                local[l.from().index()],
                l.from_orient(),
                local[l.to().index()],
                l.to_orient(),
                coverages[i],
            )
        })
        .collect();
    for &v in nodes {
        local[v.index()] = u32::MAX;
    }

    let budget = if options.node_coverage {
        relative_coverage(gfa, nodes)?
    } else {
        vec![1; nodes.len()]
    };
    let graph = WalkGraph::new(nodes.len(), &written)?;
    let (path, coverage) = graph
        .best_walk(&budget)
        .ok_or_else(|| Error::invalid("There was no highest coverage path."))?;

    let mut on_path = vec![false; nodes.len()];
    for &(v, _) in &path {
        on_path[v as usize] = true;
    }
    Ok(Outcome::Walked {
        walk: Walk {
            steps: path.iter().map(|&(v, o)| (nodes[v as usize], o)).collect(),
            coverage,
        },
        others: nodes
            .iter()
            .zip(&on_path)
            .filter(|(_, &on)| !on)
            .map(|(&v, _)| v)
            .collect(),
    })
}

/// How many times the walk may pass through each node: its `ll` coverage
/// over the lowest in the (sub)graph, rounded, and at least 1. Nodes
/// without an `ll` tag get 1.
fn relative_coverage(gfa: &Gfa, nodes: &[SegmentId]) -> Result<Vec<u32>> {
    let mut coverage: Vec<Option<f32>> = Vec::with_capacity(nodes.len());
    for &v in nodes {
        let mut ll = None;
        for tag in gfa.segment(v).tags() {
            if &tag.name == b"ll" {
                ll = Some(tag.as_f32()?);
            }
        }
        coverage.push(ll);
    }
    if coverage.iter().flatten().any(|c| c.is_nan()) {
        return Err(Error::invalid("A segment's ll coverage is NaN."));
    }
    let lowest = coverage
        .iter()
        .flatten()
        .copied()
        .reduce(f32::min)
        .ok_or_else(|| Error::invalid("No coverage information found in this GFA."))?;
    Ok(coverage
        .into_iter()
        .map(|c| match c {
            Some(c) => ((c / lowest).round() as usize).clamp(1, u32::MAX as usize) as u32,
            None => 1,
        })
        .collect())
}

impl Walk {
    /// The walk as text: `a+,b-,...`.
    pub fn path_string(&self, gfa: &Gfa) -> String {
        self.steps
            .iter()
            .map(|&(v, o)| format!("{}{o}", show(gfa.name(v))))
            .collect::<Vec<_>>()
            .join(",")
    }
}

impl Piece {
    /// What follows each FASTA header: ` subgraph-<n>:is_circular-<bool>`
    /// with `-e`, or nothing.
    pub fn header_suffix(&self) -> String {
        match self.subgraph {
            Some(s) => format!(" subgraph-{}:is_circular-{}", s.number, s.is_circular),
            None => String::new(),
        }
    }

    /// Write this piece as FASTA: the walk's sequence, headed
    /// `gfatk_linear:path=...:coverage=...`, then each other segment on
    /// its own (nothing, if it was skipped).
    pub fn write(&self, gfa: &Gfa, lookup: &LinkLookup, out: &mut impl Write) -> Result<()> {
        let suffix = self.header_suffix();
        let segment = |out: &mut dyn Write, v: SegmentId| -> Result<()> {
            out.write_all(b">")?;
            out.write_all(gfa.name(v))?;
            out.write_all(suffix.as_bytes())?;
            out.write_all(b"\n")?;
            out.write_all(gfa.seq(v))?;
            out.write_all(b"\n")?;
            Ok(())
        };
        match &self.outcome {
            Outcome::Walked { walk, others } => {
                writeln!(
                    out,
                    ">gfatk_linear:path={}:coverage={}{suffix}",
                    walk.path_string(gfa),
                    walk.coverage
                )?;
                path_sequence(gfa, lookup, walk.steps.iter().copied().map(Ok), out)?;
                for &v in others {
                    segment(out, v)?;
                }
            }
            Outcome::Alone(v) => segment(out, *v)?,
            Outcome::Skipped { .. } => {}
        }
        Ok(())
    }
}

impl Linear {
    /// Write every piece as FASTA.
    pub fn write(&self, gfa: &Gfa, out: &mut impl Write) -> Result<()> {
        let lookup = gfa.link_lookup()?;
        for piece in &self.pieces {
            piece.write(gfa, &lookup, out)?;
        }
        Ok(())
    }
}
