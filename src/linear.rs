use std::io::Write;
use std::path::PathBuf;

use crate::gfa::graph::{components, on_or_after_cycle, LocalLink, WalkGraph};
use crate::gfa::write::write_path_sequence;
use crate::gfa::{show, tags, Gfa, LinkLookup};
use crate::load::gfa_input;
use crate::utils::stdout_writer;
use anyhow::{bail, Context, Result};

/// Force a linear representation of the GFA.
///
/// Walks greedily from every segment on both strands, always taking the
/// link with the highest edge coverage (`ec` tag), and keeps the walk
/// with the highest cumulative coverage; the segments it misses are
/// written after it, each on its own.
///
/// If the `-i` option is included, node coverages are taken into account, and paths are created with nodes appearing in the final path the number of times they relatively occur according to coverage information.
///
/// For example:
/// ```bash
/// # simple
/// gfatk linear in.gfa > out.fasta
/// # account for node coverage
/// gfatk -i linear in.gfa > out.fasta
/// ```
pub fn linear(matches: &clap::ArgMatches) -> Result<()> {
    let include_node_coverage = matches.get_flag("include-node-coverage");
    let evaluate_subgraphs = matches.get_flag("evaluate-subgraphs");
    let node_threshold = *matches
        .get_one::<usize>("node-threshold")
        .expect("defaulted by clap");

    let input = gfa_input(matches.get_one::<PathBuf>("GFA"), "linear")?;
    let gfa = Gfa::index(&input)?;
    let n = gfa.segment_count();
    let mut out = stdout_writer();

    // if we have only one node (segment) then all we can do
    // is print the sequence
    if n == 1 {
        eprintln!("[+]\tOnly a single segment detected. Printing sequence and exiting.");
        write_segment(&gfa, 0, "", &mut out)?;
        out.flush()?;
        return Ok(());
    }

    let links = gfa.links();
    let comps = components(n, links);
    if comps.count() > 1 {
        eprintln!(
            "[-]\tThe input GFA has multiple subgraphs ({}).",
            comps.count()
        );
        if !evaluate_subgraphs {
            eprintln!("[-]\tYou did not specify the `-e` option, so the graph is linearised as a whole: the best path is taken from whichever subgraph holds it, and every segment off it is written on its own.");
        }
    }

    let coverages = gfa.link_coverages()?;
    let lookup = gfa.link_lookup()?;
    let mut local = vec![u32::MAX; n];

    if evaluate_subgraphs {
        let (offsets, members) = comps.members();
        // each subgraph's links, in file order
        let mut link_offsets = vec![0u32; comps.count() + 1];
        for l in links {
            link_offsets[comps.of(l.from()) as usize + 1] += 1;
        }
        for c in 0..comps.count() {
            link_offsets[c + 1] += link_offsets[c];
        }
        let mut fill = link_offsets.clone();
        let mut by_subgraph = vec![0u32; links.len()];
        for (i, l) in links.iter().enumerate() {
            let slot = &mut fill[comps.of(l.from()) as usize];
            by_subgraph[*slot as usize] = i as u32;
            *slot += 1;
        }
        // circular as `gfatk stats` has it: a cycle of links followed as written
        let cyclic = on_or_after_cycle(n, links)?;

        for c in 0..comps.count() {
            let nodes = &members[offsets[c] as usize..offsets[c + 1] as usize];
            let subgraph_links =
                &by_subgraph[link_offsets[c] as usize..link_offsets[c + 1] as usize];
            let is_circular = nodes.iter().any(|&v| cyclic[v as usize]);
            let header = format!(" subgraph-{}:is_circular-{}", c + 1, is_circular);

            if nodes.len() == 1 {
                write_segment(&gfa, nodes[0], &header, &mut out)?;
            } else if nodes.len() > node_threshold {
                eprintln!(
                    "[-]\tDetected {} nodes in a subgraph. Skipping.",
                    nodes.len()
                );
            } else {
                linear_inner(
                    &gfa,
                    &lookup,
                    nodes,
                    subgraph_links.iter().map(|&i| i as usize),
                    &coverages,
                    &mut local,
                    include_node_coverage,
                    &header,
                    &mut out,
                )?;
            }
        }
    } else {
        if n > node_threshold {
            bail!(
                "Detected {} nodes in this graph! It may be possible to linearise some subgraphs (if present) with the `-e` flag. Exiting.",
                n
            );
        }
        let nodes: Vec<u32> = (0..n as u32).collect();
        linear_inner(
            &gfa,
            &lookup,
            &nodes,
            0..links.len(),
            &coverages,
            &mut local,
            include_node_coverage,
            "",
            &mut out,
        )?;
    }
    out.flush()?;
    Ok(())
}

/// Write one segment as a FASTA record.
fn write_segment(gfa: &Gfa, id: u32, header_suffix: &str, out: &mut impl Write) -> Result<()> {
    out.write_all(b">")?;
    out.write_all(gfa.name(id))?;
    out.write_all(header_suffix.as_bytes())?;
    out.write_all(b"\n")?;
    out.write_all(gfa.seq(id))?;
    out.write_all(b"\n")?;
    Ok(())
}

/// Linearise the (sub)graph of `nodes` (in file order) and the links
/// numbered `link_ids` among them. `local` is scratch space, one slot per
/// segment, left as it was found.
#[allow(clippy::too_many_arguments)]
fn linear_inner(
    gfa: &Gfa,
    lookup: &LinkLookup,
    nodes: &[u32],
    link_ids: impl Iterator<Item = usize>,
    coverages: &[Option<i64>],
    local: &mut [u32],
    include_node_coverage: bool,
    subgraph_index_header: &str,
    out: &mut impl Write,
) -> Result<()> {
    for (i, &v) in nodes.iter().enumerate() {
        local[v as usize] = i as u32;
    }
    let links = gfa.links();
    let written: Vec<LocalLink> = link_ids
        .map(|i| {
            let l = &links[i];
            (
                local[l.from() as usize],
                l.from_orient(),
                local[l.to() as usize],
                l.to_orient(),
                coverages[i],
            )
        })
        .collect();
    for &v in nodes {
        local[v as usize] = u32::MAX;
    }

    // don't evaluate the coverage if we don't care about it
    let budget = if include_node_coverage {
        relative_coverage(gfa, nodes)?
    } else {
        vec![1; nodes.len()]
    };

    let graph = WalkGraph::new(nodes.len(), &written)?;
    let (path, coverage) = graph
        .best_walk(&budget)
        .context("There was no highest coverage path.")?;
    eprintln!("[+]\tHighest cumulative coverage path = {}", coverage);

    let chosen = path
        .iter()
        .map(|&(v, o)| format!("{}{}", show(gfa.name(nodes[v as usize])), o))
        .collect::<Vec<_>>()
        .join(",");
    eprintln!("[+]\tChosen path through graph: {}", chosen);

    writeln!(
        out,
        ">gfatk_linear:path={}:coverage={}{}",
        chosen, coverage, subgraph_index_header
    )?;
    let steps = path.iter().map(|&(v, o)| Ok((nodes[v as usize], o)));
    write_path_sequence(gfa, lookup, steps, out)?;

    // then every segment not on the path, on its own
    let mut on_path = vec![false; nodes.len()];
    for &(v, _) in &path {
        on_path[v as usize] = true;
    }
    for (i, &v) in nodes.iter().enumerate() {
        if !on_path[i] {
            write_segment(gfa, v, subgraph_index_header, out)?;
        }
    }
    Ok(())
}

/// How many times the walk may pass through each node: its `ll` coverage
/// over the lowest in the (sub)graph, rounded, and at least 1. Nodes
/// without an `ll` tag get 1.
fn relative_coverage(gfa: &Gfa, nodes: &[u32]) -> Result<Vec<u32>> {
    let mut coverage: Vec<Option<f32>> = Vec::with_capacity(nodes.len());
    for &v in nodes {
        let mut ll = None;
        for tag in tags(gfa.segment_tags(v)) {
            if &tag.name == b"ll" {
                ll = Some(tag.as_f32()?);
            }
        }
        coverage.push(ll);
    }
    if coverage.iter().flatten().any(|c| c.is_nan()) {
        bail!("A segment's ll coverage is NaN.");
    }
    let lowest = coverage
        .iter()
        .flatten()
        .copied()
        .reduce(f32::min)
        .context("No coverage information found in this GFA.")?;
    Ok(coverage
        .into_iter()
        .map(|c| match c {
            Some(c) => ((c / lowest).round() as usize).clamp(1, u32::MAX as usize) as u32,
            None => 1,
        })
        .collect())
}
