// make a dot language representation
// of the GFA

use std::io::Write;
use std::path::PathBuf;

use crate::gfa::{show, tags, Gfa, Orientation};
use crate::load::gfa_input;
use crate::utils::{format_usize_to_kb, stdout_writer};
use anyhow::{Context, Result};

/// Make a DOT (<https://graphviz.org/doc/info/lang.html>) language representation of a GFA.
///
/// Each segment needs a coverage tag (`ll` or `SC`) and each link an edge
/// coverage tag (`ec` or `EC`).
///
/// For example:
/// ```bash
/// gfatk dot in.gfa | dot -Tsvg > out.svg
/// ```
pub fn dot(matches: &clap::ArgMatches) -> Result<()> {
    let input = gfa_input(matches.get_one::<PathBuf>("GFA"), "dot")?;
    let gfa = Gfa::index(&input)?;
    let coverages = gfa.link_coverages()?;
    static INDENT: &str = "    ";

    let mut out = stdout_writer();
    writeln!(out, "digraph GFA {{")?;
    for id in 0..gfa.segment_count() as u32 {
        let name = gfa.name(id);
        let coverage = tags(gfa.segment_tags(id))
            .find(|t| &t.name == b"ll" || &t.name == b"SC")
            .with_context(|| {
                format!(
                    "No segment coverage (ll or SC tag) for segment {}.",
                    show(name)
                )
            })?
            .as_f32()?;
        writeln!(
            out,
            // see https://stackoverflow.com/questions/20516143/graphviz-dot-different-fontsizes-in-same-label
            "{}{} [ label = <<FONT POINT-SIZE='20'>{}</FONT><br/><FONT POINT-SIZE='10'>L: {}</FONT><br/><FONT POINT-SIZE='10'>C: {}</FONT>> ];",
            INDENT,
            id,
            show(name),
            format_usize_to_kb(gfa.seq_len(id)),
            coverage
        )?;
    }
    for (link, coverage) in gfa.links().iter().zip(&coverages) {
        let arrowhead_shape = match link.to_orient() {
            Orientation::Forward => "ornormal",
            Orientation::Backward => "olnormal",
        };
        let ec = coverage.with_context(|| {
            format!(
                "No edge weight (ec tag) for the link {}{} -> {}{}",
                show(gfa.name(link.from())),
                link.from_orient(),
                show(gfa.name(link.to())),
                link.to_orient()
            )
        })?;
        writeln!(
            out,
            "{}{} -> {} [ label = \"  {}  \" taillabel = \"  {}  \" headlabel = \"  {}  \" arrowhead = \"{}\" ];",
            INDENT,
            link.from(),
            link.to(),
            ec,
            link.from_orient(),
            link.to_orient(),
            arrowhead_shape
        )?;
    }
    writeln!(out, "}}")?;
    out.flush()?;
    Ok(())
}
