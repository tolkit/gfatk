//! A DOT (<https://graphviz.org/doc/info/lang.html>) drawing of a GFA.

use std::io::Write;

use crate::error::{Error, ErrorKind, Result};
use crate::gfa::{show, Gfa, Orientation};
use crate::utils::format_usize_to_kb;

/// Write `gfa` in the DOT language: one node per segment, labelled with
/// its name, length and coverage, and one edge per link, labelled with
/// its coverage and orientations. Each segment needs a coverage tag (`ll`
/// or `SC`) and each link an edge coverage tag (`ec` or `EC`).
pub fn write_dot(gfa: &Gfa, out: &mut impl Write) -> Result<()> {
    let coverages = gfa.link_coverages()?;
    static INDENT: &str = "    ";

    writeln!(out, "digraph GFA {{")?;
    for segment in gfa.segments() {
        let coverage = segment
            .tags()
            .find(|t| &t.name == b"ll" || &t.name == b"SC")
            .ok_or_else(|| {
                Error::new(
                    ErrorKind::Invalid,
                    format!(
                        "No segment coverage (ll or SC tag) for segment {}.",
                        show(segment.name())
                    ),
                )
            })?
            .as_f32()?;
        writeln!(
            out,
            // see https://stackoverflow.com/questions/20516143/graphviz-dot-different-fontsizes-in-same-label
            "{}{} [ label = <<FONT POINT-SIZE='20'>{}</FONT><br/><FONT POINT-SIZE='10'>L: {}</FONT><br/><FONT POINT-SIZE='10'>C: {}</FONT>> ];",
            INDENT,
            segment.id(),
            show(segment.name()),
            format_usize_to_kb(segment.len()),
            coverage
        )?;
    }
    for (link, coverage) in gfa.links().iter().zip(&coverages) {
        let arrowhead_shape = match link.to_orient() {
            Orientation::Forward => "ornormal",
            Orientation::Backward => "olnormal",
        };
        let ec = coverage.ok_or_else(|| {
            Error::new(
                ErrorKind::Invalid,
                format!(
                    "No edge weight (ec tag) for the link {}{} -> {}{}",
                    show(gfa.name(link.from())),
                    link.from_orient(),
                    show(gfa.name(link.to())),
                    link.to_orient()
                ),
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
    Ok(())
}
