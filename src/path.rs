//! The sequences paths spell: a path given as text, or every path (P
//! line) and walk (W line) in a GFA.

use std::io::Write;

use crate::error::{Error, ErrorKind, Result};
use crate::gfa::write::path_sequence;
use crate::gfa::{Gfa, Orientation};

/// Parse a path string, `1+, 2-, 3+`, into its steps.
pub fn parse_path_string(path_string: &str) -> Result<Vec<(String, Orientation)>> {
    path_string
        .split(',')
        .map(|token| {
            let mut token = token.trim().to_owned();
            let orientation = token.pop().ok_or_else(|| {
                Error::new(
                    ErrorKind::Parse,
                    "Each path element should contain a character.",
                )
            })?;
            let o = match orientation {
                '+' => Orientation::Forward,
                '-' => Orientation::Backward,
                _ => return Err(Error::new(ErrorKind::Parse, format!(
                    "The last char in the split_path token was {orientation}, not '+' or '-'. Check path is specified correctly."
                ))),
            };
            Ok((token, o))
        })
        .collect()
}

/// Write the sequence of the path through `gfa` given by `steps`
/// (segment names and strands) as a FASTA record headed by the steps,
/// `>1+,2-,...`.
///
/// ```
/// use gfatk::{path, Gfa};
///
/// let gfa = Gfa::from_bytes(b"S\ta\tAAAACC\nS\tb\tCCGGTT\nL\ta\t+\tb\t+\t2M\n")?;
/// let mut out = Vec::new();
/// path::write_path(&gfa, &path::parse_path_string("b-, a-")?, &mut out)?;
/// assert_eq!(out, b">b-,a-\nAACCGGTTTT\n");
/// # Ok::<(), gfatk::Error>(())
/// ```
pub fn write_path(gfa: &Gfa, steps: &[(String, Orientation)], out: &mut impl Write) -> Result<()> {
    let lookup = gfa.link_lookup()?;
    let header = steps
        .iter()
        .map(|(name, o)| format!("{name}{o}"))
        .collect::<Vec<_>>()
        .join(",");
    writeln!(out, ">{header}")?;
    let resolved = steps
        .iter()
        .map(|(name, o)| Ok((gfa.id_or_err(name.as_bytes())?, *o)));
    path_sequence(gfa, &lookup, resolved, out)
}

/// Write the sequence of every path (P line) and walk (W line) in `gfa`
/// as a FASTA record, streamed one step at a time. Paths are headed by
/// their names, walks by `sample#haplotype#sequence:start-end`. Returns
/// how many were written.
pub fn write_all_paths(gfa: &Gfa, out: &mut impl Write) -> Result<usize> {
    let lookup = gfa.link_lookup()?;
    let mut written = 0;
    for path in gfa.paths() {
        let path = path?;
        writeln!(out, ">{}", path.name())?;
        path_sequence(gfa, &lookup, path.steps(), out).map_err(|e| e.at_line(path.line()))?;
        written += 1;
    }
    Ok(written)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_path_string() {
        let steps = parse_path_string("12+, 11+,2-\n").unwrap();
        assert_eq!(
            steps,
            vec![
                ("12".to_string(), Orientation::Forward),
                ("11".to_string(), Orientation::Forward),
                ("2".to_string(), Orientation::Backward)
            ]
        );
        assert!(parse_path_string("12+,11").is_err());
        assert!(parse_path_string("").is_err());
    }
}
