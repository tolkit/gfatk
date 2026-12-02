use std::io::{BufRead, BufReader, Write};
use std::path::PathBuf;

use crate::gfa::write::{path_steps, walk_steps, write_path_sequence};
use crate::gfa::{fields, lines, show, Gfa, Orientation};
use crate::load::gfa_input;
use crate::utils::stdout_writer;
use anyhow::{bail, ensure, Context, Result};

/// A function to generate a path through a GFA file
/// given an input path.
///
/// This application is sufficiently different from
/// the auto-generated paths of `gfatk linear`, so it is
/// not included there.
///
/// With `--all`, writes the sequence of every path (P line) and walk (W
/// line, GFA 1.1) in the GFA, streamed one step at a time.
///
/// For example:
/// ```bash
/// gfatk path ./input.gfa "12+, 11+, 2-, 2+"
/// ```
pub fn path(matches: &clap::ArgMatches) -> Result<()> {
    let path_cli = matches.get_one::<String>("path_cli");
    let path_file = matches.get_one::<PathBuf>("path_file");
    let all_p_lines = matches.get_flag("all_paths");

    if !all_p_lines {
        // we need some path specified
        if path_cli.is_none() && path_file.is_none() {
            bail!(
                "Please specify either a path as a positional argument string, or as a file `--path`."
            )
        }
        // but not both!
        if path_cli.is_some() && path_file.is_some() {
            bail!("Specify either <path>, or `--path`, not both.")
        }
    }

    let input = gfa_input(matches.get_one::<PathBuf>("GFA"), "path")?;
    let gfa = Gfa::index(&input)?;
    let lookup = gfa.link_lookup()?;
    let mut out = stdout_writer();
    if all_p_lines {
        for line in lines(gfa.bytes()) {
            let context = || format!("Line {}", line.number);
            match line.bytes {
                [b'P', b'\t', ..] => {
                    let mut f = fields(line.bytes).skip(1);
                    let name = f.next().with_context(|| {
                        format!("Line {}: a P line without its name", line.number)
                    })?;
                    let list = f.next().with_context(|| {
                        format!("Line {}: a P line without its segment list", line.number)
                    })?;
                    out.write_all(b">")?;
                    out.write_all(name)?;
                    out.write_all(b"\n")?;
                    let steps = path_steps(list)
                        .map(|step| step.and_then(|(name, o)| Ok((gfa.id_or_err(name)?, o))));
                    write_path_sequence(&gfa, &lookup, steps, &mut out).with_context(context)?;
                }
                [b'W', b'\t', ..] => {
                    let f: Vec<&[u8]> = fields(line.bytes).skip(1).take(6).collect();
                    let [sample, hap, seq_id, start, end, walk] = f[..] else {
                        bail!("Line {}: a W line with fewer than 7 fields", line.number);
                    };
                    writeln!(
                        out,
                        ">{}#{}#{}:{}-{}",
                        show(sample),
                        show(hap),
                        show(seq_id),
                        show(start),
                        show(end)
                    )?;
                    let steps = walk_steps(walk)
                        .map(|step| step.and_then(|(name, o)| Ok((gfa.id_or_err(name)?, o))));
                    write_path_sequence(&gfa, &lookup, steps, &mut out).with_context(context)?;
                }
                _ => {}
            }
        }
    } else {
        let path_string = match (path_cli, path_file) {
            (Some(p), _) => p.clone(),
            (None, Some(f)) => {
                let mut first_line = String::new();
                BufReader::new(
                    std::fs::File::open(f)
                        .with_context(|| format!("Could not open {}", f.display()))?,
                )
                .read_line(&mut first_line)?;
                first_line
            }
            (None, None) => unreachable!("checked above"),
        };
        let steps = parse_path_string(&path_string)?;
        let header = steps
            .iter()
            .map(|(name, o)| format!("{name}{o}"))
            .collect::<Vec<_>>()
            .join(",");
        let resolved = steps
            .iter()
            .map(|(name, o)| Ok((gfa.id_or_err(name.as_bytes())?, *o)));
        writeln!(out, ">{header}")?;
        write_path_sequence(&gfa, &lookup, resolved, &mut out)?;
    }
    out.flush()?;
    Ok(())
}

/// Parses a path string, `1+, 2-, 3+`, into its steps.
pub fn parse_path_string(path_string: &str) -> Result<Vec<(String, Orientation)>> {
    path_string
        .split(',')
        .map(|token| {
            let mut token = token.trim().to_owned();
            let orientation = token
                .pop()
                .context("Each path element should contain a character.")?;
            ensure!(
                orientation == '-' || orientation == '+',
                "The last char in the split_path token was {}, not \'+\' or \'-\'. Check path is specified correctly.",
                orientation
            );
            let o = if orientation == '+' {
                Orientation::Forward
            } else {
                Orientation::Backward
            };
            Ok((token, o))
        })
        .collect()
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
