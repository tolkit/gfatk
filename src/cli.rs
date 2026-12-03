//! The `gfatk` command line: each subcommand turns its arguments into
//! library calls and prints what they return.

use std::io::{BufWriter, IsTerminal, StdoutLock, Write};
use std::path::PathBuf;

use anyhow::{bail, Context, Result};
use clap::ArgMatches;
use gfatk::gfa::write::{subgraph, Dropped};
use gfatk::linear::Outcome;
use gfatk::stats::{OrganelleBounds, Stats};
use gfatk::{dot, extract, fasta, linear, overlap, path, rename, resolve, trim, Gfa, Input};

/// Which organelle `extract-mito` and `extract-chloro` look for.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Organelle {
    Mitochondrion,
    Plastid,
}

/// A large buffer in front of STDOUT. Remember to flush it.
fn stdout_writer() -> BufWriter<StdoutLock<'static>> {
    BufWriter::with_capacity(1 << 20, std::io::stdout().lock())
}

/// Whatever is piped to STDIN, or an error pointing at the help if nothing is.
fn stdin_input(subcommand: &str) -> Result<Input<'static>> {
    if std::io::stdin().is_terminal() {
        bail!("No input from STDIN. Run `gfatk {subcommand} -h` for help.");
    }
    Ok(Input::read(std::io::stdin().lock())?)
}

/// The GFA a subcommand works on: the file given, which must end in
/// `.gfa`, or else whatever is piped to STDIN.
fn open_gfa(matches: &ArgMatches, subcommand: &str) -> Result<Gfa<'static>> {
    let input = match matches.get_one::<PathBuf>("GFA") {
        Some(f) => match f.extension() {
            Some(e) if e == "gfa" => Input::open(f)?,
            Some(_) => bail!("Input is not a GFA."),
            None => bail!("Could not read file."),
        },
        None => stdin_input(subcommand)?,
    };
    Ok(Gfa::new(input)?)
}

/// Say on STDERR what a subgraph left out, if anything.
fn report(dropped: Dropped) {
    if dropped.paths + dropped.walks > 0 {
        eprintln!(
            "[-]\tLeft out {} path(s) (P) and {} walk(s) (W) that leave the subgraph.",
            dropped.paths, dropped.walks
        );
    }
    if dropped.other > 0 {
        eprintln!(
            "[-]\tLeft out {} line(s) of a type gfatk doesn't read.",
            dropped.other
        );
    }
}

/// `gfatk overlap`
pub fn overlap(matches: &ArgMatches) -> Result<()> {
    let extend = *matches.get_one::<usize>("size").expect("defaulted by clap");
    let gfa = open_gfa(matches, "overlap")?;
    let mut out = stdout_writer();
    overlap::write_overlaps(&gfa, extend, &mut out)?;
    out.flush()?;
    Ok(())
}

/// `gfatk extract`
pub fn extract(matches: &ArgMatches) -> Result<()> {
    let sequence_ids: Vec<&String> = matches
        .get_many::<String>("sequence-ids")
        .expect("errored by clap")
        .collect();
    let iterations = *matches
        .get_one::<i32>("iterations")
        .expect("defaulted by clap");
    let gfa = open_gfa(matches, "extract")?;
    let seeds = sequence_ids
        .iter()
        .map(|e| gfa.id_or_err(e.as_bytes()))
        .collect::<gfatk::Result<Vec<_>>>()
        .context("One of your input segment ID's does not exist in the graph.")?;
    eprintln!(
        "[+]\tRecursively searching around nodes {} at depth {}",
        sequence_ids
            .iter()
            .map(|s| s.as_str())
            .collect::<Vec<_>>()
            .join(", "),
        iterations
    );
    let keep = extract::extract(&gfa, &seeds, iterations.max(0) as usize)?;
    let mut out = stdout_writer();
    let dropped = subgraph(&gfa, &keep, &mut out)?;
    out.flush()?;
    report(dropped);
    Ok(())
}

/// `gfatk linear`
pub fn linear(matches: &ArgMatches) -> Result<()> {
    let options = linear::Options {
        node_coverage: matches.get_flag("include-node-coverage"),
        per_subgraph: matches.get_flag("evaluate-subgraphs"),
        node_threshold: *matches
            .get_one::<usize>("node-threshold")
            .expect("defaulted by clap"),
    };
    let gfa = open_gfa(matches, "linear")?;
    if gfa.segment_count() == 1 {
        eprintln!("[+]\tOnly a single segment detected. Printing sequence and exiting.");
    } else if gfa.segment_count() > 1 {
        let subgraphs = gfatk::graph::Components::new(&gfa).count();
        if subgraphs > 1 {
            eprintln!("[-]\tThe input GFA has multiple subgraphs ({subgraphs}).");
            if !options.per_subgraph {
                eprintln!("[-]\tYou did not specify the `-e` option, so the graph is linearised as a whole: the best path is taken from whichever subgraph holds it, and every segment off it is written on its own.");
            }
        }
    }
    let result = linear::linearise(&gfa, &options)?;
    let lookup = gfa.link_lookup()?;
    let mut out = stdout_writer();
    for piece in &result.pieces {
        match &piece.outcome {
            Outcome::Walked { walk, .. } => {
                eprintln!("[+]\tHighest cumulative coverage path = {}", walk.coverage);
                eprintln!("[+]\tChosen path through graph: {}", walk.path_string(&gfa));
            }
            Outcome::Skipped { segments } => {
                eprintln!("[-]\tDetected {segments} nodes in a subgraph. Skipping.");
            }
            Outcome::Alone(_) => {}
        }
        piece.write(&gfa, &lookup, &mut out)?;
    }
    out.flush()?;
    Ok(())
}

/// `gfatk fasta`
pub fn fasta(matches: &ArgMatches) -> Result<()> {
    let input = match matches.get_one::<PathBuf>("GFA") {
        Some(f) => match f.extension() {
            Some(e) if e == "gfa" => Input::open(f)?,
            Some(_) => bail!("Input is not a GFA."),
            None => bail!("Could not read file."),
        },
        None => stdin_input("fasta")?,
    };
    let mut out = stdout_writer();
    fasta::write_fasta(&input, &mut out)?;
    out.flush()?;
    Ok(())
}

/// `gfatk stats`, and with an organelle, `gfatk extract-mito` or
/// `gfatk extract-chloro`.
pub fn stats(matches: &ArgMatches, organelle: Option<Organelle>) -> Result<()> {
    let tabular = matches.get_flag("tabular");
    let subcommand = match organelle {
        Some(Organelle::Plastid) => "extract-chloro",
        Some(Organelle::Mitochondrion) => "extract-mito",
        None => "stats",
    };
    let gfa = open_gfa(matches, subcommand)?;
    let stats = Stats::new(&gfa)?;

    let mut out = stdout_writer();
    if tabular {
        stats.write_tabular(&gfa, &mut out)?;
    } else if organelle.is_none() {
        stats.write_report(&gfa, &mut out)?;
    }

    if organelle.is_some() {
        let bounds = OrganelleBounds {
            size_lower: *matches.get_one("size-lower").expect("defaulted by clap"),
            size_upper: *matches.get_one("size-upper").expect("defaulted by clap"),
            gc_lower: *matches.get_one("gc-lower").expect("defaulted by clap"),
            gc_upper: *matches.get_one("gc-upper").expect("defaulted by clap"),
        };
        if stats.stats.is_empty() {
            bail!("There were no segments to be extracted. Check input GFA file.");
        }
        let Some(keep) = stats.organelle(&bounds) else {
            bail!(
                "No subgraphs within the bounds:\nsize_upper: {}\nsize_lower: {}\ngc_upper: {}\ngc_lower: {}\nTry changing limits?",
                bounds.size_upper + 20000,
                bounds.size_lower,
                bounds.gc_upper,
                bounds.gc_lower
            );
        };
        let dropped = subgraph(&gfa, &keep, &mut out)?;
        out.flush()?;
        report(dropped);
        eprintln!(
            "[+]\tExtracted {} of {} segments.",
            keep.len(),
            gfa.segment_count()
        );
    }
    out.flush()?;
    Ok(())
}

/// `gfatk dot`
pub fn dot(matches: &ArgMatches) -> Result<()> {
    let gfa = open_gfa(matches, "dot")?;
    let mut out = stdout_writer();
    dot::write_dot(&gfa, &mut out)?;
    out.flush()?;
    Ok(())
}

/// `gfatk trim`
pub fn trim(matches: &ArgMatches) -> Result<()> {
    let gfa = open_gfa(matches, "trim")?;
    let keep = trim::trim(&gfa)?;

    let mut log = BufWriter::new(std::io::stderr().lock());
    for id in keep.complement().iter() {
        log.write_all(b"[+]\tRemoved segment ")?;
        log.write_all(gfa.name(id))?;
        log.write_all(b" from GFA.\n")?;
    }
    log.flush()?;
    drop(log);

    let mut out = stdout_writer();
    let dropped = subgraph(&gfa, &keep, &mut out)?;
    out.flush()?;
    report(dropped);
    Ok(())
}

/// `gfatk path`
pub fn path(matches: &ArgMatches) -> Result<()> {
    let path_cli = matches.get_one::<String>("path_cli");
    let path_file = matches.get_one::<PathBuf>("path_file");
    let all = matches.get_flag("all_paths");

    if !all {
        if path_cli.is_none() && path_file.is_none() {
            bail!(
                "Please specify either a path as a positional argument string, or as a file `--path`."
            )
        }
        if path_cli.is_some() && path_file.is_some() {
            bail!("Specify either <path>, or `--path`, not both.")
        }
    }

    let gfa = open_gfa(matches, "path")?;
    let mut out = stdout_writer();
    if all {
        path::write_all_paths(&gfa, &mut out)?;
    } else {
        let path_string = match (path_cli, path_file) {
            (Some(p), _) => p.clone(),
            (None, Some(f)) => {
                let text = std::fs::read_to_string(f)
                    .with_context(|| format!("Could not open {}", f.display()))?;
                text.lines().next().unwrap_or_default().to_string()
            }
            (None, None) => unreachable!("checked above"),
        };
        let steps = path::parse_path_string(&path_string)?;
        path::write_path(&gfa, &steps, &mut out)?;
    }
    out.flush()?;
    Ok(())
}

/// `gfatk rename`
pub fn rename(matches: &ArgMatches) -> Result<()> {
    let gfa = open_gfa(matches, "rename")?;
    let mut out = stdout_writer();
    let other = rename::write_renamed(&gfa, &mut out)?;
    out.flush()?;
    if other > 0 {
        eprintln!("[-]\tLeft out {other} line(s) of a type gfatk doesn't read.");
    }
    Ok(())
}

/// `gfatk resolve`
pub fn resolve(matches: &ArgMatches) -> Result<()> {
    let gfa_file = matches.get_one::<PathBuf>("GFA");
    let mut options = resolve::Options::new(
        matches
            .get_one::<PathBuf>("gaf")
            .context("`--gaf` is required for `gfatk resolve`")?,
    );
    options.gff = matches.get_one::<PathBuf>("gff").cloned();
    options.bed = matches.get_one::<PathBuf>("bed").cloned();
    options.min_mapq = *matches.get_one("min-mapq").expect("defaulted by clap");
    options.min_identity = *matches.get_one("min-identity").expect("defaulted by clap");
    options.min_read_aligned = *matches
        .get_one("min-read-aligned")
        .expect("defaulted by clap");
    options.time_limit = *matches.get_one("time-limit").expect("defaulted by clap");
    options.bubble_fasta = !matches.get_flag("no-bubble-fasta");
    options.name = gfa_file
        .and_then(|p| p.file_stem())
        .map(|s| s.to_string_lossy().into_owned());

    let input = match gfa_file {
        Some(f) => Input::open(f)?,
        None => stdin_input("resolve")?,
    };
    let gfa = Gfa::new(input)?;
    let mut out = stdout_writer();
    resolve::resolve(&gfa, &options, &mut out)?;
    out.flush()?;
    Ok(())
}
