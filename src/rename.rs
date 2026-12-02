use std::io::Write;
use std::path::PathBuf;

use crate::gfa::write::{path_steps, walk_steps};
use crate::gfa::{fields, lines, Gfa};
use crate::load::gfa_input;
use crate::utils::{stdout_writer, write_decimal};
use anyhow::{Context, Result};

/// Rename a GFA's segments to their order in the file, counting from 0,
/// everywhere they appear: S, L, C, P and W lines. Everything else on
/// those lines, and H lines, is written as it was. Comments and lines of
/// other types are left out.
///
/// For example:
/// ```bash
/// gfatk rename in.gfa > out.gfa
/// ```
pub fn rename_gfa(matches: &clap::ArgMatches) -> Result<()> {
    let input = gfa_input(matches.get_one::<PathBuf>("GFA"), "rename")?;
    let gfa = Gfa::index(&input)?;
    let links = gfa.links();
    let mut out = stdout_writer();
    let (mut segment, mut link, mut other) = (0u32, 0usize, 0usize);

    for line in lines(gfa.bytes()) {
        let context = || format!("Line {}", line.number);
        let missing =
            |what: &str, field: &str| format!("Line {}: {what} without its {field}", line.number);
        let b = line.bytes;
        match b {
            [b'H', b'\t', ..] | [b'H'] => {
                out.write_all(b)?;
                out.write_all(b"\n")?;
            }
            [b'S', b'\t', ..] => {
                // `S <name> <rest>`
                let mut f = fields(b);
                f.nth(1);
                out.write_all(b"S\t")?;
                write_decimal(&mut out, u64::from(segment))?;
                out.write_all(b"\t")?;
                out.write_all(f.remainder())?;
                out.write_all(b"\n")?;
                segment += 1;
            }
            [b'L', b'\t', ..] => {
                // `L <from> <orient> <to> <orient> [<rest>]`
                let l = links[link];
                link += 1;
                out.write_all(b"L\t")?;
                write_decimal(&mut out, u64::from(l.from()))?;
                out.write_all(&[b'\t', l.from_orient().as_byte(), b'\t'])?;
                write_decimal(&mut out, u64::from(l.to()))?;
                out.write_all(&[b'\t', l.to_orient().as_byte()])?;
                write_rest(&mut out, fields(b).skip(5))?;
            }
            [b'C', b'\t', ..] => {
                // `C <container> <orient> <contained> <orient> <rest>`
                let f: Vec<&[u8]> = fields(b).collect();
                let container = f.get(1).with_context(|| missing("a C line", "container"))?;
                let contained = f
                    .get(3)
                    .with_context(|| missing("a C line", "contained segment"))?;
                let container = gfa.id_or_err(container).with_context(context)?;
                let contained = gfa.id_or_err(contained).with_context(context)?;
                out.write_all(b"C\t")?;
                write!(out, "{container}\t")?;
                out.write_all(f[2])?;
                write!(out, "\t{contained}")?;
                write_rest(&mut out, f.into_iter().skip(4))?;
            }
            [b'P', b'\t', ..] => {
                // `P <name> <steps> <rest>`
                let f: Vec<&[u8]> = fields(b).collect();
                let list = f
                    .get(2)
                    .with_context(|| missing("a P line", "segment list"))?;
                out.write_all(b"P\t")?;
                out.write_all(f[1])?;
                out.write_all(b"\t")?;
                for (i, step) in path_steps(list).enumerate() {
                    let (name, o) = step.with_context(context)?;
                    if i > 0 {
                        out.write_all(b",")?;
                    }
                    write_decimal(
                        &mut out,
                        u64::from(gfa.id_or_err(name).with_context(context)?),
                    )?;
                    out.write_all(&[o.as_byte()])?;
                }
                write_rest(&mut out, f.into_iter().skip(3))?;
            }
            [b'W', b'\t', ..] => {
                // `W <sample> <hap> <seq id> <start> <end> <walk> <rest>`
                let f: Vec<&[u8]> = fields(b).collect();
                let walk = f
                    .get(6)
                    .with_context(|| missing("a W line", "walk (7th field)"))?;
                out.write_all(&f[..6].join(&b'\t'))?;
                out.write_all(b"\t")?;
                for step in walk_steps(walk) {
                    let (name, o) = step.with_context(context)?;
                    out.write_all(if o.is_reverse() { b"<" } else { b">" })?;
                    write_decimal(
                        &mut out,
                        u64::from(gfa.id_or_err(name).with_context(context)?),
                    )?;
                }
                write_rest(&mut out, f.into_iter().skip(7))?;
            }
            [] | [b'#', ..] => {}
            _ => other += 1,
        }
    }
    out.flush()?;
    if other > 0 {
        eprintln!("[-]\tLeft out {other} line(s) of a type gfatk doesn't read.");
    }
    Ok(())
}

/// Write the remaining fields, each after a tab, then end the line.
fn write_rest<'a>(out: &mut impl Write, rest: impl Iterator<Item = &'a [u8]>) -> Result<()> {
    for field in rest {
        out.write_all(b"\t")?;
        out.write_all(field)?;
    }
    out.write_all(b"\n")?;
    Ok(())
}
