//! Renaming a GFA's segments to numbers.

use std::io::Write;

use crate::error::{Error, Result};
use crate::gfa::{fields, lines, path_steps, walk_steps, Gfa};
use crate::utils::write_decimal;

/// Write `gfa` with each segment renamed to its number (its place in the
/// file, counting from 0) everywhere it appears: S, L, C, P and W lines.
/// Everything else on those lines, and H lines, is written as it was.
/// Comments and lines of other types are left out; returns how many of
/// the latter there were.
///
/// ```
/// use gfatk::{rename::write_renamed, Gfa};
///
/// let gfa = Gfa::from_bytes(b"S\tx\tAC\nS\ty\tGT\nL\tx\t+\ty\t-\t0M\nP\tp\tx+,y-\t*\n")?;
/// let mut out = Vec::new();
/// write_renamed(&gfa, &mut out)?;
/// assert_eq!(out, b"S\t0\tAC\nS\t1\tGT\nL\t0\t+\t1\t-\t0M\nP\tp\t0+,1-\t*\n");
/// # Ok::<(), gfatk::Error>(())
/// ```
pub fn write_renamed(gfa: &Gfa, out: &mut impl Write) -> Result<usize> {
    let links = gfa.links();
    let (mut segment, mut link, mut other) = (0u64, 0usize, 0usize);
    let id_of = |name: &[u8], line: usize| -> Result<u64> {
        Ok(gfa.id_or_err(name).map_err(|e| e.at_line(line))?.index() as u64)
    };

    for line in lines(gfa.bytes()) {
        let number = line.number;
        let missing = |what: &str| Error::parse(number, what.to_string());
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
                write_decimal(out, segment)?;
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
                write_decimal(out, l.from().index() as u64)?;
                out.write_all(&[b'\t', l.from_orient().as_byte(), b'\t'])?;
                write_decimal(out, l.to().index() as u64)?;
                out.write_all(&[b'\t', l.to_orient().as_byte()])?;
                write_rest(out, fields(b).skip(5))?;
            }
            [b'C', b'\t', ..] => {
                // `C <container> <orient> <contained> <orient> <rest>`
                let f: Vec<&[u8]> = fields(b).collect();
                let container = f
                    .get(1)
                    .ok_or_else(|| missing("a C line without its container"))?;
                let contained = f
                    .get(3)
                    .ok_or_else(|| missing("a C line without its contained segment"))?;
                out.write_all(b"C\t")?;
                write_decimal(out, id_of(container, number)?)?;
                out.write_all(b"\t")?;
                out.write_all(f[2])?;
                out.write_all(b"\t")?;
                write_decimal(out, id_of(contained, number)?)?;
                write_rest(out, f.into_iter().skip(4))?;
            }
            [b'P', b'\t', ..] => {
                // `P <name> <steps> <rest>`
                let f: Vec<&[u8]> = fields(b).collect();
                let list = f
                    .get(2)
                    .ok_or_else(|| missing("a P line without its segment list"))?;
                out.write_all(b"P\t")?;
                out.write_all(f[1])?;
                out.write_all(b"\t")?;
                for (i, step) in path_steps(list).enumerate() {
                    let (name, o) = step.map_err(|e| e.at_line(number))?;
                    if i > 0 {
                        out.write_all(b",")?;
                    }
                    write_decimal(out, id_of(name, number)?)?;
                    out.write_all(&[o.as_byte()])?;
                }
                write_rest(out, f.into_iter().skip(3))?;
            }
            [b'W', b'\t', ..] => {
                // `W <sample> <hap> <seq id> <start> <end> <walk> <rest>`
                let f: Vec<&[u8]> = fields(b).collect();
                let walk = f
                    .get(6)
                    .ok_or_else(|| missing("a W line without its walk (7th field)"))?;
                out.write_all(&f[..6].join(&b'\t'))?;
                out.write_all(b"\t")?;
                for step in walk_steps(walk) {
                    let (name, o) = step.map_err(|e| e.at_line(number))?;
                    out.write_all(if o.is_reverse() { b"<" } else { b">" })?;
                    write_decimal(out, id_of(name, number)?)?;
                }
                write_rest(out, f.into_iter().skip(7))?;
            }
            [] | [b'#', ..] => {}
            _ => other += 1,
        }
    }
    Ok(other)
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
