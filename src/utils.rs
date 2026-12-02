use anyhow::{bail, Context, Result};
use std::io::{BufWriter, IsTerminal, StdoutLock, Write};

/// A large buffer in front of STDOUT. Remember to flush it.
pub fn stdout_writer() -> BufWriter<StdoutLock<'static>> {
    BufWriter::with_capacity(1 << 20, std::io::stdout().lock())
}

/// Write a number in decimal, without the formatting machinery.
pub fn write_decimal(out: &mut impl Write, mut value: u64) -> std::io::Result<()> {
    let mut digits = [0u8; 20];
    let mut start = digits.len();
    loop {
        start -= 1;
        digits[start] = b'0' + (value % 10) as u8;
        value /= 10;
        if value == 0 {
            break;
        }
    }
    out.write_all(&digits[start..])
}

/// Format a sequence length (`usize`) to kilobases.
pub fn format_usize_to_kb(num: usize) -> String {
    let div = num as f32 / 1000f32;
    format!("{:.2}Kb", div)
}

/// Check if there is anything coming from STDIN.
pub fn is_stdin() -> bool {
    !std::io::stdin().is_terminal()
}

/// Parse a CIGAR string slice into an overlap length.
pub fn parse_cigar(cigar: &[u8]) -> Result<usize> {
    // check it ends with an M
    if !cigar.ends_with(b"M") {
        bail!(
            "CIGAR string did not end with M: {}",
            std::str::from_utf8(cigar).with_context(|| format!("Malformed UTF8: {:?}", cigar))?
        );
    }
    let digits = &cigar[..cigar.len() - 1];
    let string_rep =
        std::str::from_utf8(digits).with_context(|| format!("Malformed UTF8: {:?}", digits))?;
    string_rep
        .parse::<usize>()
        .with_context(|| format!("{} could not be parsed to <usize>", string_rep))
}

/// Each base's complement: A/C/G/T and N either case, anything else to N.
const COMPLEMENT: [u8; 256] = {
    let mut table = [b'N'; 256];
    let pairs = [
        (b'A', b'T'),
        (b'C', b'G'),
        (b'G', b'C'),
        (b'T', b'A'),
        (b'N', b'N'),
        (b'a', b't'),
        (b'c', b'g'),
        (b'g', b'c'),
        (b't', b'a'),
        (b'n', b'n'),
    ];
    let mut i = 0;
    while i < pairs.len() {
        table[pairs[i].0 as usize] = pairs[i].1;
        i += 1;
    }
    table
};

/// Reverse complement a string slice.
pub fn reverse_complement(dna: &[u8]) -> Vec<u8> {
    dna.iter().rev().map(|&b| COMPLEMENT[b as usize]).collect()
}

/// Write the reverse complement of `dna` in chunks, without holding it all.
pub fn write_reverse_complement(dna: &[u8], out: &mut impl Write) -> std::io::Result<()> {
    let mut chunk = [0u8; 1 << 16];
    for piece in dna.rchunks(chunk.len()) {
        let n = piece.len();
        for (slot, &b) in chunk[..n].iter_mut().zip(piece.iter().rev()) {
            *slot = COMPLEMENT[b as usize];
        }
        out.write_all(&chunk[..n])?;
    }
    Ok(())
}

/// 1 for G/C, 2 for A/T (either case), 0 otherwise.
const BASE_CLASS: [u8; 256] = {
    let mut table = [0u8; 256];
    let gc = b"GCgc";
    let at = b"ATat";
    let mut i = 0;
    while i < 4 {
        table[gc[i] as usize] = 1;
        table[at[i] as usize] = 2;
        i += 1;
    }
    table
};

/// The G+C and A+C+G+T counts of a sequence, either case.
pub fn gc_counts(dna: &[u8]) -> (u64, u64) {
    let mut counts = [0u64; 3];
    for &b in dna {
        counts[BASE_CLASS[b as usize] as usize] += 1;
    }
    (counts[1], counts[1] + counts[2])
}

/// Calculate the GC content of a string slice: G+C over A+C+G+T (NaN if
/// there are none).
pub fn gc_content(dna: &[u8]) -> f32 {
    let (gc, acgt) = gc_counts(dna);
    gc as f32 / acgt as f32
}

#[cfg(test)]
mod tests {

    use super::*;

    #[test]
    fn test_gc_content() {
        let dna_bytes = vec![b'A', b'G', b'G', b'T', b'T', b'C'];

        let gc = gc_content(&dna_bytes);

        assert_eq!(gc, 0.5);
        assert!(gc_content(b"NNN").is_nan());
    }

    #[test]
    fn test_cigar_parse() {
        let cigar_ok = "120M".as_bytes();
        let cigar_err = "30M10D20M5I10M".as_bytes();

        let parsed_cigar = parse_cigar(cigar_ok).is_ok();
        let parsed_cigar2 = parse_cigar(cigar_err).is_err();

        assert!(parsed_cigar);
        assert!(parsed_cigar2);
    }

    #[test]
    fn test_write_decimal() {
        for v in [0u64, 7, 10, 4294967295, u64::MAX] {
            let mut out = Vec::new();
            write_decimal(&mut out, v).unwrap();
            assert_eq!(out, v.to_string().into_bytes());
        }
    }

    #[test]
    fn test_reverse_complement() {
        assert_eq!(reverse_complement(b"AACGTnx"), b"NnACGTT".to_vec());
        let long: Vec<u8> = (0..200_000).map(|i| b"ACGTTG"[i % 6]).collect();
        let mut out = Vec::new();
        write_reverse_complement(&long, &mut out).unwrap();
        assert_eq!(out, reverse_complement(&long));
    }
}
