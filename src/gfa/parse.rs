//! Parsing GFA lines in place: lines, tab-separated fields, optional
//! fields (tags), S and L line fields, overlaps, and path and walk steps.
//! Nothing here allocates.

use super::{show, Orientation};
use crate::error::{Error, ErrorKind, Result};

/// One line of the input: its number (from 1), where it starts, and its
/// bytes without the line ending (`\n` or `\r\n`).
#[derive(Clone, Copy, Debug)]
pub struct Line<'a> {
    /// The line number, counting from 1.
    pub number: usize,
    /// The byte offset of the line's start.
    pub offset: usize,
    /// The line, without its ending.
    pub bytes: &'a [u8],
}

/// The lines of a buffer; see [`lines`].
pub struct Lines<'a> {
    buf: &'a [u8],
    pos: usize,
    number: usize,
}

/// Iterate over the lines of `buf`.
pub fn lines(buf: &[u8]) -> Lines<'_> {
    Lines {
        buf,
        pos: 0,
        number: 0,
    }
}

impl<'a> Iterator for Lines<'a> {
    type Item = Line<'a>;

    fn next(&mut self) -> Option<Line<'a>> {
        if self.pos >= self.buf.len() {
            return None;
        }
        let start = self.pos;
        let end = match memchr::memchr(b'\n', &self.buf[start..]) {
            Some(i) => {
                self.pos = start + i + 1;
                start + i
            }
            None => {
                self.pos = self.buf.len();
                self.buf.len()
            }
        };
        self.number += 1;
        let mut bytes = &self.buf[start..end];
        if let [head @ .., b'\r'] = bytes {
            bytes = head;
        }
        Some(Line {
            number: self.number,
            offset: start,
            bytes,
        })
    }
}

/// The number of the line starting at `offset` (for messages: it counts
/// every line before it).
pub fn line_number(buf: &[u8], offset: usize) -> usize {
    memchr::memchr_iter(b'\n', &buf[..offset]).count() + 1
}

/// The line starting at `offset`, without its ending.
pub(crate) fn line_at(buf: &[u8], offset: usize) -> &[u8] {
    let rest = &buf[offset..];
    let bytes = &rest[..memchr::memchr(b'\n', rest).unwrap_or(rest.len())];
    bytes.strip_suffix(b"\r").unwrap_or(bytes)
}

/// The tab-separated fields of a line; see [`fields`].
pub struct Fields<'a> {
    rest: Option<&'a [u8]>,
}

/// Split a line at its tabs.
pub fn fields(line: &[u8]) -> Fields<'_> {
    Fields { rest: Some(line) }
}

impl<'a> Iterator for Fields<'a> {
    type Item = &'a [u8];

    fn next(&mut self) -> Option<&'a [u8]> {
        let rest = self.rest?;
        match memchr::memchr(b'\t', rest) {
            Some(i) => {
                self.rest = Some(&rest[i + 1..]);
                Some(&rest[..i])
            }
            None => {
                self.rest = None;
                Some(rest)
            }
        }
    }
}

impl<'a> Fields<'a> {
    /// Everything not yet split off, tabs and all (the optional fields,
    /// once the required ones are taken).
    pub fn remainder(&self) -> &'a [u8] {
        self.rest.unwrap_or(&[])
    }
}

/// An optional field, `XX:T:value`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tag<'a> {
    /// The two-character tag name.
    pub name: [u8; 2],
    /// Its type: `A`, `i`, `f`, `Z`, `J`, `H` or `B`.
    pub kind: u8,
    /// The value, unparsed.
    pub value: &'a [u8],
}

/// The well-formed optional fields among tab-separated `bytes` (others
/// are skipped).
pub fn tags(bytes: &[u8]) -> impl Iterator<Item = Tag<'_>> {
    let fields = Fields {
        rest: (!bytes.is_empty()).then_some(bytes),
    };
    fields.filter_map(|f| match f {
        [a, b, b':', kind, b':', value @ ..] => Some(Tag {
            name: [*a, *b],
            kind: *kind,
            value,
        }),
        _ => None,
    })
}

impl<'a> Tag<'a> {
    fn unreadable(&self, what: &str) -> Error {
        Error::invalid(format!(
            "Could not read {}:{}:{} as {what}",
            show(&self.name),
            self.kind as char,
            show(self.value)
        ))
    }

    /// The value as a number, for `f` and `i` tags.
    pub fn as_f32(&self) -> Result<f32> {
        let text = std::str::from_utf8(self.value).ok();
        let parsed = match self.kind {
            b'f' => text.and_then(|t| t.parse::<f32>().ok()),
            b'i' => text.and_then(|t| t.parse::<i64>().ok()).map(|i| i as f32),
            _ => {
                return Err(Error::invalid(format!(
                    "{}: coverage should be Float()",
                    show(&self.name)
                )))
            }
        };
        parsed.ok_or_else(|| self.unreadable("a number"))
    }

    /// The value of an `i` tag.
    pub fn as_i64(&self) -> Result<i64> {
        (self.kind == b'i')
            .then(|| std::str::from_utf8(self.value).ok()?.parse().ok())
            .flatten()
            .ok_or_else(|| self.unreadable("an integer"))
    }

    /// The value of a `Z` (or `A`) tag, as text.
    pub fn as_str(&self) -> Result<&'a str> {
        (self.kind == b'Z' || self.kind == b'A')
            .then(|| std::str::from_utf8(self.value).ok())
            .flatten()
            .ok_or_else(|| self.unreadable("text"))
    }
}

/// An overlap that isn't a plain `<n>M` (or `*`, no overlap given).
pub const NO_OVERLAP: u32 = u32::MAX;

/// The overlap a link's CIGAR declares, in bases: `<n>M`, or `*`/empty
/// for none given. Anything else is [`NO_OVERLAP`].
pub fn parse_overlap(cigar: &[u8]) -> u32 {
    match cigar {
        b"*" | b"" => 0,
        [digits @ .., b'M'] if !digits.is_empty() && digits.iter().all(u8::is_ascii_digit) => {
            std::str::from_utf8(digits)
                .ok()
                .and_then(|d| d.parse::<u32>().ok())
                .filter(|&n| n != NO_OVERLAP)
                .unwrap_or(NO_OVERLAP)
        }
        _ => NO_OVERLAP,
    }
}

/// A name as a number: decimal digits only, without a leading zero (so
/// `07` stays a name, distinct from `7`).
pub(crate) fn decimal(name: &[u8]) -> Option<u64> {
    if name.is_empty() || name.len() > 18 || (name[0] == b'0' && name.len() > 1) {
        return None;
    }
    let mut value = 0u64;
    for &b in name {
        if !b.is_ascii_digit() {
            return None;
        }
        value = value * 10 + u64::from(b - b'0');
    }
    Some(value)
}

fn parse_error(message: impl Into<String>) -> Error {
    Error::new(ErrorKind::Parse, message)
}

/// The name and sequence of an S line, or `None` for other lines. Errors
/// carry no line number; the caller knows it.
pub fn segment_fields(line: &[u8]) -> Result<Option<(&[u8], &[u8])>> {
    let Some(rest) = line.strip_prefix(b"S\t") else {
        return Ok(None);
    };
    let mut f = fields(rest);
    let name = f
        .next()
        .filter(|n| !n.is_empty())
        .ok_or_else(|| parse_error("an S line without a segment name"))?;
    let seq = f
        .next()
        .ok_or_else(|| parse_error(format!("segment {} has no sequence field", show(name))))?;
    Ok(Some((name, seq)))
}

/// The fields of an L line.
#[derive(Clone, Copy, Debug)]
pub struct LinkFields<'a> {
    /// The segment the link leaves.
    pub from: &'a [u8],
    /// Its strand.
    pub from_orient: Orientation,
    /// The segment the link enters.
    pub to: &'a [u8],
    /// Its strand.
    pub to_orient: Orientation,
    /// The overlap CIGAR (`*` if the field is missing).
    pub cigar: &'a [u8],
    /// The optional fields, tab-separated.
    pub tags: &'a [u8],
}

/// The fields of an L line, or `None` for other lines. Errors carry no
/// line number; the caller knows it.
pub fn link_fields(line: &[u8]) -> Result<Option<LinkFields<'_>>> {
    let Some(rest) = line.strip_prefix(b"L\t") else {
        return Ok(None);
    };
    let mut f = fields(rest);
    let mut next = |what: &str| {
        f.next()
            .filter(|x| !x.is_empty())
            .ok_or_else(|| parse_error(format!("an L line without its {what}")))
    };
    let from = next("first segment")?;
    let from_orient = orientation(next("first orientation")?)?;
    let to = next("second segment")?;
    let to_orient = orientation(next("second orientation")?)?;
    let cigar = f.next().unwrap_or(b"*");
    Ok(Some(LinkFields {
        from,
        from_orient,
        to,
        to_orient,
        cigar,
        tags: f.remainder(),
    }))
}

fn orientation(field: &[u8]) -> Result<Orientation> {
    match field {
        [b] => Orientation::from_byte(*b),
        _ => None,
    }
    .ok_or_else(|| parse_error(format!("orientation {} is not + or -", show(field))))
}

/// A link's edge coverage: its `ec` or `EC` tag, which must be an integer.
pub fn link_coverage(tags_bytes: &[u8]) -> Result<Option<i64>> {
    for tag in tags(tags_bytes) {
        if &tag.name == b"ec" || &tag.name == b"EC" {
            return tag.as_i64().map(Some).map_err(|_| {
                Error::invalid(format!(
                    "Could not find integer {}:i:<i64> tag.",
                    show(&tag.name)
                ))
            });
        }
    }
    Ok(None)
}

/// The steps of a P line's segment list, `a+,b-,...`.
pub fn path_steps(list: &[u8]) -> impl Iterator<Item = Result<(&[u8], Orientation)>> {
    list.split(|&b| b == b',').map(|step| match step {
        [name @ .., o] if !name.is_empty() => Orientation::from_byte(*o)
            .map(|o| (name, o))
            .ok_or_else(|| parse_error(format!("path step {} doesn't end in + or -", show(step)))),
        _ => Err(parse_error(format!(
            "empty or one-character path step {}",
            show(step)
        ))),
    })
}

/// The steps of a W line's walk, `>a<b...`.
pub fn walk_steps(walk: &[u8]) -> impl Iterator<Item = Result<(&[u8], Orientation)>> {
    let mut rest = walk;
    std::iter::from_fn(move || {
        let (&marker, after) = rest.split_first()?;
        let orient = match marker {
            b'>' => Orientation::Forward,
            b'<' => Orientation::Backward,
            _ => {
                rest = &[];
                return Some(Err(parse_error(format!(
                    "walk step doesn't start with > or <: {}",
                    show(walk)
                ))));
            }
        };
        let end = memchr::memchr2(b'>', b'<', after).unwrap_or(after.len());
        let name = &after[..end];
        rest = &after[end..];
        if name.is_empty() {
            return Some(Err(parse_error(format!(
                "empty walk step in {}",
                show(walk)
            ))));
        }
        Some(Ok((name, orient)))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use Orientation::{Backward as B, Forward as F};

    #[test]
    fn test_lines_handle_crlf_and_a_missing_last_newline() {
        let l: Vec<_> = lines(b"a\r\nbb\n\nc")
            .map(|l| (l.number, l.offset, l.bytes))
            .collect();
        assert_eq!(
            l,
            vec![(1, 0, &b"a"[..]), (2, 3, b"bb"), (3, 6, b""), (4, 7, b"c")]
        );
        assert_eq!(line_number(b"a\r\nbb\n\nc", 7), 4);
        assert_eq!(line_at(b"a\r\nbb\n", 0), b"a");
    }

    #[test]
    fn test_parse_overlap() {
        assert_eq!(parse_overlap(b"41M"), 41);
        assert_eq!(parse_overlap(b"0M"), 0);
        assert_eq!(parse_overlap(b"*"), 0);
        assert_eq!(parse_overlap(b"3M1I2M"), NO_OVERLAP);
        assert_eq!(parse_overlap(b"M"), NO_OVERLAP);
    }

    #[test]
    fn test_tags() {
        let t: Vec<_> = tags(b"ll:f:3.5\tbad\tec:i:4\tSN:Z:chr1").collect();
        assert_eq!(t.len(), 3);
        assert_eq!(t[0].as_f32().unwrap(), 3.5);
        assert_eq!(t[1].as_f32().unwrap(), 4.0);
        assert_eq!(t[1].as_i64().unwrap(), 4);
        assert_eq!(t[2].as_str().unwrap(), "chr1");
        assert!(t[0].as_i64().is_err());
        assert_eq!(link_coverage(b"xx:Z:a\tEC:i:12").unwrap(), Some(12));
        assert!(link_coverage(b"ec:f:1.5").is_err());
        assert_eq!(tags(b"").count(), 0);
    }

    #[test]
    fn test_segment_and_link_fields() {
        assert_eq!(
            segment_fields(b"S\tx\tACGT\tLN:i:4").unwrap(),
            Some((&b"x"[..], &b"ACGT"[..]))
        );
        assert!(segment_fields(b"L\tx").unwrap().is_none());
        assert!(segment_fields(b"S\tx").is_err());
        let l = link_fields(b"L\ta\t+\tb\t-\t3M\tec:i:2").unwrap().unwrap();
        assert_eq!(
            (l.from, l.from_orient, l.to, l.to_orient),
            (&b"a"[..], F, &b"b"[..], B)
        );
        assert_eq!((l.cigar, l.tags), (&b"3M"[..], &b"ec:i:2"[..]));
        assert_eq!(link_fields(b"L\ta\t+\tb\t-").unwrap().unwrap().cigar, b"*");
        assert!(link_fields(b"L\ta\tx\tb\t-\t0M").is_err());
    }

    #[test]
    fn test_steps() {
        let p: Vec<_> = path_steps(b"a+,bb-").map(Result::unwrap).collect();
        assert_eq!(p, vec![(&b"a"[..], F), (&b"bb"[..], B)]);
        assert!(path_steps(b"a+,b").any(|s| s.is_err()));
        let w: Vec<_> = walk_steps(b">a<bb>c").map(Result::unwrap).collect();
        assert_eq!(w, vec![(&b"a"[..], F), (&b"bb"[..], B), (&b"c"[..], F)]);
        assert!(walk_steps(b"a>b").any(|s| s.is_err()));
        assert_eq!(decimal(b"07"), None);
        assert_eq!(decimal(b"70"), Some(70));
    }
}
