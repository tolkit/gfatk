//! A zero-copy index over a GFA (1.0 or 1.1) held in memory.
//!
//! [`Gfa::index`] reads the bytes once, numbering segments 0, 1, 2... in
//! file order and noting where the L lines are, then resolves each link's
//! segment names to those numbers. It keeps 16 bytes per segment (where
//! its line starts, and the lengths of its name and sequence) and 12 per
//! link. Names are looked up in a flat table when they are all numbers
//! (4 bytes per number, as vg, odgi, PGGB and minigraph-cactus number
//! segments), and otherwise in a hash table of segment numbers (about 5
//! bytes each) whose keys are the names in the file itself. Names,
//! sequences and tags are never copied: they are read from the input when
//! a command needs them, and lines are written back out byte for byte.
//!
//! Lines other than S and L (H, C, P, W, comments...) are not indexed;
//! commands that need them read them in a further pass over the bytes.

/// Graph algorithms over the index: adjacency, components, cycles, trimming.
pub mod graph;
/// Writing subgraphs and path sequences.
pub mod write;

use anyhow::{bail, Context, Result};
use hashbrown::{DefaultHashBuilder, HashTable};
use std::borrow::Cow;
use std::fmt;
use std::hash::BuildHasher;

/// The strand a segment is read on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Orientation {
    /// `+`: the segment as written.
    Forward,
    /// `-`: its reverse complement.
    Backward,
}

impl Orientation {
    /// `+` or `-`, as GFA writes it.
    pub fn from_byte(b: u8) -> Option<Self> {
        match b {
            b'+' => Some(Orientation::Forward),
            b'-' => Some(Orientation::Backward),
            _ => None,
        }
    }

    /// The other strand.
    pub fn flip(self) -> Self {
        match self {
            Orientation::Forward => Orientation::Backward,
            Orientation::Backward => Orientation::Forward,
        }
    }

    /// Whether this is the reverse strand.
    pub fn is_reverse(self) -> bool {
        self == Orientation::Backward
    }

    /// `b'+'` or `b'-'`.
    pub fn as_byte(self) -> u8 {
        match self {
            Orientation::Forward => b'+',
            Orientation::Backward => b'-',
        }
    }
}

impl fmt::Display for Orientation {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(match self {
            Orientation::Forward => "+",
            Orientation::Backward => "-",
        })
    }
}

/// A name or other bytes from the file, for messages.
pub fn show(bytes: &[u8]) -> Cow<'_, str> {
    String::from_utf8_lossy(bytes)
}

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

/// The lines of a buffer.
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

/// The tab-separated fields of a line.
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
#[derive(Clone, Copy, Debug)]
pub struct Tag<'a> {
    /// The two-character tag name.
    pub name: [u8; 2],
    /// Its type: `A`, `i`, `f`, `Z`, `J`, `H` or `B`.
    pub kind: u8,
    /// The value, unparsed.
    pub value: &'a [u8],
}

/// The well-formed optional fields among tab-separated `bytes`.
pub fn tags(bytes: &[u8]) -> impl Iterator<Item = Tag<'_>> {
    let fields = if bytes.is_empty() {
        Fields { rest: None }
    } else {
        fields(bytes)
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

impl Tag<'_> {
    /// The value as a number, for `f` and `i` tags.
    pub fn as_f32(&self) -> Result<f32> {
        let text = std::str::from_utf8(self.value).ok();
        let parsed = match self.kind {
            b'f' => text.and_then(|t| t.parse::<f32>().ok()),
            b'i' => text.and_then(|t| t.parse::<i64>().ok()).map(|i| i as f32),
            _ => bail!("{}: coverage should be Float()", show(&self.name)),
        };
        parsed.with_context(|| {
            format!(
                "Could not read {}:{}:{} as a number",
                show(&self.name),
                self.kind as char,
                show(self.value)
            )
        })
    }
}

/// An overlap that isn't a plain `<n>M` (or `*`, no overlap given).
pub const NO_OVERLAP: u32 = u32::MAX;
const REVERSE: u32 = 1 << 31;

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

#[derive(Clone, Copy, Debug)]
struct SegmentRecord {
    line: u64,
    name_len: u32,
    seq_len: u32,
}

/// A link (L line), with its segments as numbers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Link {
    from: u32,
    to: u32,
    overlap: u32,
}

impl Link {
    /// A link from `from` on strand `from_orient` to `to` on `to_orient`.
    pub fn new(
        from: u32,
        from_orient: Orientation,
        to: u32,
        to_orient: Orientation,
        overlap: u32,
    ) -> Self {
        let strand = |o: Orientation| if o.is_reverse() { REVERSE } else { 0 };
        Link {
            from: from | strand(from_orient),
            to: to | strand(to_orient),
            overlap,
        }
    }

    /// The segment the link leaves.
    pub fn from(&self) -> u32 {
        self.from & !REVERSE
    }

    /// The segment the link enters.
    pub fn to(&self) -> u32 {
        self.to & !REVERSE
    }

    /// The strand of the segment it leaves.
    pub fn from_orient(&self) -> Orientation {
        if self.from & REVERSE != 0 {
            Orientation::Backward
        } else {
            Orientation::Forward
        }
    }

    /// The strand of the segment it enters.
    pub fn to_orient(&self) -> Orientation {
        if self.to & REVERSE != 0 {
            Orientation::Backward
        } else {
            Orientation::Forward
        }
    }

    /// The overlap in bases, if its CIGAR was a plain `<n>M` or `*`.
    pub fn overlap(&self) -> Option<usize> {
        (self.overlap != NO_OVERLAP).then_some(self.overlap as usize)
    }

    fn key(&self) -> u64 {
        ((self.from as u64) << 32) | self.to as u64
    }
}

/// The index of a GFA's segments and links. See the module documentation.
pub struct Gfa<'a> {
    buf: &'a [u8],
    segments: Vec<SegmentRecord>,
    names: Names,
    links: Vec<Link>,
}

/// Segment names to numbers.
enum Names {
    /// Every name is a decimal number (as in vg, odgi, PGGB and
    /// minigraph-cactus graphs), none much larger than the number of
    /// segments: a flat table from name to segment, `u32::MAX` for none.
    Dense(Vec<u32>),
    /// Otherwise a hash table of segment numbers, keyed by the names in
    /// the file.
    Hashed(HashTable<u32>, DefaultHashBuilder),
}

/// A name as a number: decimal digits only, without a leading zero (so
/// `07` stays a name, distinct from `7`).
fn decimal(name: &[u8]) -> Option<u64> {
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

/// The line number of the line starting at `offset` (for messages).
fn line_number(buf: &[u8], offset: usize) -> usize {
    memchr::memchr_iter(b'\n', &buf[..offset]).count() + 1
}

/// The line starting at `offset`, numbered 0 (unknown).
fn line_at(buf: &[u8], offset: usize) -> Line<'_> {
    let rest = &buf[offset..];
    let mut bytes = &rest[..memchr::memchr(b'\n', rest).unwrap_or(rest.len())];
    if let [head @ .., b'\r'] = bytes {
        bytes = head;
    }
    Line {
        number: 0,
        offset,
        bytes,
    }
}

impl<'a> Gfa<'a> {
    /// Index the S and L lines of `buf`, in one pass over it: segments
    /// are numbered in file order, and links resolved once every segment
    /// is known (so S lines may come after the L lines that use them).
    pub fn index(buf: &'a [u8]) -> Result<Self> {
        let mut segments = Vec::new();
        let mut numbers: Option<Vec<u64>> = Some(Vec::new());
        let mut link_lines: Vec<u64> = Vec::new();
        for line in lines(buf) {
            match line.bytes {
                [b'S', b'\t', ..] => {
                    let (name, seq) = segment_fields(line)?.expect("an S line");
                    let too_long = || {
                        format!(
                            "Line {}: segment {} is longer than 4 Gbp",
                            line.number,
                            show(name)
                        )
                    };
                    segments.push(SegmentRecord {
                        line: line.offset as u64,
                        name_len: u32::try_from(name.len()).ok().with_context(too_long)?,
                        seq_len: u32::try_from(seq.len()).ok().with_context(too_long)?,
                    });
                    if let Some(n) = &mut numbers {
                        match decimal(name) {
                            Some(v) => n.push(v),
                            None => numbers = None,
                        }
                    }
                }
                [b'L', b'\t', ..] => link_lines.push(line.offset as u64),
                _ => {}
            }
        }
        if segments.len() >= REVERSE as usize {
            bail!("More than 2^31 segments: too many for gfatk");
        }
        let names = Self::name_index(buf, &segments, numbers)?;
        let mut gfa = Gfa {
            buf,
            segments,
            names,
            links: Vec::with_capacity(link_lines.len()),
        };
        for &offset in &link_lines {
            let line = line_at(buf, offset as usize);
            let link = match gfa.resolve_link(line) {
                Ok(link) => link,
                Err(_) => {
                    // again, with the line number for the message
                    let numbered = Line {
                        number: line_number(buf, line.offset),
                        ..line
                    };
                    return Err(gfa
                        .resolve_link(numbered)
                        .expect_err("the same line fails twice"));
                }
            };
            gfa.links.push(link);
        }
        Ok(gfa)
    }

    fn name_index(
        buf: &[u8],
        segments: &[SegmentRecord],
        numbers: Option<Vec<u64>>,
    ) -> Result<Names> {
        let duplicate = |id: usize| {
            let s = &segments[id];
            anyhow::anyhow!(
                "Line {}: segment {} is defined twice",
                line_number(buf, s.line as usize),
                show(segment_name(buf, s))
            )
        };
        if let Some(numbers) = numbers {
            let largest = numbers.iter().copied().max().unwrap_or(0);
            if largest <= 4 * numbers.len() as u64 + (1 << 20) {
                let mut dense = vec![u32::MAX; largest as usize + 1];
                for (id, &v) in numbers.iter().enumerate() {
                    let slot = &mut dense[v as usize];
                    if *slot != u32::MAX {
                        return Err(duplicate(id));
                    }
                    *slot = id as u32;
                }
                return Ok(Names::Dense(dense));
            }
        }
        let hasher = DefaultHashBuilder::default();
        let mut table = HashTable::with_capacity(segments.len());
        for (id, s) in segments.iter().enumerate() {
            let name = segment_name(buf, s);
            let hash = hasher.hash_one(name);
            match table.entry(
                hash,
                |&i: &u32| segment_name(buf, &segments[i as usize]) == name,
                |&i: &u32| hasher.hash_one(segment_name(buf, &segments[i as usize])),
            ) {
                hashbrown::hash_table::Entry::Occupied(_) => return Err(duplicate(id)),
                hashbrown::hash_table::Entry::Vacant(slot) => {
                    slot.insert(id as u32);
                }
            }
        }
        Ok(Names::Hashed(table, hasher))
    }

    fn resolve_link(&self, line: Line<'_>) -> Result<Link> {
        let l = link_fields(line)?.expect("an L line");
        let id = |name: &[u8]| {
            self.id(name).with_context(|| {
                format!(
                    "Line {}: a link to or from segment {}, which no S line defines",
                    line.number,
                    show(name)
                )
            })
        };
        Ok(Link::new(
            id(l.from)?,
            l.from_orient,
            id(l.to)?,
            l.to_orient,
            parse_overlap(l.cigar),
        ))
    }

    /// The bytes indexed.
    pub fn bytes(&self) -> &'a [u8] {
        self.buf
    }

    /// The number of segments (S lines).
    pub fn segment_count(&self) -> usize {
        self.segments.len()
    }

    /// The links (L lines), in file order.
    pub fn links(&self) -> &[Link] {
        &self.links
    }

    /// A segment's name.
    pub fn name(&self, id: u32) -> &'a [u8] {
        segment_name(self.buf, &self.segments[id as usize])
    }

    fn seq_start(&self, s: &SegmentRecord) -> usize {
        s.line as usize + 2 + s.name_len as usize + 1
    }

    /// A segment's sequence as written (possibly `*`).
    pub fn seq(&self, id: u32) -> &'a [u8] {
        let s = &self.segments[id as usize];
        let start = self.seq_start(s);
        &self.buf[start..start + s.seq_len as usize]
    }

    /// A segment's optional fields, tab-separated as written.
    pub fn segment_tags(&self, id: u32) -> &'a [u8] {
        let s = &self.segments[id as usize];
        let seq_end = self.seq_start(s) + s.seq_len as usize;
        let rest = &self.buf[seq_end..];
        let line_end = memchr::memchr(b'\n', rest).unwrap_or(rest.len());
        let mut tail = &rest[..line_end];
        if let [head @ .., b'\r'] = tail {
            tail = head;
        }
        tail.strip_prefix(b"\t").unwrap_or(&[])
    }

    /// A segment's length: its sequence's, or its `LN` tag's if the
    /// sequence is `*`.
    pub fn seq_len(&self, id: u32) -> usize {
        let seq = self.seq(id);
        if seq != b"*" {
            return seq.len();
        }
        tags(self.segment_tags(id))
            .find(|t| &t.name == b"LN" && t.kind == b'i')
            .and_then(|t| std::str::from_utf8(t.value).ok()?.parse().ok())
            .unwrap_or(0)
    }

    /// The number of the segment called `name`.
    pub fn id(&self, name: &[u8]) -> Option<u32> {
        match &self.names {
            Names::Dense(dense) => {
                let id = *dense.get(decimal(name)? as usize)?;
                (id != u32::MAX).then_some(id)
            }
            Names::Hashed(table, hasher) => table
                .find(hasher.hash_one(name), |&i| self.name(i) == name)
                .copied(),
        }
    }

    /// As [`Gfa::id`], with an error naming the segment if it's missing.
    pub fn id_or_err(&self, name: &[u8]) -> Result<u32> {
        self.id(name)
            .with_context(|| format!("Segment {} is not in the GFA", show(name)))
    }

    /// Look links up by their ends.
    pub fn link_lookup(&self) -> Result<LinkLookup<'_>> {
        LinkLookup::new(self.segments.len(), &self.links)
    }

    /// Each link's `ec`/`EC` coverage tag, in the order of [`Gfa::links`].
    pub fn link_coverages(&self) -> Result<Vec<Option<i64>>> {
        let mut coverages = Vec::with_capacity(self.links.len());
        for line in lines(self.buf) {
            if let Some(l) = link_fields(line)? {
                coverages
                    .push(link_coverage(l.tags).with_context(|| format!("Line {}", line.number))?);
            }
        }
        Ok(coverages)
    }

    /// Each link's overlap CIGAR as written, in the order of [`Gfa::links`].
    pub fn link_cigars(&self) -> Result<Vec<&'a [u8]>> {
        let mut cigars = Vec::with_capacity(self.links.len());
        for line in lines(self.buf) {
            if let Some(l) = link_fields(line)? {
                cigars.push(l.cigar);
            }
        }
        Ok(cigars)
    }

    /// A link's overlap in bases, or an error naming it if its CIGAR was
    /// more than a plain `<n>M` or `*`.
    pub fn overlap_of(&self, link: &Link) -> Result<usize> {
        link.overlap().with_context(|| {
            format!(
                "The link {}{} -> {}{} has an overlap CIGAR other than <n>M or *, which gfatk can't use",
                show(self.name(link.from())),
                link.from_orient(),
                show(self.name(link.to())),
                link.to_orient()
            )
        })
    }
}

fn segment_name<'a>(buf: &'a [u8], s: &SegmentRecord) -> &'a [u8] {
    let start = s.line as usize + 2;
    &buf[start..start + s.name_len as usize]
}

/// The name and sequence of an S line, or `None` for other lines.
pub fn segment_fields(line: Line<'_>) -> Result<Option<(&[u8], &[u8])>> {
    if !line.bytes.starts_with(b"S\t") {
        return Ok(None);
    }
    let mut f = fields(&line.bytes[2..]);
    let name = f
        .next()
        .filter(|n| !n.is_empty())
        .with_context(|| format!("Line {}: an S line without a segment name", line.number))?;
    let seq = f.next().with_context(|| {
        format!(
            "Line {}: segment {} has no sequence field",
            line.number,
            show(name)
        )
    })?;
    Ok(Some((name, seq)))
}

/// The fields of an L line.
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

/// The fields of an L line, or `None` for other lines.
pub fn link_fields(line: Line<'_>) -> Result<Option<LinkFields<'_>>> {
    if !line.bytes.starts_with(b"L\t") {
        return Ok(None);
    }
    let mut f = fields(&line.bytes[2..]);
    let mut next = |what: &str| {
        f.next()
            .filter(|x| !x.is_empty())
            .with_context(|| format!("Line {}: an L line without its {what}", line.number))
    };
    let from = next("first segment")?;
    let from_orient = orientation(next("first orientation")?, line.number)?;
    let to = next("second segment")?;
    let to_orient = orientation(next("second orientation")?, line.number)?;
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

fn orientation(field: &[u8], line: usize) -> Result<Orientation> {
    match field {
        [b] => Orientation::from_byte(*b),
        _ => None,
    }
    .with_context(|| format!("Line {line}: orientation {} is not + or -", show(field)))
}

/// A link's edge coverage: its `ec` or `EC` tag, which must be an integer.
pub fn link_coverage(tags_bytes: &[u8]) -> Result<Option<i64>> {
    for tag in tags(tags_bytes) {
        if &tag.name == b"ec" || &tag.name == b"EC" {
            let value = (tag.kind == b'i')
                .then(|| std::str::from_utf8(tag.value).ok()?.parse::<i64>().ok())
                .flatten();
            return match value {
                Some(v) => Ok(Some(v)),
                None => bail!("Could not find integer {}:i:<i64> tag.", show(&tag.name)),
            };
        }
    }
    Ok(None)
}

/// Links found by their ends. A link also stands for its reverse
/// complement: `L a + b -` is b+ -> a- read on the other strand. A link
/// written out explicitly wins over one implied that way; of links
/// written more than once, the last wins, and of reverse complements, the
/// first (as gfatk has always resolved them).
///
/// Each segment's links (at either end) are listed together, in file
/// order, so a lookup reads one short list. In graphs numbered along
/// their paths, as pangenome graphs are, consecutive steps of a path read
/// neighbouring lists, which keeps walking a path cache-friendly.
pub struct LinkLookup<'g> {
    links: &'g [Link],
    incident: graph::Csr,
}

impl<'g> LinkLookup<'g> {
    fn new(n_segments: usize, links: &'g [Link]) -> Result<Self> {
        let incident = graph::Csr::incident_links(n_segments, links)?;
        Ok(LinkLookup { links, incident })
    }

    /// The link from `from` on `from_orient` to `to` on `to_orient`,
    /// written that way or as its reverse complement.
    pub fn get(
        &self,
        from: u32,
        from_orient: Orientation,
        to: u32,
        to_orient: Orientation,
    ) -> Option<&'g Link> {
        let written = Link::new(from, from_orient, to, to_orient, 0).key();
        let reverse = Link::new(to, to_orient.flip(), from, from_orient.flip(), 0).key();
        let (mut found, mut implied) = (None, None);
        for &j in self.incident.neighbours(from) {
            let link = &self.links[j as usize];
            let key = link.key();
            if key == written {
                found = Some(link);
            } else if key == reverse && implied.is_none() {
                implied = Some(link);
            }
        }
        found.or(implied)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const GFA: &[u8] = b"H\tVN:Z:1.0\r\n\
S\ta\tACGT\tll:f:30.0\tLN:i:4\n\
L\ta\t+\tb\t-\t2M\tec:i:7\n\
S\tb\t*\tLN:i:9\n\
# a comment\n\
L\tb\t+\ta\t+\t*\n\
P\tp\ta+,b-\t*";

    #[test]
    fn test_index_numbers_segments_in_file_order_and_resolves_links_either_side() {
        let gfa = Gfa::index(GFA).unwrap();
        assert_eq!(gfa.segment_count(), 2);
        assert_eq!(gfa.name(0), b"a");
        assert_eq!(gfa.seq(0), b"ACGT");
        assert_eq!(gfa.segment_tags(0), b"ll:f:30.0\tLN:i:4");
        assert_eq!(gfa.seq_len(1), 9);
        assert_eq!(gfa.segment_tags(1), b"LN:i:9");
        assert_eq!(gfa.id(b"b"), Some(1));
        assert_eq!(gfa.id(b"c"), None);
        let l = gfa.links();
        assert_eq!(l.len(), 2);
        assert_eq!((l[0].from(), l[0].from_orient()), (0, Orientation::Forward));
        assert_eq!((l[0].to(), l[0].to_orient()), (1, Orientation::Backward));
        assert_eq!(l[0].overlap(), Some(2));
        assert_eq!(l[1].overlap(), Some(0));
        assert_eq!(gfa.link_coverages().unwrap(), vec![Some(7), None]);
        assert_eq!(gfa.link_cigars().unwrap(), vec![&b"2M"[..], b"*"]);
    }

    #[test]
    fn test_index_rejects_duplicates_and_undefined_segments() {
        assert!(Gfa::index(b"S\ta\tA\nS\ta\tC\n").is_err());
        assert!(Gfa::index(b"S\ta\tA\nL\ta\t+\tz\t+\t0M\n").is_err());
        assert!(Gfa::index(b"S\ta\tA\nL\ta\t+\ta\tx\t0M\n").is_err());
    }

    #[test]
    fn test_names_numeric_or_not_and_links_before_segments() {
        // numbers: a flat table; 2 and 03 aren't segments
        let gfa = Gfa::index(b"L\t1\t+\t3\t-\t*\nS\t3\tA\nS\t1\tC\n").unwrap();
        assert!(matches!(gfa.names, Names::Dense(_)));
        assert_eq!((gfa.id(b"3"), gfa.id(b"1")), (Some(0), Some(1)));
        assert_eq!(
            (gfa.id(b"2"), gfa.id(b"03"), gfa.id(b"x")),
            (None, None, None)
        );
        assert_eq!((gfa.links()[0].from(), gfa.links()[0].to()), (1, 0));
        // a leading zero makes a name, not a number: 7 and 07 differ
        let gfa = Gfa::index(b"S\t7\tA\nS\t07\tC\n").unwrap();
        assert!(matches!(gfa.names, Names::Hashed(..)));
        assert_eq!((gfa.id(b"7"), gfa.id(b"07")), (Some(0), Some(1)));
        // numbers too sparse for a flat table
        let gfa = Gfa::index(b"S\t1\tA\nS\t99999999999\tC\n").unwrap();
        assert!(matches!(gfa.names, Names::Hashed(..)));
        assert_eq!(gfa.id(b"99999999999"), Some(1));
        // duplicates and bad links are errors that give the line
        let e = Gfa::index(b"S\t1\tA\nS\t1\tC\n").err().unwrap();
        assert!(
            format!("{e:#}").contains("Line 2: segment 1 is defined twice"),
            "{e:#}"
        );
        let e = Gfa::index(b"S\ta\tA\nH\nL\ta\t+\tz\t+\t0M\n")
            .err()
            .unwrap();
        assert!(format!("{e:#}").contains("Line 3:"), "{e:#}");
    }

    #[test]
    fn test_link_lookup_finds_reverse_complements() {
        let gfa = Gfa::index(GFA).unwrap();
        let lookup = gfa.link_lookup().unwrap();
        use Orientation::{Backward as B, Forward as F};
        // as written: a+ -> b-
        assert!(lookup.get(0, F, 1, B).is_some());
        // read on the other strand: b+ -> a-
        assert_eq!(lookup.get(1, F, 0, B).unwrap().overlap(), Some(2));
        assert!(lookup.get(0, F, 1, F).is_none());
    }

    #[test]
    fn test_link_lookup_prefers_written_links_then_the_last_of_them() {
        use Orientation::{Backward as B, Forward as F};
        // a+ -> b+ written twice (overlaps 1, then 2), and implied twice by
        // b- -> a- (overlaps 3, then 4)
        let gfa = Gfa::index(
            b"S\ta\tAAAA\nS\tb\tCCCC\nL\tb\t-\ta\t-\t3M\nL\ta\t+\tb\t+\t1M\nL\tb\t-\ta\t-\t4M\nL\ta\t+\tb\t+\t2M\n",
        )
        .unwrap();
        let lookup = gfa.link_lookup().unwrap();
        assert_eq!(lookup.get(0, F, 1, F).unwrap().overlap(), Some(2));
        assert_eq!(lookup.get(1, B, 0, B).unwrap().overlap(), Some(4));
        // only implied: the first
        let gfa =
            Gfa::index(b"S\ta\tAAAA\nS\tb\tCCCC\nL\tb\t-\ta\t-\t3M\nL\tb\t-\ta\t-\t4M\n").unwrap();
        let lookup = gfa.link_lookup().unwrap();
        assert_eq!(lookup.get(0, F, 1, F).unwrap().overlap(), Some(3));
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
        let t: Vec<_> = tags(b"ll:f:3.5\tbad\tec:i:4").collect();
        assert_eq!(t.len(), 2);
        assert_eq!(t[0].as_f32().unwrap(), 3.5);
        assert_eq!(t[1].as_f32().unwrap(), 4.0);
        assert_eq!(link_coverage(b"xx:Z:a\tEC:i:12").unwrap(), Some(12));
        assert!(link_coverage(b"ec:f:1.5").is_err());
    }
}
