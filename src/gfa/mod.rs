//! A zero-copy index over a GFA (1.0 or 1.1).
//!
//! [`Gfa`] reads the bytes once, numbering segments 0, 1, 2... in file
//! order and noting where the L lines are, then resolves each link's
//! segment names to those numbers. Large inputs are read on several
//! threads, with the same result. The index keeps 16 bytes per segment
//! (where its line starts, and the lengths of its name and sequence) and
//! 12 per link. Names are looked up in a flat table when they are all
//! numbers (4 bytes per number, as vg, odgi, PGGB and minigraph-cactus
//! number segments), and otherwise in a hash table of segment numbers
//! (about 5 bytes each) whose keys are the names in the file itself.
//! Names, sequences and tags are never copied: they are read from the
//! input when asked for, and lines can be written back out byte for byte.
//!
//! Lines other than S and L (H, C, P, W, comments...) are not indexed;
//! [`Gfa::paths`] and the writers in [`write`](mod@write) read them in a further pass.
//!
//! ```
//! use gfatk::{Gfa, Orientation};
//!
//! let gfa = Gfa::from_bytes(b"S\t1\tACGT\tll:f:30\nS\t2\tTTGA\nL\t1\t+\t2\t-\t2M\n")?;
//! assert_eq!(gfa.segment_count(), 2);
//! let one = gfa.id(b"1").unwrap();
//! assert_eq!(gfa.segment(one).sequence(), b"ACGT");
//! assert_eq!(gfa.segment(one).tag(*b"ll").unwrap().as_f32()?, 30.0);
//! let link = &gfa.links()[0];
//! assert_eq!((link.from(), link.to_orient(), link.overlap()), (one, Orientation::Backward, Some(2)));
//! # Ok::<(), gfatk::Error>(())
//! ```

pub mod graph;
pub mod parse;
pub mod write;

pub use parse::{
    fields, line_number, lines, link_coverage, link_fields, parse_overlap, path_steps,
    segment_fields, tags, walk_steps, Fields, Line, Lines, LinkFields, Tag, NO_OVERLAP,
};

use crate::error::{Error, ErrorKind, Result};
use crate::load::Input;
use hashbrown::{DefaultHashBuilder, HashTable};
use parse::{decimal, line_at};
use std::borrow::Cow;
use std::fmt;
use std::hash::BuildHasher;
use std::io::Read;
use std::path::Path;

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

/// The top bit of a link end: the reverse strand. So segment numbers stop
/// short of 2^31.
const REVERSE: u32 = 1 << 31;

/// A segment's number: its place among the S lines, counting from 0.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SegmentId(u32);

impl SegmentId {
    /// The segment numbered `index`.
    ///
    /// # Panics
    /// If `index` is 2^31 or more, more segments than gfatk can number.
    pub fn new(index: usize) -> Self {
        assert!(
            index < REVERSE as usize,
            "segment number {index} is too large"
        );
        SegmentId(index as u32)
    }

    /// Its number, to index a slice with.
    pub fn index(self) -> usize {
        self.0 as usize
    }

    pub(crate) fn raw(self) -> u32 {
        self.0
    }
}

impl From<SegmentId> for usize {
    fn from(id: SegmentId) -> usize {
        id.index()
    }
}

impl fmt::Display for SegmentId {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        self.0.fmt(f)
    }
}

/// A link (L line), with its segments as numbers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Link {
    from: u32,
    to: u32,
    overlap: u32,
}

impl Link {
    pub(crate) fn new(
        from: SegmentId,
        from_orient: Orientation,
        to: SegmentId,
        to_orient: Orientation,
        overlap: u32,
    ) -> Self {
        let strand = |o: Orientation| if o.is_reverse() { REVERSE } else { 0 };
        Link {
            from: from.raw() | strand(from_orient),
            to: to.raw() | strand(to_orient),
            overlap,
        }
    }

    /// The segment the link leaves.
    pub fn from(&self) -> SegmentId {
        SegmentId(self.from & !REVERSE)
    }

    /// The segment the link enters.
    pub fn to(&self) -> SegmentId {
        SegmentId(self.to & !REVERSE)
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

    /// The same link read on the other strand: `a+ -> b-` is `b+ -> a-`.
    pub fn reversed(&self) -> Link {
        Link {
            from: self.to ^ REVERSE,
            to: self.from ^ REVERSE,
            overlap: self.overlap,
        }
    }

    pub(crate) fn src(&self) -> u32 {
        self.from & !REVERSE
    }

    pub(crate) fn dst(&self) -> u32 {
        self.to & !REVERSE
    }

    fn key(&self) -> u64 {
        ((self.from as u64) << 32) | self.to as u64
    }
}

#[derive(Clone, Copy, Debug)]
struct SegmentRecord {
    line: u64,
    name_len: u32,
    seq_len: u32,
}

fn segment_name<'b>(buf: &'b [u8], s: &SegmentRecord) -> &'b [u8] {
    let start = s.line as usize + 2;
    &buf[start..start + s.name_len as usize]
}

/// Segment names to numbers.
enum Names {
    /// Every name is a decimal number, none much larger than the number of
    /// segments: a flat table from name to segment, `u32::MAX` for none.
    Dense(Vec<u32>),
    /// Otherwise a hash table of segment numbers, keyed by the names in
    /// the file.
    Hashed(HashTable<u32>, DefaultHashBuilder),
}

/// What resolving a name needs: the bytes, segments and name table.
#[derive(Clone, Copy)]
struct Resolver<'x> {
    buf: &'x [u8],
    segments: &'x [SegmentRecord],
    names: &'x Names,
}

impl Resolver<'_> {
    fn id(&self, name: &[u8]) -> Option<SegmentId> {
        match self.names {
            Names::Dense(dense) => {
                let id = *dense.get(decimal(name)? as usize)?;
                (id != u32::MAX).then_some(SegmentId(id))
            }
            Names::Hashed(table, hasher) => table
                .find(hasher.hash_one(name), |&i| {
                    segment_name(self.buf, &self.segments[i as usize]) == name
                })
                .map(|&i| SegmentId(i)),
        }
    }

    fn link(&self, offset: u64) -> Result<Link> {
        let line = line_at(self.buf, offset as usize);
        let l = link_fields(line)?.expect("an L line");
        let id = |name: &[u8]| {
            self.id(name).ok_or_else(|| {
                Error::new(
                    ErrorKind::MissingSegment,
                    format!(
                        "a link to or from segment {}, which no S line defines",
                        show(name)
                    ),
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
}

/// What one thread finds in its part of the input.
struct Scan {
    segments: Vec<SegmentRecord>,
    /// The names as numbers, while every name is one.
    numbers: Option<Vec<u64>>,
    link_lines: Vec<u64>,
}

/// The S and L lines starting in `buf[start..end]`.
fn scan(buf: &[u8], start: usize, end: usize) -> Result<Scan> {
    let mut found = Scan {
        segments: Vec::new(),
        numbers: Some(Vec::new()),
        link_lines: Vec::new(),
    };
    for line in lines(&buf[start..end]) {
        let offset = start + line.offset;
        match line.bytes {
            [b'S', b'\t', ..] => {
                let at = |e: Error| e.at_line(line_number(buf, offset));
                let (name, seq) = segment_fields(line.bytes).map_err(at)?.expect("an S line");
                let too_long = || {
                    at(Error::new(
                        ErrorKind::TooLarge,
                        format!("segment {} is longer than 4 Gbp", show(name)),
                    ))
                };
                found.segments.push(SegmentRecord {
                    line: offset as u64,
                    name_len: u32::try_from(name.len()).map_err(|_| too_long())?,
                    seq_len: u32::try_from(seq.len()).map_err(|_| too_long())?,
                });
                if let Some(n) = &mut found.numbers {
                    match decimal(name) {
                        Some(v) => n.push(v),
                        None => found.numbers = None,
                    }
                }
            }
            [b'L', b'\t', ..] => found.link_lines.push(offset as u64),
            _ => {}
        }
    }
    Ok(found)
}

/// Split `buf` into up to `parts` pieces, each starting at a line.
fn line_chunks(buf: &[u8], parts: usize) -> Vec<(usize, usize)> {
    let mut starts = vec![0];
    for i in 1..parts.max(1) {
        let guess = buf.len() * i / parts;
        let start = match memchr::memchr(b'\n', &buf[guess..]) {
            Some(j) => guess + j + 1,
            None => buf.len(),
        };
        if start > *starts.last().unwrap() && start < buf.len() {
            starts.push(start);
        }
    }
    let ends = starts.iter().skip(1).copied().chain([buf.len()]);
    starts.iter().copied().zip(ends).collect()
}

/// Run `work` on each piece, on its own thread if there's more than one,
/// and return the results in order.
fn in_parallel<P: Sync, T: Send>(pieces: &[P], work: impl Fn(&P) -> T + Sync) -> Vec<T> {
    if pieces.len() <= 1 {
        return pieces.iter().map(&work).collect();
    }
    std::thread::scope(|s| {
        let handles: Vec<_> = pieces.iter().map(|p| s.spawn(|| work(p))).collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("an indexing thread panicked"))
            .collect()
    })
}

/// Threads to index `len` bytes with: one for anything under 64 MB, else
/// as many as are available, up to 8.
fn default_threads(len: usize) -> usize {
    if len < 64 << 20 {
        return 1;
    }
    std::thread::available_parallelism()
        .map_or(1, |n| n.get())
        .min(8)
}

/// The index of a GFA's segments and links. See the module documentation.
pub struct Gfa<'a> {
    input: Input<'a>,
    segments: Vec<SegmentRecord>,
    names: Names,
    links: Vec<Link>,
}

impl Gfa<'static> {
    /// Index a GFA file, memory-mapped (see [`Input::open`]).
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        Self::new(Input::open(path)?)
    }

    /// Read a GFA from `reader` into memory and index it.
    pub fn read(reader: impl Read) -> Result<Self> {
        Self::new(Input::read(reader)?)
    }

    /// Index a GFA held in `bytes`, keeping them.
    pub fn from_vec(bytes: Vec<u8>) -> Result<Self> {
        Self::new(Input::Owned(bytes))
    }
}

impl<'a> Gfa<'a> {
    /// Index a GFA held in `bytes`, borrowing them.
    pub fn from_bytes(bytes: &'a [u8]) -> Result<Self> {
        Self::new(Input::Borrowed(bytes))
    }

    /// Index `input`, on several threads if it is large (64 MB or more).
    pub fn new(input: Input<'a>) -> Result<Self> {
        let threads = default_threads(input.len());
        Self::with_threads(input, threads)
    }

    /// Index `input` on up to `threads` threads (1 for none). The index is
    /// the same however many are used.
    ///
    /// Segments are numbered in file order and links resolved once every
    /// segment is known, so S lines may come after the L lines that use
    /// them. Duplicate segment names, malformed S or L lines, and links to
    /// segments no S line defines are errors that give the line.
    pub fn with_threads(input: Input<'a>, threads: usize) -> Result<Self> {
        let buf: &[u8] = &input;
        let chunks = line_chunks(buf, threads);
        let mut segments = Vec::new();
        let mut numbers = Some(Vec::new());
        let mut link_lines = Vec::new();
        for found in in_parallel(&chunks, |&(start, end)| scan(buf, start, end)) {
            let found = found?;
            segments.extend(found.segments);
            numbers = match (numbers, found.numbers) {
                (Some(mut all), Some(more)) => {
                    all.extend(more);
                    Some(all)
                }
                _ => None,
            };
            link_lines.extend(found.link_lines);
        }
        if segments.len() >= REVERSE as usize {
            return Err(Error::new(
                ErrorKind::TooLarge,
                "More than 2^31 segments: too many for gfatk",
            ));
        }
        let names = name_index(buf, &segments, numbers, chunks.len())?;

        let resolver = Resolver {
            buf,
            segments: &segments,
            names: &names,
        };
        let per = link_lines.len().div_ceil(chunks.len().max(1)).max(1);
        let pieces: Vec<&[u64]> = link_lines.chunks(per).collect();
        let mut links = Vec::with_capacity(link_lines.len());
        for resolved in in_parallel(&pieces, |offsets| {
            offsets
                .iter()
                .map(|&o| {
                    resolver
                        .link(o)
                        .map_err(|e| e.at_line(line_number(buf, o as usize)))
                })
                .collect::<Result<Vec<Link>>>()
        }) {
            links.extend(resolved?);
        }
        drop(link_lines);
        Ok(Gfa {
            input,
            segments,
            names,
            links,
        })
    }

    fn resolver(&self) -> Resolver<'_> {
        Resolver {
            buf: &self.input,
            segments: &self.segments,
            names: &self.names,
        }
    }

    /// The bytes indexed.
    pub fn bytes(&self) -> &[u8] {
        &self.input
    }

    /// The number of segments (S lines).
    pub fn segment_count(&self) -> usize {
        self.segments.len()
    }

    /// Every segment's number, in file order.
    pub fn segment_ids(&self) -> impl ExactSizeIterator<Item = SegmentId> {
        (0..self.segments.len() as u32).map(SegmentId)
    }

    /// The segment numbered `id`.
    pub fn segment(&self, id: SegmentId) -> Segment<'_> {
        let buf: &[u8] = &self.input;
        let s = &self.segments[id.index()];
        let seq_start = s.line as usize + 2 + s.name_len as usize + 1;
        let seq_end = seq_start + s.seq_len as usize;
        Segment {
            id,
            name: segment_name(buf, s),
            sequence: &buf[seq_start..seq_end],
            rest: &buf[seq_end..],
        }
    }

    /// Every segment, in file order.
    pub fn segments(&self) -> impl ExactSizeIterator<Item = Segment<'_>> {
        self.segment_ids().map(|id| self.segment(id))
    }

    /// A segment's name.
    pub fn name(&self, id: SegmentId) -> &[u8] {
        segment_name(&self.input, &self.segments[id.index()])
    }

    /// A segment's sequence as written (possibly `*`).
    pub fn seq(&self, id: SegmentId) -> &[u8] {
        self.segment(id).sequence()
    }

    /// A segment's optional fields, tab-separated as written.
    pub fn segment_tags(&self, id: SegmentId) -> &[u8] {
        self.segment(id).tags_bytes()
    }

    /// A segment's length: its sequence's, or its `LN` tag's if the
    /// sequence is `*`.
    pub fn seq_len(&self, id: SegmentId) -> usize {
        self.segment(id).len()
    }

    /// The number of the segment called `name`.
    pub fn id(&self, name: &[u8]) -> Option<SegmentId> {
        self.resolver().id(name)
    }

    /// As [`Gfa::id`], with an error naming the segment if it's missing.
    pub fn id_or_err(&self, name: &[u8]) -> Result<SegmentId> {
        self.id(name).ok_or_else(|| Error::missing_segment(name))
    }

    /// The links (L lines), in file order.
    pub fn links(&self) -> &[Link] {
        &self.links
    }

    /// Look links up by their ends, or list a segment's links.
    pub fn link_lookup(&self) -> Result<LinkLookup<'_>> {
        LinkLookup::new(self.segments.len(), &self.links)
    }

    /// Each link's `ec`/`EC` coverage tag, in the order of [`Gfa::links`].
    pub fn link_coverages(&self) -> Result<Vec<Option<i64>>> {
        let mut coverages = Vec::with_capacity(self.links.len());
        for line in lines(self.bytes()) {
            if let Some(l) = link_fields(line.bytes).map_err(|e| e.at_line(line.number))? {
                coverages.push(link_coverage(l.tags).map_err(|e| e.at_line(line.number))?);
            }
        }
        Ok(coverages)
    }

    /// Each link's overlap CIGAR as written, in the order of [`Gfa::links`].
    pub fn link_cigars(&self) -> Result<Vec<&[u8]>> {
        let mut cigars = Vec::with_capacity(self.links.len());
        for line in lines(self.bytes()) {
            if let Some(l) = link_fields(line.bytes).map_err(|e| e.at_line(line.number))? {
                cigars.push(l.cigar);
            }
        }
        Ok(cigars)
    }

    /// A link's overlap in bases, or an error naming it if its CIGAR was
    /// more than a plain `<n>M` or `*`.
    pub fn overlap_of(&self, link: &Link) -> Result<usize> {
        link.overlap().ok_or_else(|| {
            Error::invalid(format!(
                "The link {}{} -> {}{} has an overlap CIGAR other than <n>M or *, which gfatk can't use",
                show(self.name(link.from())),
                link.from_orient(),
                show(self.name(link.to())),
                link.to_orient()
            ))
        })
    }

    /// The paths (P lines) and walks (W lines), in file order, read from
    /// the input as the iterator goes.
    pub fn paths(&self) -> Paths<'_> {
        Paths {
            gfa: self,
            lines: lines(self.bytes()),
        }
    }
}

fn name_index(
    buf: &[u8],
    segments: &[SegmentRecord],
    numbers: Option<Vec<u64>>,
    parts: usize,
) -> Result<Names> {
    let duplicate = |id: usize| {
        let s = &segments[id];
        Error::parse(
            line_number(buf, s.line as usize),
            format!("segment {} is defined twice", show(segment_name(buf, s))),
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
    // hash the names in parallel, where each is read in file order, then
    // insert them into a table sized for all of them (so it never grows)
    let hasher = DefaultHashBuilder::default();
    let per = segments.len().div_ceil(parts.max(1)).max(1);
    let pieces: Vec<&[SegmentRecord]> = segments.chunks(per).collect();
    let hashes: Vec<u64> = in_parallel(&pieces, |piece| {
        piece
            .iter()
            .map(|s| hasher.hash_one(segment_name(buf, s)))
            .collect::<Vec<u64>>()
    })
    .concat();
    let mut table = HashTable::with_capacity(segments.len());
    for (id, (s, &hash)) in segments.iter().zip(&hashes).enumerate() {
        let name = segment_name(buf, s);
        match table.entry(
            hash,
            |&i: &u32| segment_name(buf, &segments[i as usize]) == name,
            |&i: &u32| hashes[i as usize],
        ) {
            hashbrown::hash_table::Entry::Occupied(_) => return Err(duplicate(id)),
            hashbrown::hash_table::Entry::Vacant(slot) => {
                slot.insert(id as u32);
            }
        }
    }
    Ok(Names::Hashed(table, hasher))
}

/// A segment: its number, name, sequence and tags, read from the input.
#[derive(Clone, Copy, Debug)]
pub struct Segment<'g> {
    id: SegmentId,
    name: &'g [u8],
    sequence: &'g [u8],
    rest: &'g [u8],
}

impl<'g> Segment<'g> {
    /// Its number.
    pub fn id(&self) -> SegmentId {
        self.id
    }

    /// Its name.
    pub fn name(&self) -> &'g [u8] {
        self.name
    }

    /// Its sequence as written (possibly `*`).
    pub fn sequence(&self) -> &'g [u8] {
        self.sequence
    }

    /// Its optional fields, tab-separated as written.
    pub fn tags_bytes(&self) -> &'g [u8] {
        let line_end = memchr::memchr(b'\n', self.rest).unwrap_or(self.rest.len());
        let tail = &self.rest[..line_end];
        let tail = tail.strip_suffix(b"\r").unwrap_or(tail);
        tail.strip_prefix(b"\t").unwrap_or(&[])
    }

    /// Its optional fields.
    pub fn tags(&self) -> impl Iterator<Item = Tag<'g>> {
        tags(self.tags_bytes())
    }

    /// The first optional field called `name` (e.g. `*b"LN"`).
    pub fn tag(&self, name: [u8; 2]) -> Option<Tag<'g>> {
        self.tags().find(|t| t.name == name)
    }

    /// Its length: its sequence's, or its `LN` tag's if the sequence is `*`
    /// (0 without one).
    pub fn len(&self) -> usize {
        if self.sequence != b"*" {
            return self.sequence.len();
        }
        self.tags()
            .find(|t| &t.name == b"LN" && t.kind == b'i')
            .and_then(|t| t.as_i64().ok())
            .map_or(0, |n| n.max(0) as usize)
    }

    /// Whether its length is 0.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// A set of segments, as one flag per segment.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SegmentSet {
    mask: Vec<bool>,
    len: usize,
}

impl SegmentSet {
    /// No segments, of `n`.
    pub fn empty(n: usize) -> Self {
        SegmentSet {
            mask: vec![false; n],
            len: 0,
        }
    }

    /// All `n` segments.
    pub fn full(n: usize) -> Self {
        SegmentSet {
            mask: vec![true; n],
            len: n,
        }
    }

    pub(crate) fn from_mask(mask: Vec<bool>) -> Self {
        let len = mask.iter().filter(|&&m| m).count();
        SegmentSet { mask, len }
    }

    /// Whether `id` is in the set.
    pub fn contains(&self, id: SegmentId) -> bool {
        self.mask[id.index()]
    }

    /// Add `id`; whether it wasn't there already.
    pub fn insert(&mut self, id: SegmentId) -> bool {
        let added = !std::mem::replace(&mut self.mask[id.index()], true);
        self.len += usize::from(added);
        added
    }

    /// Remove `id`; whether it was there.
    pub fn remove(&mut self, id: SegmentId) -> bool {
        let removed = std::mem::replace(&mut self.mask[id.index()], false);
        self.len -= usize::from(removed);
        removed
    }

    /// The number of segments in the set.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether the set is empty.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The segments in the set, in order.
    pub fn iter(&self) -> impl Iterator<Item = SegmentId> + '_ {
        self.mask
            .iter()
            .enumerate()
            .filter(|(_, &m)| m)
            .map(|(i, _)| SegmentId(i as u32))
    }

    /// The segments not in the set.
    pub fn complement(&self) -> Self {
        SegmentSet {
            mask: self.mask.iter().map(|&m| !m).collect(),
            len: self.mask.len() - self.len,
        }
    }

    /// One flag per segment.
    pub fn as_mask(&self) -> &[bool] {
        &self.mask
    }
}

/// Links found by their ends, and each segment's links. A link also
/// stands for its reverse complement: `L a + b -` is b+ -> a- read on the
/// other strand. A link written out explicitly wins over one implied that
/// way; of links written more than once, the last wins, and of reverse
/// complements, the first (as gfatk has always resolved them).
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
        from: SegmentId,
        from_orient: Orientation,
        to: SegmentId,
        to_orient: Orientation,
    ) -> Option<&'g Link> {
        let written = Link::new(from, from_orient, to, to_orient, 0).key();
        let reverse = Link::new(to, to_orient.flip(), from, from_orient.flip(), 0).key();
        let (mut found, mut implied) = (None, None);
        for &j in self.incident.neighbours(from.raw()) {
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

    /// The links at either end of `id`, in file order (a link from a
    /// segment to itself is listed twice).
    pub fn links_of(&self, id: SegmentId) -> impl Iterator<Item = &'g Link> + '_ {
        self.incident
            .neighbours(id.raw())
            .iter()
            .map(|&j| &self.links[j as usize])
    }
}

/// A path (P line) or walk (W line).
#[derive(Clone, Copy, Debug)]
pub enum PathKind<'g> {
    /// `P <name> <steps> ...`
    Path {
        /// The path's name.
        name: &'g [u8],
    },
    /// `W <sample> <haplotype> <sequence> <start> <end> <walk> ...`
    Walk {
        /// The sample.
        sample: &'g [u8],
        /// The haplotype.
        haplotype: &'g [u8],
        /// The sequence (contig or chromosome) it walks.
        sequence: &'g [u8],
        /// Where on it the walk starts (or `*`).
        start: &'g [u8],
        /// Where it ends (or `*`).
        end: &'g [u8],
    },
}

/// A path or walk of a [`Gfa`]; see [`Gfa::paths`].
#[derive(Clone, Copy)]
pub struct PathLine<'g> {
    gfa: &'g Gfa<'g>,
    line: usize,
    kind: PathKind<'g>,
    steps: &'g [u8],
}

impl<'g> PathLine<'g> {
    /// Its line in the file, counting from 1.
    pub fn line(&self) -> usize {
        self.line
    }

    /// Whether it is a P line or a W line, and its fields.
    pub fn kind(&self) -> PathKind<'g> {
        self.kind
    }

    /// A name for it: a path's own, or `sample#haplotype#sequence:start-end`
    /// for a walk.
    pub fn name(&self) -> Cow<'g, str> {
        match self.kind {
            PathKind::Path { name } => show(name),
            PathKind::Walk {
                sample,
                haplotype,
                sequence,
                start,
                end,
            } => Cow::Owned(format!(
                "{}#{}#{}:{}-{}",
                show(sample),
                show(haplotype),
                show(sequence),
                show(start),
                show(end)
            )),
        }
    }

    /// Its steps: segments and the strands they are read on.
    pub fn steps(&self) -> impl Iterator<Item = Result<(SegmentId, Orientation)>> + 'g {
        let (gfa, line) = (self.gfa, self.line);
        let resolve = move |step: Result<(&[u8], Orientation)>| {
            step.and_then(|(name, o)| Ok((gfa.id_or_err(name)?, o)))
                .map_err(|e| e.at_line(line))
        };
        let (p, w) = match self.kind {
            PathKind::Path { .. } => (Some(path_steps(self.steps).map(resolve)), None),
            PathKind::Walk { .. } => (None, Some(walk_steps(self.steps).map(resolve))),
        };
        p.into_iter().flatten().chain(w.into_iter().flatten())
    }
}

/// The paths and walks of a [`Gfa`]; see [`Gfa::paths`].
pub struct Paths<'g> {
    gfa: &'g Gfa<'g>,
    lines: Lines<'g>,
}

impl<'g> Iterator for Paths<'g> {
    type Item = Result<PathLine<'g>>;

    fn next(&mut self) -> Option<Self::Item> {
        for line in self.lines.by_ref() {
            let missing = |what: &str| Error::parse(line.number, what.to_string());
            let found = match line.bytes {
                [b'P', b'\t', ..] => {
                    let mut f = fields(line.bytes).skip(1);
                    match (f.next(), f.next()) {
                        (Some(name), Some(steps)) => Ok((PathKind::Path { name }, steps)),
                        _ => Err(missing("a P line without its name or segment list")),
                    }
                }
                [b'W', b'\t', ..] => {
                    let f: Vec<&[u8]> = fields(line.bytes).skip(1).take(6).collect();
                    match f[..] {
                        [sample, haplotype, sequence, start, end, walk] => Ok((
                            PathKind::Walk {
                                sample,
                                haplotype,
                                sequence,
                                start,
                                end,
                            },
                            walk,
                        )),
                        _ => Err(missing("a W line without its walk (7th field)")),
                    }
                }
                _ => continue,
            };
            return Some(found.map(|(kind, steps)| PathLine {
                gfa: self.gfa,
                line: line.number,
                kind,
                steps,
            }));
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Orientation::{Backward as B, Forward as F};

    const GFA: &[u8] = b"H\tVN:Z:1.0\r\n\
S\ta\tACGT\tll:f:30.0\tLN:i:4\n\
L\ta\t+\tb\t-\t2M\tec:i:7\n\
S\tb\t*\tLN:i:9\n\
# a comment\n\
L\tb\t+\ta\t+\t*\n\
P\tp\ta+,b-\t*\n\
W\ts\t1\tchr\t0\t9\t>a<b";

    fn id(i: usize) -> SegmentId {
        SegmentId::new(i)
    }

    #[test]
    fn test_index_numbers_segments_in_file_order_and_resolves_links_either_side() {
        let gfa = Gfa::from_bytes(GFA).unwrap();
        assert_eq!(gfa.segment_count(), 2);
        assert_eq!(gfa.name(id(0)), b"a");
        assert_eq!(gfa.seq(id(0)), b"ACGT");
        assert_eq!(gfa.segment_tags(id(0)), b"ll:f:30.0\tLN:i:4");
        assert_eq!(gfa.seq_len(id(1)), 9);
        assert_eq!(gfa.segment_tags(id(1)), b"LN:i:9");
        assert_eq!(gfa.id(b"b"), Some(id(1)));
        assert_eq!(gfa.id(b"c"), None);
        let l = gfa.links();
        assert_eq!(l.len(), 2);
        assert_eq!((l[0].from(), l[0].from_orient()), (id(0), F));
        assert_eq!((l[0].to(), l[0].to_orient()), (id(1), B));
        assert_eq!(l[0].overlap(), Some(2));
        assert_eq!(l[1].overlap(), Some(0));
        let r = l[0].reversed();
        assert_eq!(
            (r.from(), r.from_orient(), r.to(), r.to_orient()),
            (id(1), F, id(0), B)
        );
        assert_eq!(gfa.link_coverages().unwrap(), vec![Some(7), None]);
        assert_eq!(gfa.link_cigars().unwrap(), vec![&b"2M"[..], b"*"]);
        let names: Vec<_> = gfa.segments().map(|s| (s.name(), s.len())).collect();
        assert_eq!(names, vec![(&b"a"[..], 4), (&b"b"[..], 9)]);
    }

    #[test]
    fn test_paths_and_walks() {
        let gfa = Gfa::from_bytes(GFA).unwrap();
        let paths: Vec<_> = gfa.paths().map(Result::unwrap).collect();
        assert_eq!(paths.len(), 2);
        assert_eq!((paths[0].name(), paths[0].line()), ("p".into(), 7));
        assert_eq!(paths[1].name(), "s#1#chr:0-9");
        for p in &paths {
            let steps: Vec<_> = p.steps().map(Result::unwrap).collect();
            assert_eq!(steps, vec![(id(0), F), (id(1), B)]);
        }
        let bad = Gfa::from_bytes(b"S\ta\tA\nP\tp\ta+,z+\t*\n").unwrap();
        let e = bad
            .paths()
            .next()
            .unwrap()
            .unwrap()
            .steps()
            .nth(1)
            .unwrap()
            .unwrap_err();
        assert_eq!((e.kind(), e.line()), (ErrorKind::MissingSegment, Some(2)));
    }

    #[test]
    fn test_index_rejects_duplicates_and_undefined_segments_giving_the_line() {
        let e = Gfa::from_bytes(b"S\ta\tA\nS\ta\tC\n").err().unwrap();
        assert_eq!((e.kind(), e.line()), (ErrorKind::Parse, Some(2)));
        let e = Gfa::from_bytes(b"S\ta\tA\nH\nL\ta\t+\tz\t+\t0M\n")
            .err()
            .unwrap();
        assert_eq!((e.kind(), e.line()), (ErrorKind::MissingSegment, Some(3)));
        let e = Gfa::from_bytes(b"S\ta\tA\nL\ta\t+\ta\tx\t0M\n")
            .err()
            .unwrap();
        assert_eq!((e.kind(), e.line()), (ErrorKind::Parse, Some(2)));
        assert_eq!(e.to_string(), "Line 2: orientation x is not + or -");
    }

    #[test]
    fn test_names_numeric_or_not_and_links_before_segments() {
        // numbers: a flat table; 2 and 03 aren't segments
        let gfa = Gfa::from_bytes(b"L\t1\t+\t3\t-\t*\nS\t3\tA\nS\t1\tC\n").unwrap();
        assert!(matches!(gfa.names, Names::Dense(_)));
        assert_eq!((gfa.id(b"3"), gfa.id(b"1")), (Some(id(0)), Some(id(1))));
        assert_eq!(
            (gfa.id(b"2"), gfa.id(b"03"), gfa.id(b"x")),
            (None, None, None)
        );
        assert_eq!((gfa.links()[0].from(), gfa.links()[0].to()), (id(1), id(0)));
        // a leading zero makes a name, not a number: 7 and 07 differ
        let gfa = Gfa::from_bytes(b"S\t7\tA\nS\t07\tC\n").unwrap();
        assert!(matches!(gfa.names, Names::Hashed(..)));
        assert_eq!((gfa.id(b"7"), gfa.id(b"07")), (Some(id(0)), Some(id(1))));
        // numbers too sparse for a flat table
        let gfa = Gfa::from_bytes(b"S\t1\tA\nS\t99999999999\tC\n").unwrap();
        assert!(matches!(gfa.names, Names::Hashed(..)));
        assert_eq!(gfa.id(b"99999999999"), Some(id(1)));
    }

    #[test]
    fn test_threads_give_the_same_index() {
        // segments named both ways, links before and after, odd line ends
        let mut text = String::new();
        for i in 0..2000 {
            text += &format!("S\t{i}\t{}\r\n", "ACGT".repeat(i % 7 + 1));
            if i > 0 {
                text += &format!("L\t{}\t+\t{i}\t-\t{}M\n", i - 1, i % 3);
            }
        }
        text += "L\t1999\t+\t0\t+\t0M";
        let one = Gfa::with_threads(Input::Borrowed(text.as_bytes()), 1).unwrap();
        for threads in [2, 3, 8, 64] {
            let many = Gfa::with_threads(Input::Borrowed(text.as_bytes()), threads).unwrap();
            assert_eq!(many.links(), one.links());
            assert!(one
                .segment_ids()
                .all(|s| many.name(s) == one.name(s) && many.seq(s) == one.seq(s)));
        }
        let named = text
            .replace("S\t", "S\ts")
            .replace("L\t", "L\ts")
            .replace("\t+\t", "\t+\ts")
            .replace("\t-\t", "\t-\ts");
        let one = Gfa::with_threads(Input::Borrowed(named.as_bytes()), 1).unwrap();
        let many = Gfa::with_threads(Input::Borrowed(named.as_bytes()), 5).unwrap();
        assert!(matches!(many.names, Names::Hashed(..)));
        assert_eq!(many.links(), one.links());
        // an error on a line in a later piece gives that line
        let broken = format!("{text}\nS\t5\tA\n");
        let e = Gfa::with_threads(Input::Borrowed(broken.as_bytes()), 4)
            .err()
            .unwrap();
        assert_eq!(e.line(), Some(4001));
    }

    #[test]
    fn test_link_lookup_finds_reverse_complements() {
        let gfa = Gfa::from_bytes(GFA).unwrap();
        let lookup = gfa.link_lookup().unwrap();
        // as written: a+ -> b-
        assert!(lookup.get(id(0), F, id(1), B).is_some());
        // read on the other strand: b+ -> a-
        assert_eq!(lookup.get(id(1), F, id(0), B).unwrap().overlap(), Some(2));
        assert!(lookup.get(id(0), F, id(1), F).is_none());
        assert_eq!(lookup.links_of(id(1)).count(), 2);
    }

    #[test]
    fn test_link_lookup_prefers_written_links_then_the_last_of_them() {
        // a+ -> b+ written twice (overlaps 1, then 2), and implied twice by
        // b- -> a- (overlaps 3, then 4)
        let gfa = Gfa::from_bytes(
            b"S\ta\tAAAA\nS\tb\tCCCC\nL\tb\t-\ta\t-\t3M\nL\ta\t+\tb\t+\t1M\nL\tb\t-\ta\t-\t4M\nL\ta\t+\tb\t+\t2M\n",
        )
        .unwrap();
        let lookup = gfa.link_lookup().unwrap();
        assert_eq!(lookup.get(id(0), F, id(1), F).unwrap().overlap(), Some(2));
        assert_eq!(lookup.get(id(1), B, id(0), B).unwrap().overlap(), Some(4));
        // only implied: the first
        let gfa =
            Gfa::from_bytes(b"S\ta\tAAAA\nS\tb\tCCCC\nL\tb\t-\ta\t-\t3M\nL\tb\t-\ta\t-\t4M\n")
                .unwrap();
        let lookup = gfa.link_lookup().unwrap();
        assert_eq!(lookup.get(id(0), F, id(1), F).unwrap().overlap(), Some(3));
    }

    #[test]
    fn test_segment_sets() {
        let mut s = SegmentSet::empty(4);
        assert!(s.insert(id(2)) && !s.insert(id(2)));
        s.insert(id(0));
        assert_eq!(
            (s.len(), s.iter().collect::<Vec<_>>()),
            (2, vec![id(0), id(2)])
        );
        assert_eq!(
            s.complement().iter().collect::<Vec<_>>(),
            vec![id(1), id(3)]
        );
        assert!(s.remove(id(0)) && !s.contains(id(0)));
        assert_eq!(s.len(), 1);
    }
}
