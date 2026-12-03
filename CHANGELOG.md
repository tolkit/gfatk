# Changelog

All notable changes to gfatk are listed here, newest first. Versions follow
[semantic versioning](https://semver.org/); release binaries are on the
[GitHub releases page](https://github.com/tolkit/gfatk/releases).

## [0.9.0] (Euclinia) - 2026-12-03

gfatk is now a library as well as a command line tool. The command line
is unchanged: on the 67 graphs of the 0.8.0 comparison, every command
writes the same output, and `resolve` is byte for byte the same on the 54
organelle graphs. Library users should expect everything to have changed.

### Added

- `Gfa` owns or borrows its bytes: `Gfa::open` (memory-mapped),
  `Gfa::read`, `Gfa::from_vec`, `Gfa::from_bytes`. Segments are numbered
  by `SegmentId`. `segments()` and `segment(id)` give each segment's name,
  sequence, length and tags; `links()` the links; `paths()` the P and W
  lines, with their steps; `link_lookup()` finds links by their ends or
  lists a segment's links.
- The graph algorithms take a `&Gfa`: `graph::Components`,
  `graph::on_or_after_cycle`, `graph::two_core`, `graph::neighbourhood`.
  Sets of segments are `SegmentSet`s.
- Each command is a function that returns data or writes to any
  `io::Write`: `stats::Stats` (with `OrganelleBounds` for the organelle
  extractors), `linear::linearise`, `extract::extract`, `trim::trim`,
  `path::write_path` and `write_all_paths`, `rename::write_renamed`,
  `overlap::write_overlaps`, `dot::write_dot`, `fasta::write_fasta`, and
  `resolve::resolve` with `resolve::Options`. Nothing in the library
  prints, except `resolve`, which reports its progress on stderr.
- Errors are `gfatk::Error`s, with a kind and the GFA line they concern.
- Features: `cli` (the binary, with clap) and `resolve` (with the good_lp
  solver), both on by default. Without them the library depends only on
  `hashbrown`, `memchr` and `memmap2`. The minimum Rust is 1.88.

### Changed

- GFAs of 64 MB or more are indexed on several threads (as many as are
  available, up to 8; `Gfa::with_threads` chooses), with the same result.
  On the 10-million-segment synthetic pangenome graph, indexing takes 1.2 s
  on 8 threads against 4 s on one; with names that aren't numbers, 3.7 s
  against 10 s.
- `overlap` no longer writes a line per link to stderr.
- The API documentation is on docs.rs. The copy in `docs/` (from 0.2.3,
  served as tolkit.github.io/gfatk) is gone.

## [0.8.0] - 2026-12-03

### Changed

- Every command reads its GFA through a new index (`gfa::Gfa`) instead of
  the `gfa` crate. The file is memory-mapped (STDIN is read into memory)
  and indexed in place: 16 bytes per segment, 12 per link and about 5 per
  name in a hash table. Names, sequences and tags are read from the input
  when a command needs them, never copied. The `gfa`, `petgraph`, `bstr`,
  `itertools`, `byteorder` and `atty` dependencies are gone (`atty` has
  an unsoundness advisory, RUSTSEC-2021-0145, and the `gfa` crate brought
  in the deprecated `memmap` and the `lexical-core` that caused a
  future-incompatibility warning). The library's `GFAtk`, `GFAdigraph`,
  `GFAungraph` and `GFAGraphLookups` types are replaced by `gfa::Gfa`
  and the functions in `gfa::graph` and `gfa::write`.
- The commands other than `resolve` and `linear` run in time linear in
  the size of the graph, so they work on pangenome graphs. Several were
  quadratic or worse: `stats`, `extract-mito`, `extract-chloro`, `extract`
  and `trim` built each subgraph by checking every segment and link
  against a list of names; `dot`, `overlap` and `linear` found each
  segment by scanning every line of the file; `linear -e` copied the whole
  GFA once per subgraph; `trim` re-examined every segment once per round
  of trimming; `path --all` rebuilt its table of links once per path; and
  `overlap` held every overlap's sequence before writing any. On a
  synthetic pangenome graph of 90,000 segments, on one core, `stats` took
  114 s and takes 0.3 s, `trim` 117 s and 0.05 s, and `overlap` 651 s and
  0.09 s. On one of 10 million segments (1.4 GB, 13.3 million links, ten
  paths of 6.7 million steps), every command takes under 20 s (`stats`
  8 s, `path --all` 13 s), with an index of about 0.5 GB beside the
  mapped file. Indexing is fastest when segment names are numbers, as in
  vg, odgi, PGGB and minigraph-cactus graphs.
- `extract`, `trim`, `extract-mito` and `extract-chloro` write the
  input's own lines, unchanged and in file order (with `\n` line endings,
  whatever the input used). They re-serialised the
  GFA, which rewrote tags (`ll:f:30.0` became `ll:f:30`) and dropped
  C lines, and the `gfa` crate dropped W lines (GFA 1.1 walks) on reading.
  Paths (P) and walks (W) are kept only if all their segments are in the
  subgraph; a path was kept if any of its segments was, leaving references
  to segments that aren't there. How many were left out goes to stderr.
  Comments are dropped.
- `rename` rewrites only the segment names, on S, L, C, P and W lines,
  and keeps the file's order. It numbers segments from 0, as it always
  has (the documentation said 1).
- `path --all` also writes the sequence of each W line, headed
  `sample#haplotype#sequence:start-end`.
- A link's `ec`/`EC` tag is found wherever it is among its tags, not only
  first (so one that isn't an integer is an error for `linear` and `dot`
  wherever it is); an overlap CIGAR of `*` counts as no overlap, where
  `stats`, `path`, `linear` and `overlap` failed on it.
- A segment whose sequence is `*` is as long as its `LN` tag says (0
  without one) in `stats`, `dot` and the `extract-mito`/`extract-chloro`
  size bounds; it counted as 1 base.
- When `linear`'s best walk is a single segment, its header names it
  (`path=a+`); it was left empty.
- `stats` lists each subgraph's segments in file order, and `trim` its
  removed segments; both were in an arbitrary order.
- `linear` without `-e`, on a graph of several subgraphs, says what it
  does: the best path over the whole graph, with every other segment
  written on its own (it said only the first subgraph was linearised).
- `resolve` reads its GFA through the same index; its output is unchanged
  (byte for byte on the 54 graphs of the 0.7.0 comparison).
- Release binaries are built with cargo-dist, each on a runner of its own
  operating system. The macOS build had failed since 0.6.3: the
  cross-compiler only targets macOS 10.10 and Rust now needs 10.12. There is
  now an Apple Silicon (aarch64) macOS binary as well as the Intel one.
- Release archives are named without the version
  (`gfatk-<target>.tar.xz`, or `.zip` for Windows) and unpack into a folder
  of that name, so `releases/latest/download/` links always fetch the newest.
  The Linux binary is still a static musl build. A release now starts when
  its tag is pushed; cargo-dist creates the GitHub release itself.

### Fixed

- `stats` calls a subgraph circular when a closed walk runs through it,
  reading each link on a consistent strand (`L a + b -` joins a+ to b-,
  and b+ to a-). It followed links only as written, a -> b, which misses
  the circles in graphs that write each link once: on the 54 oatk
  organelle graphs it called 57 of 59 subgraphs not circular, tangled
  ones with no dead ends among them. `linear -e` headers use the same test;
  since 0.6.3 they called every subgraph with a link circular.
- `stats` overflowed (as `i32`) printing the sequence length less
  overlaps for more than 2.1 Gbp; `overlap` panicked on an overlap longer
  than its second segment; `path` and `linear` panicked on one longer than
  the segment it trims.
- Duplicate segment names, and links to segments no S line defines, are
  errors that give the line number.
- Writing to a closed pipe (`gfatk fasta big.gfa | head`) exits quietly
  instead of panicking.
- Error messages for a missing input name the right subcommand (several
  pointed at `gfatk extract -h` or `gfatk path -h`).

## [0.7.0] - 2026-11-27

### Changed

- `gfatk resolve` may walk a junction more than once. The solver chose each
  transition between two segments at most once, so a repeat spanning several
  segments could be walked only once, however many copies its depth showed,
  and everything a circuit could reach only by walking it again was left
  out. A transition may now be walked as many times as the smaller budget of
  its two segments allows. On fern mitochondrial graphs, this was most of
  what resolve left out.
- `gfatk resolve` keeps as much of the sequence read depth shows as it can,
  without overstating it, rather than including as many segments as it can.
  Each segment counted once whatever its length or depth, so the solver
  would give up a long segment to keep two short ones, or a single-copy
  segment to keep one at a few percent of the baseline depth. A segment's
  weight is now its length (times 20 for a gene-bearing segment, as before).
  A segment at or above the single-copy baseline depth earns its weight when
  included. One below it, at copy ratio r, earns r of its weight but
  overstates its depth by 1 - r, so it nets 2r - 1: sequence at 5% of the
  baseline (typically from the other organelle, nuclear copies or an
  assembly error) is walked only where that connects more sequence than it
  overstates, and sequence at half the baseline breaks even. Segments left
  out are still written as unplaced records.
- `gfatk resolve` forces its single circuit through the circuit, found
  without that constraint, that scores best in those terms. It used to take
  the one with the most segment visits, which can be one walking a few short
  repeats many times rather than the one holding the genome.
- Read support now only decides between solutions to within 10 bp of
  sequence. If the solver fails on a graph with it, resolve solves again
  without it and says so.
- Together, on 54 plant organelle graphs (31 fern and lycophyte
  mitochondria), against 0.6.3:
  - 43 graphs now place at least 70% (mitochondria) or 90% (plastids) of
    their graph sequence in the circuit, up from 25.
  - The median share placed rises from 0.70 to 0.84.
  - How far each segment's walks are from its copy ratio, weighted by
    length, falls from a median of 0.43 to 0.24 of the depth-implied genome
    size.
  - Sequence placed at under 0.2x the baseline depth falls from 188 to 40
    kb. Because of that, Geranium phaeum's plastid now places 88% of its
    graph rather than 95%: it no longer walks 46 kb of such sequence.
  - All 54 resolve to a single circuit, output is identical between runs,
    and the 54 together take 686 s rather than 1201 s.
  - 94 of 810 repeat runs, in 32 graphs, are flagged as not crossed by
    reads.

### Added

- `gfatk resolve` flags repeat runs whose arrangement the reads don't show. A
  repeat run is a stretch of consecutive repeat segments (budget above 1)
  between two single-copy segments. Which flank each copy joins is shown by
  reads that cross the whole run, flank to flank; where fewer than 5 do, the
  circuit's arrangement there is one the graph allows, not one the reads
  show. Each circuit's header now carries `repeat_runs=`,
  `unspanned_repeat_runs=` and `unspanned_at=` (1-based path positions of the
  repeat segments of each such run, or `none`), before `path=`. stderr lists
  each such run with its segments, length, flanks and spanning reads.

### Fixed

- When the single-circuit solve fails, the warning now gives the solver's own
  error instead of blaming the time limit.

## [0.6.3] - 2026-11-19

### Fixed

- `gfatk resolve` wrote each circuit as its segments joined end to end, so
  the bases two linked segments share (the link's overlap, `41M` say) came
  out twice at every junction. Each segment after the first is now written
  without its overlap with the one before, as `gfatk path` and `gfatk linear`
  already do, and the closing overlap, from the last segment back to the
  first, is trimmed off the start of the first segment. That is where oatk
  puts the origin of a circular contig, so a `path=` gives the same
  coordinates in either tool's output. `bp=` in the header and the length on
  stderr are those of the trimmed sequence. The path chosen is unchanged.
- The main-path sequence a bubble arm is compared with is trimmed the same
  way.
- `gfatk resolve` gave a different answer each time it was run on the same
  input: the order of candidate edges, of the solver's variables and of the
  walk through the chosen edges all followed hash-map order. Everything is
  now in sorted order, and each circuit is written in one fixed form (of all
  its rotations on either strand, the one that sorts first, so it starts at
  its first segment by name). The same GFA and GAF always give the same
  FASTA, byte for byte.
- Where a circuit passes through a segment more than once, which way it
  leaves after each entry was arbitrary. It is now chosen by the reads: at
  each state, entries and exits are paired to maximise the support of the
  `(previous, segment, next)` triples walked, and closed walks sharing a
  state are joined where that costs the least support.
- A circuit of a single segment (a circular unitig linked to itself) was
  dropped, and the segment written as `unresolved_segment` with its overlap
  untrimmed. It is now a circuit like any other.
- The single-circuit constraint was rooted at the best-connected state of
  the whole graph, which forced that state into the circuit whether or not
  the best circuit passes through it, and could cost segments (or leave no
  solution, and several circuits). The root is now the best-connected state
  of the largest circuit found without the constraint; if that is already a
  single circuit, the constrained solve is skipped.

- `gfatk linear`, `gfatk path`, `gfatk trim` and `gfatk extract` only
  followed a link in the direction it is written: `L a + b +` let a walk go
  from `a+` to `b+` but not from `b-` to `a-`, which is the same junction on
  the other strand. On a graph that writes each link once (oatk's, for one)
  `linear` therefore stopped wherever the next link was written the other
  way round, `path` refused such a step (including any `path=` that
  `resolve` or oatk reports), `trim` counted only the segments a segment
  links *to* as its neighbours, and `extract` only searched outwards along
  links as written. All four now treat a link as usable from either strand.
  On 300 oatk graphs, the longest `linear` walk gets longer in 157 and
  shorter in 1.
- `gfatk resolve` counted the reads supporting a junction separately for
  each strand, and needed 5 on one of them; reads from both strands are now
  pooled before the threshold, and both traversals of a junction carry the
  same support.
- `gfatk resolve` could report a segment as a bubble arm from an entry onto
  one of its strands and an exit from the other, which is not a walk
  through it. Entry and exit must now be on the same strand; such segments
  are reported as unresolved. The arm is written, and compared with the
  main path, on the strand it is walked on (before, always forward, so the
  identity reported for a reverse-strand arm was meaningless), and its
  header gains `:strand=+` or `:strand=-` after `support_reads`.

- `gfatk resolve` measured read depth, and from it each segment's copy
  number, wrongly in three ways, now fixed together. Segments were placed
  along a read's path end to end, though GAF path coordinates count the
  bases two linked segments share once, so bases were credited to the
  wrong segment. Reads lying within a single segment were ignored, which
  left long segments (few junction-crossing reads for their length) at
  0.4x the depth of the rest. And single-copy depth was the median over
  segments, which the many short ones set; it is now the median weighted
  by segment length. Only reads aligned over at least 90% of their length
  count for depth (`--min-read-aligned`): on mitochondrial graphs two
  recruited reads in three are only partly organellar, and counting their
  aligned pieces puts depth out again. Against the graphs' k-mer coverage
  on 54 oatk graphs, the copy number agrees for 90% of segments (77%
  before), and a single-copy segment is called two-copy in 3% of cases
  (17% before), a two-copy one single-copy in 8% (16%).

### Added

- `gfatk resolve --min-read-aligned` (default 0.90; 0 counts every
  alignment), and a line on stderr saying how many reads count for depth.
- `gfatk resolve` reports on stderr each junction of a circuit where the two
  segments differ within their link's overlap (an overlap of `41M` is 41
  aligned bases, not necessarily 41 identical ones). The earlier segment's
  bases are the ones written.
- `gfatk resolve` says so on stderr when the solver stopped at `--time-limit`
  without proving its answer the best one. Before, such an answer was used
  without comment.

### Changed

- `gfatk resolve` now needs every link's overlap to be `<integer>M` or `*`
  (read as no overlap), and stops with an error naming the link otherwise.
- Tests: `linear`, `trim` and `stats` on a GFA without edge coverage are
  expected to succeed, as they have since edge coverage became optional.

## [0.6.2] - 2026-10-15

### Fixed

- `gfatk resolve` no longer produces circuits containing transitions that no
  GFA link allows. When registering the reverse-strand reading of a read
  triple `a seg b`, the orientation of `a` was not flipped, so every valid
  triple also produced an impossible tier-0 edge (a real `<u14<u72` read
  yielded `u72+ -> u14-`). On vpJunScop1 (*Juniperus scopulorum*) this put 31
  impossible transitions into a 130-step circuit; with the fix there are none,
  and the dead-end segments involved (u14, u72, u96) are reported as unplaced
  instead of being bridged by an invented junction.
- The bare-topology evidence tier now registers both traversals of each GFA
  link (as written and its reverse complement), not only the literal one.

### Added

- Read-derived transitions (tiers 0 and 1) are checked against the GFA's
  links before they reach the solver. Any that are not allowed are discarded,
  and their number is reported on stderr, as a guard against a GAF aligned to
  a different graph.

## [0.6.1] - 2026-09-24

### Changed

- Each resolved circuit's FASTA header now includes its segment path
  (`path=u13-,u6-,...`), matching oatk's convention.

## [0.6.0] - 2026-09-23

### Added

- `gfatk resolve --bed` reads oatk-style gene annotation directly, with no
  GFF conversion step. Every BED row counts as a gene call, whatever its
  score.
- Segments with no evidence connecting them to any resolved circuit are
  written to the FASTA as `unresolved_segment` records instead of only being
  counted.

## [0.5.3] - 2026-09-21

### Changed

- CITATION.cff lists a single author; the README uses a DOI-based Zenodo
  badge.

## [0.5.2] - 2026-09-21

### Fixed

- Corrected the DOI and affiliations in CITATION.cff and pointed the README
  install URLs at the current release.

## [0.5.1] - 2026-09-21

### Added

- CITATION.cff with a Zenodo DOI, and a DOI badge in the README.

## [0.5.0] - 2026-09-18

### Added

- `gfatk resolve` compares each bubble arm with the sequence the main circuit
  uses between the same attachment points and reports the edit distance and
  percent identity on stderr and in the FASTA header. The search covers the
  whole circuit, and comparisons against a detour more than 5× the arm's size
  are reported as not meaningful rather than diffed.

## [0.4.0] - 2026-09-17

### Fixed

- `gfatk resolve`'s single-circuit constraint now tracks flow per
  (segment, orientation) state, not per segment. Previously a repeat segment
  used in both orientations could make two disconnected loops look connected.

### Added

- Evidence-based circuit splicing: leftover circuits are grafted into the
  main one where real read evidence supports a join, and stderr explains why
  any that cannot be joined were left apart.
- `--time-limit` for the solver (previously fixed at 45 s).
- `--no-bubble-fasta` to keep bubble-arm sequences out of the FASTA output
  (they are still reported on stderr).

### Changed

- GFA node/segment lookups are backed by hash maps, so loading very large
  graphs no longer takes hours (#16).

## [0.3.0] - 2026-09-16

### Added

- `gfatk resolve`: resolves a repeat-rich assembly graph into a circular
  genome from HiFi read paths (GAF), with copy number taken from read depth
  and edge selection posed as an integer program.

### Fixed

- `gfatk linear` no longer overflows the stack on complex, repeat-rich
  graphs: exhaustive path enumeration was replaced with a coverage-budgeted
  greedy walk, and the `--node-threshold` default was raised.
- Release CI builds again (current Rust toolchain, macOS deployment target).

## Earlier releases

Versions 0.1.x–0.2.x (2022–2025) predate this changelog; see the git history.

[0.9.0]: https://github.com/tolkit/gfatk/compare/0.8.0...0.9.0
[0.8.0]: https://github.com/tolkit/gfatk/compare/0.7.0...0.8.0
[0.7.0]: https://github.com/tolkit/gfatk/compare/0.6.3...0.7.0
[0.6.3]: https://github.com/tolkit/gfatk/compare/0.6.2...0.6.3
[0.6.2]: https://github.com/tolkit/gfatk/compare/0.6.1...0.6.2
[0.6.1]: https://github.com/tolkit/gfatk/compare/0.6.0...0.6.1
[0.6.0]: https://github.com/tolkit/gfatk/compare/0.5.3...0.6.0
[0.5.3]: https://github.com/tolkit/gfatk/compare/0.5.2...0.5.3
[0.5.2]: https://github.com/tolkit/gfatk/compare/0.5.1...0.5.2
[0.5.1]: https://github.com/tolkit/gfatk/compare/0.5.0...0.5.1
[0.5.0]: https://github.com/tolkit/gfatk/compare/0.4.0...0.5.0
[0.4.0]: https://github.com/tolkit/gfatk/compare/0.3.0...0.4.0
[0.3.0]: https://github.com/tolkit/gfatk/compare/0.2.16...0.3.0
