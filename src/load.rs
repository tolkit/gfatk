//! Getting a GFA's bytes into memory: a file is memory-mapped, so the
//! operating system pages it in as it is read and nothing is copied, and
//! STDIN is read into a buffer. Every subcommand then indexes those bytes
//! with [`crate::gfa::Gfa`] rather than parsing them into owned records.

use anyhow::{bail, Context, Result};
use memmap2::{Mmap, MmapOptions};
use std::fs::File;
use std::io::{IsTerminal, Read};
use std::ops::Deref;
use std::path::{Path, PathBuf};

/// The bytes of an input GFA.
pub enum Input {
    /// A file, mapped read-only into memory.
    Mapped(Mmap),
    /// Bytes read from STDIN or a named pipe (or an empty file, which
    /// can't be mapped).
    Owned(Vec<u8>),
}

impl Deref for Input {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        match self {
            Input::Mapped(map) => map,
            Input::Owned(bytes) => bytes,
        }
    }
}

/// Map a file into memory (or read it, if it is a pipe).
pub fn map_file(path: &Path) -> Result<Input> {
    let file = File::open(path).with_context(|| format!("Could not open {}", path.display()))?;
    let metadata = file
        .metadata()
        .with_context(|| format!("Could not read the size of {}", path.display()))?;
    if !metadata.is_file() {
        // a named pipe or other stream: it reports no size, and can't be mapped
        let mut bytes = Vec::new();
        let mut file = file;
        file.read_to_end(&mut bytes)
            .with_context(|| format!("Could not read {}", path.display()))?;
        return Ok(Input::Owned(bytes));
    }
    let len = metadata.len();
    if len == 0 {
        return Ok(Input::Owned(Vec::new()));
    }
    // Read the whole file in as it is mapped (one sequential read, rather
    // than a page fault per page as it is first touched: faster, and much
    // faster from Lustre) - unless it is large next to the memory free,
    // when the start would be evicted again before the end was read.
    let mut options = MmapOptions::new();
    if available_memory().is_some_and(|free| len < free / 2) {
        options.populate();
    }
    // SAFETY: the map is only read. As for any memory-mapped reader, what
    // it holds is undefined if another process truncates or rewrites the
    // file while gfatk is running.
    let map = unsafe { options.map(&file) }
        .with_context(|| format!("Could not memory-map {}", path.display()))?;
    Ok(Input::Mapped(map))
}

/// The memory available for new allocations and page cache, in bytes
/// (`MemAvailable` in /proc/meminfo; `None` where that doesn't exist).
fn available_memory() -> Option<u64> {
    let meminfo = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = meminfo.lines().find(|l| l.starts_with("MemAvailable:"))?;
    let kb: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024)
}

/// Read everything piped to STDIN.
pub fn read_stdin() -> Result<Input> {
    let mut bytes = Vec::new();
    std::io::stdin()
        .lock()
        .read_to_end(&mut bytes)
        .context("Could not read the GFA from STDIN")?;
    Ok(Input::Owned(bytes))
}

/// The GFA a subcommand works on: the file given, which must end in
/// `.gfa`, or else whatever is piped to STDIN.
pub fn gfa_input(file: Option<&PathBuf>, subcommand: &str) -> Result<Input> {
    match file {
        Some(f) => match f.extension() {
            Some(e) if e == "gfa" => map_file(f),
            Some(_) => bail!("Input is not a GFA."),
            None => bail!("Could not read file."),
        },
        None => stdin_input(subcommand),
    }
}

/// Whatever is piped to STDIN, or an error pointing at the help if nothing is.
pub fn stdin_input(subcommand: &str) -> Result<Input> {
    if std::io::stdin().is_terminal() {
        bail!("No input from STDIN. Run `gfatk {subcommand} -h` for help.");
    }
    read_stdin()
}
