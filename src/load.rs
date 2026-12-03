//! Getting a GFA's bytes into memory: a file is memory-mapped, so the
//! operating system pages it in as it is read and nothing is copied;
//! a stream is read into a buffer; bytes the caller already holds are
//! borrowed. [`crate::Gfa`] indexes them in place.

use crate::error::{Error, Result};
use memmap2::{Mmap, MmapOptions};
use std::fs::File;
use std::io::Read;
use std::ops::Deref;
use std::path::Path;

/// The bytes of a GFA.
pub enum Input<'a> {
    /// A file, mapped read-only into memory.
    Mapped(Mmap),
    /// Bytes read from a stream (or an empty file, which can't be mapped).
    Owned(Vec<u8>),
    /// Bytes the caller holds.
    Borrowed(&'a [u8]),
}

impl Deref for Input<'_> {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        match self {
            Input::Mapped(map) => map,
            Input::Owned(bytes) => bytes,
            Input::Borrowed(bytes) => bytes,
        }
    }
}

impl From<Vec<u8>> for Input<'static> {
    fn from(bytes: Vec<u8>) -> Self {
        Input::Owned(bytes)
    }
}

impl<'a> From<&'a [u8]> for Input<'a> {
    fn from(bytes: &'a [u8]) -> Self {
        Input::Borrowed(bytes)
    }
}

impl Input<'static> {
    /// Map a file into memory, or read it if it is a pipe or other stream.
    ///
    /// The whole file is read in as it is mapped (one sequential read,
    /// rather than a page fault per page as it is first touched: faster,
    /// and much faster from network filesystems such as Lustre), unless it
    /// is large next to the memory free, when the start would be evicted
    /// again before the end was read.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let describe = |what: &str| format!("Could not {what} {}", path.display());
        let mut file = File::open(path).map_err(|e| Error::io(e, describe("open")))?;
        let metadata = file
            .metadata()
            .map_err(|e| Error::io(e, describe("read the size of")))?;
        if !metadata.is_file() {
            // a named pipe or other stream: it reports no size, and can't be mapped
            let mut bytes = Vec::new();
            file.read_to_end(&mut bytes)
                .map_err(|e| Error::io(e, describe("read")))?;
            return Ok(Input::Owned(bytes));
        }
        let len = metadata.len();
        if len == 0 {
            return Ok(Input::Owned(Vec::new()));
        }
        let mut options = MmapOptions::new();
        if available_memory().is_some_and(|free| len < free / 2) {
            options.populate();
        }
        // SAFETY: the map is only read. As for any memory-mapped reader, what
        // it holds is undefined if another process truncates or rewrites the
        // file while it is mapped.
        let map =
            unsafe { options.map(&file) }.map_err(|e| Error::io(e, describe("memory-map")))?;
        Ok(Input::Mapped(map))
    }

    /// Read everything from `reader` into memory.
    pub fn read(mut reader: impl Read) -> Result<Self> {
        let mut bytes = Vec::new();
        reader
            .read_to_end(&mut bytes)
            .map_err(|e| Error::io(e, "Could not read the GFA"))?;
        Ok(Input::Owned(bytes))
    }
}

/// The memory available for new allocations and page cache, in bytes
/// (`MemAvailable` in /proc/meminfo; `None` where that doesn't exist).
fn available_memory() -> Option<u64> {
    let meminfo = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = meminfo.lines().find(|l| l.starts_with("MemAvailable:"))?;
    let kb: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kb * 1024)
}
