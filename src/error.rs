//! The library's error type.

use std::fmt;

/// What kind of thing went wrong.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ErrorKind {
    /// Reading the input or writing output failed.
    Io,
    /// A line of the GFA (or GAF) is malformed.
    Parse,
    /// A segment name that no S line defines.
    MissingSegment,
    /// Two consecutive path steps that no link joins.
    MissingLink,
    /// The input is well-formed but can't be used as asked (an overlap
    /// longer than its segment, a CIGAR gfatk can't read, no coverage
    /// tags where they are needed...).
    Invalid,
    /// More segments or links than gfatk's 32-bit numbering allows.
    TooLarge,
    /// An error from `gfatk resolve`.
    Resolve,
}

/// An error, with the GFA line it concerns where there is one.
#[derive(Debug)]
pub struct Error {
    kind: ErrorKind,
    line: Option<usize>,
    message: String,
    source: Option<std::io::Error>,
}

/// `Result<T, gfatk::Error>`.
pub type Result<T> = std::result::Result<T, Error>;

impl Error {
    /// An error of `kind`, described by `message`.
    pub fn new(kind: ErrorKind, message: impl Into<String>) -> Self {
        Error {
            kind,
            line: None,
            message: message.into(),
            source: None,
        }
    }

    pub(crate) fn parse(line: usize, message: impl Into<String>) -> Self {
        Self::new(ErrorKind::Parse, message).at_line(line)
    }

    pub(crate) fn invalid(message: impl Into<String>) -> Self {
        Self::new(ErrorKind::Invalid, message)
    }

    pub(crate) fn missing_segment(name: &[u8]) -> Self {
        Self::new(
            ErrorKind::MissingSegment,
            format!(
                "Segment {} is not in the GFA",
                String::from_utf8_lossy(name)
            ),
        )
    }

    pub(crate) fn io(source: std::io::Error, message: impl Into<String>) -> Self {
        Error {
            kind: ErrorKind::Io,
            line: None,
            message: message.into(),
            source: Some(source),
        }
    }

    /// The same error, about line `line` (if it isn't about one already).
    pub(crate) fn at_line(mut self, line: usize) -> Self {
        self.line.get_or_insert(line);
        self
    }

    /// What kind of error this is.
    pub fn kind(&self) -> ErrorKind {
        self.kind
    }

    /// The GFA line it concerns, counting from 1, if any.
    pub fn line(&self) -> Option<usize> {
        self.line
    }

    /// The description, without the line number.
    pub fn message(&self) -> &str {
        &self.message
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(line) = self.line {
            write!(f, "Line {line}: ")?;
        }
        f.write_str(&self.message)?;
        if let Some(source) = &self.source {
            write!(f, ": {source}")?;
        }
        Ok(())
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.source
            .as_ref()
            .map(|e| e as &(dyn std::error::Error + 'static))
    }
}

impl From<std::io::Error> for Error {
    fn from(source: std::io::Error) -> Self {
        let message = match source.kind() {
            std::io::ErrorKind::BrokenPipe => "Output closed",
            _ => "Input or output failed",
        };
        Error::io(source, message)
    }
}

impl Error {
    /// Whether this is a write to a closed pipe (`gfatk ... | head`).
    pub fn is_broken_pipe(&self) -> bool {
        self.source
            .as_ref()
            .is_some_and(|e| e.kind() == std::io::ErrorKind::BrokenPipe)
    }
}
