//! Error type of the reader.

use std::fmt;

/// A reader error. The decoder fails closed: anything not verified against the oracle is
/// [`Error::Unsupported`] with the precise mode named.
#[derive(Debug)]
pub enum Error {
    /// The input or a mode in it is not supported.
    Unsupported(String),
    /// The input is malformed or inconsistent.
    Malformed(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Unsupported(m) | Error::Malformed(m) => f.write_str(m),
        }
    }
}

impl std::error::Error for Error {}

/// Result with the reader's [`Error`].
pub type Result<T> = std::result::Result<T, Error>;
