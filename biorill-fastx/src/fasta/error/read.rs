use std::io;

use thiserror::Error;

/// An input error or a missing FASTA header.
#[derive(Debug, Error)]
pub enum FastaReadError {
    /// The underlying source failed while reading.
    #[error("could not read FASTA input: {0}")]
    Read(#[from] io::Error),
    /// The first nonblank line did not begin with `>`.
    #[error("expected a FASTA header starting with '>' on line {line}\n{text}")]
    InvalidHeader {
        /// One-based physical line number.
        line: usize,
        /// The rejected line, with invalid UTF-8 replaced for display.
        text: String,
    },
}
