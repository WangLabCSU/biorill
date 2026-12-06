use std::io;

use thiserror::Error;

/// A FASTA source could not be read or a record could not be parsed.
#[derive(Debug, Error)]
pub enum FastaReadError {
    /// The underlying source failed while reading.
    #[error("An I/O error occurred while reading the FASTA input.\n{0}")]
    Read(#[from] io::Error),
    /// The first nonblank line does not start with `>`.
    #[error("{source}")]
    Parse {
        /// The underlying parse error.
        #[from]
        source: FastaParseError,
    },
    /// Consuming the next record or blank line would exceed the largest byte offset.
    #[error("Reading further would exceed the maximum 64-bit byte offset.")]
    OffsetOverflow,
}

/// The first nonblank input line did not start with `>`.
#[derive(Debug, PartialEq, Eq, Error)]
#[error("The FASTA header at byte offset {offset} must start with '>'.\n{text}")]
pub struct FastaParseError {
    offset: u64,
    text: String,
}

impl FastaParseError {
    pub(crate) fn new(offset: u64, text: String) -> Self {
        Self { offset, text }
    }

    /// Returns the zero-based byte offset of the rejected line in the input.
    pub fn offset(&self) -> u64 {
        self.offset
    }

    /// Returns the rejected line without its line ending. Invalid UTF-8 appears as `�`.
    pub fn text(&self) -> &str {
        &self.text
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error as _;

    use super::{FastaParseError, FastaReadError};

    #[test]
    fn read_error_exposes_the_parse_error_as_its_source() {
        let error = FastaReadError::from(FastaParseError::new(2, "bad header".into()));
        let parsed = error
            .source()
            .unwrap()
            .downcast_ref::<FastaParseError>()
            .unwrap();
        assert_eq!(parsed.offset(), 2);
        assert_eq!(parsed.text(), "bad header");
        assert_eq!(
            error.to_string(),
            "The FASTA header at byte offset 2 must start with '>'.\nbad header"
        );
    }
}
