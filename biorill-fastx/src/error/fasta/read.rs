use std::io;

use thiserror::Error;

/// A FASTA source could not be read or a record could not be parsed.
#[derive(Debug, Error)]
pub enum FastaReadError {
    /// The underlying source failed while reading.
    #[error("could not read FASTA input: {0}")]
    Read(#[from] io::Error),
    /// The input does not begin with a FASTA header.
    #[error("{source}")]
    Parse {
        /// The underlying parse error.
        #[from]
        source: FastaParseError,
    },
    /// Consuming the next record or blank line would exceed the largest byte offset.
    #[error("FASTA input byte offset exceeds u64::MAX")]
    OffsetOverflow,
}

/// The first nonblank input line did not start with `>`.
#[derive(Debug, PartialEq, Eq, Error)]
#[error("expected a FASTA header starting with '>' at byte offset {byte_offset}\n{text}")]
pub struct FastaParseError {
    byte_offset: u64,
    text: String,
}

impl FastaParseError {
    pub(crate) fn new(byte_offset: u64, text: String) -> Self {
        Self { byte_offset, text }
    }

    /// Returns the zero-based byte offset of the rejected line in the input.
    pub fn byte_offset(&self) -> u64 {
        self.byte_offset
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
        assert_eq!(parsed.byte_offset(), 2);
        assert_eq!(parsed.text(), "bad header");
        assert_eq!(
            error.to_string(),
            "expected a FASTA header starting with '>' at byte offset 2\nbad header"
        );
    }
}
