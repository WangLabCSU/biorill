use std::io;

use thiserror::Error;

mod parse;

pub use self::parse::{FastqParseError, FastqParseErrorKind};

/// A FASTQ source could not be read or a record could not be parsed.
/// Parse errors include the count of completed physical lines. I/O errors do
/// not include this count; use the reader's `offset()` method for input progress.
/// Inspect the underlying cause with `std::error::Error::source()`.
#[derive(Debug, Error)]
pub enum FastqReadError {
    /// The input failed while reading bytes for a record.
    #[error("could not read FASTQ input: {source}")]
    Read {
        /// The underlying input failure.
        #[from]
        source: io::Error,
    },
    /// The record is invalid or incomplete.
    #[error("{source}")]
    Parse {
        /// The underlying record failure.
        #[from]
        source: FastqParseError,
    },
}

#[cfg(test)]
mod tests {
    use std::error::Error as _;
    use std::io;

    use super::{FastqParseError, FastqParseErrorKind, FastqReadError};

    #[test]
    fn parse_errors_preserve_the_line_and_domain_cause() {
        let error = FastqReadError::Parse {
            source: FastqParseError::new(FastqParseErrorKind::InvalidHeader, 42, "SEQ_ID".into()),
        };
        assert_eq!(
            error.to_string(),
            "expected a FASTQ header starting with '@' (lines read: 42)\nSEQ_ID"
        );
        assert!(error.source().unwrap().is::<FastqParseError>());
    }

    #[test]
    fn read_errors_preserve_the_io_cause() {
        let error = FastqReadError::from(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated input",
        ));
        assert_eq!(
            error.to_string(),
            "could not read FASTQ input: truncated input"
        );
        assert_eq!(
            error
                .source()
                .unwrap()
                .downcast_ref::<io::Error>()
                .unwrap()
                .kind(),
            io::ErrorKind::UnexpectedEof
        );
    }
}
