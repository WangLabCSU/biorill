use std::io;

use thiserror::Error;

use crate::domain::ParseError;

/// A FASTQ source could not be read or a record could not be parsed.
/// Parse errors include the count of completed physical lines. I/O errors do
/// not include this count; use the reader's `offset()` method for input progress.
/// Inspect the underlying cause with `std::error::Error::source()`.
#[derive(Debug, Error)]
pub enum Error {
    /// The input failed while reading bytes for a record.
    #[error("Failed to read FASTQ: {source}")]
    Read {
        /// The underlying input failure.
        #[from]
        source: io::Error,
    },
    /// The record is invalid or incomplete.
    #[error("FASTQ parse error (line: {}): {source}", .source.line())]
    Parse {
        /// The underlying record failure.
        #[from]
        source: ParseError,
    },
}

#[cfg(test)]
mod tests {
    use std::error::Error as _;

    use super::*;

    #[test]
    fn parse_errors_preserve_the_line_and_domain_cause() {
        let error = Error::Parse {
            source: ParseError::InvalidHead {
                line: 42,
                record: "SEQ_ID".into(),
            },
        };
        assert_eq!(
            error.to_string(),
            "FASTQ parse error (line: 42): expected '@' at record start\nSEQ_ID"
        );
        assert!(error.source().unwrap().is::<ParseError>());
        let error = Error::Parse {
            source: ParseError::UnequalLength {
                line: 100,
                record: "SEQ\nQUAL".into(),
                seq: 10,
                qual: 8,
            },
        };
        assert_eq!(error.to_string(), "FASTQ parse error (line: 100): sequence and quality lengths do not match (10 vs 8)\nSEQ\nQUAL");
    }

    #[test]
    fn read_errors_preserve_the_io_cause() {
        let error = Error::from(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated input",
        ));
        assert_eq!(error.to_string(), "Failed to read FASTQ: truncated input");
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
