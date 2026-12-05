use std::io;

use thiserror::Error;

mod parse;

pub use self::parse::{FastqParseError, FastqParseErrorKind};

/// A FASTQ source could not be read or a record could not be parsed.
/// Parse errors include the byte offset in the input.
/// Inspect the underlying cause with `std::error::Error::source()`.
#[derive(Debug, Error)]
pub enum FastqReadError {
    /// The input failed while reading bytes for a record.
    #[error("An I/O error occurred while reading the FASTQ input.\n{source}")]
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
    /// The input position would exceed the largest 64-bit byte offset.
    #[error("Reading further would exceed the maximum 64-bit byte offset.")]
    OffsetOverflow,
}

#[cfg(test)]
mod tests {
    use std::error::Error as _;
    use std::io;

    use super::{FastqParseError, FastqParseErrorKind, FastqReadError};

    #[test]
    fn parse_errors_preserve_the_offset_and_domain_cause() {
        let error = FastqReadError::Parse {
            source: FastqParseError::new(FastqParseErrorKind::InvalidHeader, 42, "SEQ_ID".into()),
        };
        assert_eq!(
            error.to_string(),
            "The FASTQ input is invalid at byte offset 42. The FASTQ header must start with '@'.\nSEQ_ID"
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
            "An I/O error occurred while reading the FASTQ input.\ntruncated input"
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
