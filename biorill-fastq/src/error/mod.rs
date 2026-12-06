//! Errors returned when reading or validating FASTQ records.

use std::ascii::escape_default;

use thiserror::Error;

mod format;
mod read;
mod utf8;

pub use self::format::FormatError;
pub use self::read::{FastqParseError, FastqParseErrorKind, FastqReadError};
pub use self::utf8::{FieldFromUtf8Error, FieldUtf8Error};

/// A FASTQ record failed a format, sequence, or quality check.
#[derive(Debug, PartialEq, Eq, Error)]
pub enum FastqError {
    /// The record violates a FASTQ format rule.
    #[error("{0}")]
    Format(#[from] FormatError),
    /// A sequence byte falls outside the allowed alphabet.
    #[error("The FASTQ sequence contains an unexpected '{}' at byte offset {index}.", escape_default(*.byte))]
    Sequence {
        /// Zero-based byte offset in the sequence.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// The quality check found a byte outside the printable Phred+33 range.
    #[error("The FASTQ quality field contains an unexpected '{}' at byte offset {index}. Quality characters must range from '!' to '~'.", escape_default(*.byte))]
    Quality {
        /// Zero-based byte offset in the quality scores.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}

fn field_name(field: &str) -> &str {
    match field {
        "seqid" => "sequence ID",
        "seq" => "sequence",
        "sep" => "separator",
        "qual" => "quality",
        name => name,
    }
}

#[cfg(test)]
mod tests {
    use super::FastqError;
    use crate::error::FormatError;

    #[test]
    fn sequence_line_feed_message_identifies_the_byte_and_offset() {
        let error = FastqError::Format(FormatError::UnexpectedLineFeed {
            field: "seq",
            index: 2,
        });
        assert_eq!(
            error.to_string(),
            "The sequence field contains a line feed at byte offset 2."
        );
    }

    #[test]
    fn quality_message_escapes_a_non_ascii_byte() {
        let error = FastqError::Quality {
            index: 1,
            byte: 255,
        };
        assert_eq!(
            error.to_string(),
            r"The FASTQ quality field contains an unexpected '\xff' at byte offset 1. Quality characters must range from '!' to '~'."
        );
    }
}
