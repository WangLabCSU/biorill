//! Errors returned when reading or validating FASTQ records.

use std::ascii::escape_default;

use thiserror::Error;

mod read;

pub use self::read::{FastqReadError, ParseError, ParseErrorKind};

use crate::error::HeaderError;

/// Sequence and quality have different byte lengths.
#[derive(Debug, PartialEq, Eq, Error)]
#[error("sequence and quality must have the same byte length (sequence: {sequence_len}, quality: {quality_len})")]
pub struct LengthMismatch {
    /// The sequence byte length.
    sequence_len: usize,
    /// The quality byte length.
    quality_len: usize,
}

impl LengthMismatch {
    pub(crate) fn new(sequence_len: usize, quality_len: usize) -> Self {
        Self {
            sequence_len,
            quality_len,
        }
    }

    /// Returns the sequence length in bytes.
    pub fn sequence_len(&self) -> usize {
        self.sequence_len
    }

    /// Returns the quality length in bytes.
    pub fn quality_len(&self) -> usize {
        self.quality_len
    }
}

/// A FASTQ header, sequence, separator, or quality line failed validation.
#[derive(Debug, Error)]
pub enum FastqError {
    /// The header or one of its components is invalid.
    #[error("{0}")]
    InvalidHeader(#[from] HeaderError),
    /// A field ends in a carriage return that would become part of the line ending.
    #[error("unexpected trailing carriage return in FASTQ {field} at byte offset {index}")]
    TrailingCarriageReturn {
        /// Name of the field that ends in a carriage return.
        field: &'static str,
        /// Zero-based byte position within that field.
        index: usize,
    },
    /// The sequence contains a line feed or fails the optional nucleotide check.
    #[error(
        "invalid FASTQ sequence at byte offset {index}: expected {expected}, found b'{}'",
        escape_default(*.byte),
        expected = if *byte == b'\n' { "a single line" } else { "an IUPAC nucleotide" }
    )]
    InvalidSequence {
        /// Zero-based byte position in the sequence.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// The quality contains a line feed or fails the optional Phred+33 check.
    #[error(
        "invalid FASTQ quality at byte offset {index}: expected {expected}, found b'{}'",
        escape_default(*.byte),
        expected = if *byte == b'\n' { "a single line" } else { "'!' through '~'" }
    )]
    InvalidQuality {
        /// Zero-based byte position in the quality scores.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// The sequence and quality have different byte lengths.
    #[error("{0}")]
    LengthMismatch(#[from] LengthMismatch),
    /// The separator content contains a line feed.
    #[error("unexpected newline in FASTQ separator at byte offset {index}")]
    InvalidSeparator {
        /// Zero-based byte position in the content after the leading `+`.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}

#[cfg(test)]
mod tests {
    use super::FastqError;

    #[test]
    fn sequence_newline_message_identifies_the_single_line_rule() {
        let error = FastqError::InvalidSequence {
            index: 2,
            byte: b'\n',
        };
        assert_eq!(
            error.to_string(),
            r"invalid FASTQ sequence at byte offset 2: expected a single line, found b'\n'"
        );
    }

    #[test]
    fn quality_message_preserves_the_value_of_a_non_ascii_byte() {
        let error = FastqError::InvalidQuality {
            index: 1,
            byte: 255,
        };
        assert_eq!(
            error.to_string(),
            r"invalid FASTQ quality at byte offset 1: expected '!' through '~', found b'\xff'"
        );
    }
}
