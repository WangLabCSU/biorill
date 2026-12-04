//! Errors returned when reading or validating FASTA records.

use std::ascii::escape_default;

use thiserror::Error;

mod read;

pub use self::read::FastaReadError;

use crate::error::HeaderError;

/// A FASTA header or sequence failed validation.
#[derive(Debug, Error)]
pub enum FastaError {
    /// The header or one of its components is invalid.
    #[error(transparent)]
    InvalidHeader(#[from] HeaderError),
    /// A supplied sequence has a line starting with `>` or fails the
    /// optional IUPAC nucleotide check.
    #[error(
        "invalid FASTA sequence at byte offset {index}: b'{}' {reason}",
        escape_default(*.byte),
        reason = if *byte == b'>' {
            "is not an IUPAC nucleotide and starts a FASTA header when it begins a line"
        } else {
            "is not an IUPAC nucleotide"
        }
    )]
    InvalidSequence {
        /// Zero-based byte offset in the sequence, excluding line endings in wrapped records.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}

#[cfg(test)]
mod tests {
    use super::FastaError;

    #[test]
    fn invalid_sequence_message_explains_the_header_marker() {
        let error = FastaError::InvalidSequence {
            index: 2,
            byte: b'>',
        };
        assert_eq!(error.to_string(), "invalid FASTA sequence at byte offset 2: b'>' is not an IUPAC nucleotide and starts a FASTA header when it begins a line");
    }
}
