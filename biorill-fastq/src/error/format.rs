use thiserror::Error;

use super::field_name;

/// A FASTQ record violates a format rule.
/// Byte offsets are relative to the field containing the error.
///
/// ```
/// use biorill_fastq::error::{FastqError, FormatError};
/// use biorill_fastq::FastqParts;
///
/// let parts = FastqParts::new("read 1", "note", "AC", "", "!!");
/// assert_eq!(
///     parts.check_seqid(),
///     Err(FastqError::Format(FormatError::UnexpectedSpace { field: "seqid", index: 4 }))
/// );
/// ```
#[derive(Debug, PartialEq, Eq, Error)]
pub enum FormatError {
    /// The field contains a line feed (`\n`).
    #[error("The {} field contains a line feed at byte offset {index}.", field_name(.field))]
    UnexpectedLineFeed {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the line feed in the field.
        index: usize,
    },
    /// The last byte of the field is a carriage return (`\r`).
    #[error("The {} ends with a carriage return at byte offset {index}.", field_name(.field))]
    TrailingCarriageReturn {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the carriage return in the field.
        index: usize,
    },
    /// An ASCII space occurs inside the sequence ID.
    #[error("The {} contains a space at byte offset {index}.", field_name(.field))]
    UnexpectedSpace {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the space in the field.
        index: usize,
    },
    /// The FASTQ sequence and quality have different byte lengths.
    #[error(
        "The sequence is {sequence_len} {} long and the quality field is {quality_len} {} long. Their lengths must match.",
        byte_unit(*.sequence_len), byte_unit(*.quality_len)
    )]
    LengthMismatch {
        /// The sequence length in bytes.
        sequence_len: usize,
        /// The quality length in bytes.
        quality_len: usize,
    },
}

fn byte_unit(len: usize) -> &'static str {
    if len == 1 {
        "byte"
    } else {
        "bytes"
    }
}
