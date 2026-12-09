use thiserror::Error;

use super::field_name;

/// Error returned when a FASTA record violates a structural format rule.
///
/// All `index` values are zero-based byte offsets within the reported `field`.
///
/// ```
/// use biorill_fasta::error::{FastaError, FormatError};
/// use biorill_fasta::FastaParts;
///
/// let parts = FastaParts::new("read 1", "note", "AC");
/// assert_eq!(
///     parts.check_seqid(),
///     Err(FastaError::Format(FormatError::UnexpectedSpace { field: "seqid", index: 4 }))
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
    /// A FASTA sequence line starts with `>`, which introduces a new header.
    #[error("A line in the {} starts with '>' at byte offset {index}.", field_name(.field))]
    UnexpectedGt {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset in the stored sequence, including line endings.
        index: usize,
    },
}

#[cfg(test)]
mod tests {
    use super::FormatError;

    #[test]
    fn unexpected_gt_message_reports_the_field_and_byte_offset() {
        let error = FormatError::UnexpectedGt {
            field: "seq",
            index: 2,
        };
        assert_eq!(
            error.to_string(),
            "A line in the sequence starts with '>' at byte offset 2."
        );
    }
}
