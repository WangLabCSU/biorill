use thiserror::Error;

/// A FASTA or FASTQ record violates a format rule.
/// Byte offsets are relative to the field containing the error.
///
/// ```
/// use biorill_fastx::error::FormatError;
/// use biorill_fastx::fastq::FastqParts;
///
/// let parts = FastqParts::new("read 1", "note", "AC", "", "!!");
/// assert_eq!(
///     parts.check_seqid(),
///     Err(FormatError::UnexpectedSpace { field: "seqid", index: 4 })
/// );
/// ```
#[derive(Debug, PartialEq, Eq, Error)]
pub enum FormatError {
    /// The field contains a line feed (`\n`).
    #[error("{field}: unexpected line feed at byte offset {index}")]
    UnexpectedLineFeed {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the line feed in the field.
        index: usize,
    },
    /// The field ends a line with a literal carriage return (`\r`).
    #[error("{field}: trailing carriage return at byte offset {index}")]
    TrailingCarriageReturn {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the carriage return in the field.
        index: usize,
    },
    /// An ASCII space occurs inside the sequence ID.
    #[error("{field}: unexpected space at byte offset {index}")]
    UnexpectedSpace {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the space in the field.
        index: usize,
    },
    /// A FASTA sequence line starts with `>`, which introduces a new header.
    #[error("{field}: unexpected '>' at byte offset {index}")]
    UnexpectedGt {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset in the stored sequence, including line endings.
        index: usize,
    },
    /// The FASTQ sequence and quality have different byte lengths.
    #[error("sequence and quality must have the same byte length (sequence: {sequence_len}, quality: {quality_len})")]
    LengthMismatch {
        /// The sequence length in bytes.
        sequence_len: usize,
        /// The quality length in bytes.
        quality_len: usize,
    },
}

#[cfg(test)]
mod tests {
    use super::FormatError;

    #[test]
    fn unexpected_gt_message_reports_the_field_and_byte_offset() {
        let error = FormatError::UnexpectedGt {
            field: "sequence",
            index: 2,
        };
        assert_eq!(
            error.to_string(),
            "sequence: unexpected '>' at byte offset 2"
        );
    }
}
