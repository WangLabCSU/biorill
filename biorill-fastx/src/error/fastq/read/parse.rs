use thiserror::Error;

use crate::error::FormatError;

/// A four-line FASTQ record could not be parsed.
#[derive(Debug, Error)]
#[error("The FASTQ input is invalid at byte offset {offset}. {kind}\n{record}")]
pub struct FastqParseError {
    #[source]
    kind: FastqParseErrorKind,
    offset: u64,
    record: String,
}

/// The reason a FASTQ record could not be parsed.
#[derive(Debug, PartialEq, Eq, Error)]
pub enum FastqParseErrorKind {
    /// The first line does not start with `@`.
    #[error("The FASTQ header must start with '@'.")]
    InvalidHeader,
    /// The record violates a FASTQ format rule.
    #[error("{0}")]
    Format(#[from] FormatError),
    /// The third line does not start with `+`.
    #[error("The FASTQ separator must start with '+'.")]
    InvalidSeparator,
    /// The input ended before the sequence line.
    #[error("The FASTQ input ended before the sequence line.")]
    MissingSequence,
    /// The input ended before the separator line.
    #[error("The FASTQ input ended before the separator line.")]
    MissingSeparator,
    /// The input ended before the quality line. A nonempty third line without
    /// a final newline also reports this error, even if it starts with a byte other than `+`.
    #[error("The FASTQ input ended before the quality line.")]
    MissingQuality,
}

impl FastqParseError {
    /// Creates an error with a zero-based input byte offset and the record text so far.
    pub fn new(kind: FastqParseErrorKind, offset: u64, record: String) -> Self {
        Self {
            kind,
            offset,
            record,
        }
    }

    /// Returns the reason parsing failed.
    pub fn kind(&self) -> &FastqParseErrorKind {
        &self.kind
    }

    /// Returns the zero-based input byte offset of the rejected line.
    /// For a missing line, returns the position immediately after the last input byte.
    pub fn offset(&self) -> u64 {
        self.offset
    }

    /// Returns the record text captured up to the error.
    /// The reader joins the lines with `\n` and replaces invalid UTF-8 with `�`.
    ///
    /// ```
    /// use biorill_fastx::error::{FastqParseErrorKind, FastqReadError};
    /// use biorill_fastx::fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n-\n".as_slice());
    /// let Err(FastqReadError::Parse { source }) = reader.slice_record() else {
    ///     panic!("expected an invalid separator");
    /// };
    /// assert_eq!(source.kind(), &FastqParseErrorKind::InvalidSeparator);
    /// assert_eq!(source.offset(), 6);
    /// assert_eq!(source.record(), "@r\nAC\n-");
    /// ```
    pub fn record(&self) -> &str {
        &self.record
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error as _;

    use super::{FastqParseError, FastqParseErrorKind};
    use crate::error::FormatError;

    #[test]
    fn length_mismatch_is_reachable_through_the_parse_error_chain() {
        let error = FastqParseError::new(
            FormatError::LengthMismatch {
                sequence_len: 2,
                quality_len: 1,
            }
            .into(),
            8,
            "@r\nAC\n+\n!".into(),
        );
        let kind = error
            .source()
            .unwrap()
            .downcast_ref::<FastqParseErrorKind>()
            .unwrap();
        assert_eq!(kind, error.kind());
        let cause = kind
            .source()
            .unwrap()
            .downcast_ref::<FormatError>()
            .unwrap();
        assert_eq!(
            cause,
            &FormatError::LengthMismatch {
                sequence_len: 2,
                quality_len: 1
            }
        );
    }

    #[test]
    fn record_errors_display_the_byte_offset_reason_and_record_text() {
        use FastqParseErrorKind::{
            InvalidSeparator, MissingQuality, MissingSeparator, MissingSequence,
        };

        for (kind, offset, record, reason) in [
            (
                InvalidSeparator,
                6,
                "@r\nAC\n",
                "The FASTQ separator must start with '+'.",
            ),
            (
                MissingSequence,
                2,
                "@r",
                "The FASTQ input ended before the sequence line.",
            ),
            (
                MissingSeparator,
                4,
                "@r\n",
                "The FASTQ input ended before the separator line.",
            ),
            (
                MissingQuality,
                7,
                "@r\nAC\n+",
                "The FASTQ input ended before the quality line.",
            ),
            (
                FormatError::LengthMismatch {
                    sequence_len: 2,
                    quality_len: 1,
                }
                .into(),
                8,
                "@r\nAC\n+\n!",
                "The sequence is 2 bytes long and the quality field is 1 byte long. Their lengths must match.",
            ),
        ] {
            let error = FastqParseError::new(kind, offset, record.into());
            assert_eq!(
                error.to_string(),
                format!("The FASTQ input is invalid at byte offset {offset}. {reason}\n{record}")
            );
        }
    }

    #[test]
    fn invalid_header_message_includes_the_entire_long_header() {
        let prefix = "读".repeat(60);
        let error =
            FastqParseError::new(FastqParseErrorKind::InvalidHeader, 1, format!("{prefix}末"));
        assert_eq!(
            error.to_string(),
            format!(
                "The FASTQ input is invalid at byte offset 1. The FASTQ header must start with '@'.\n{prefix}末"
            )
        );
    }
}
