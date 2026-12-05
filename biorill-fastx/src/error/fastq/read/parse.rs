use std::fmt;

use thiserror::Error;

use crate::error::FormatError;

/// A four-line FASTQ record could not be parsed.
#[derive(Debug, Error)]
pub struct FastqParseError {
    #[source]
    kind: FastqParseErrorKind,
    line: usize,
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
    /// Creates an error with the number of complete lines read and the record text so far.
    pub fn new(kind: FastqParseErrorKind, line: usize, record: String) -> Self {
        Self { kind, line, record }
    }

    /// Returns the reason parsing failed.
    pub fn kind(&self) -> &FastqParseErrorKind {
        &self.kind
    }

    /// Returns the number of complete physical lines read up to the error.
    /// A rejected line counts if it ends with a newline. The result can be zero.
    pub fn line(&self) -> usize {
        self.line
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
    /// assert_eq!(source.record(), "@r\nAC\n-");
    /// ```
    pub fn record(&self) -> &str {
        &self.record
    }
}

impl fmt::Display for FastqParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let unit = if self.line == 1 { "line" } else { "lines" };
        writeln!(f, "{} The reader has read {} {unit}.", self.kind, self.line)?;
        f.write_str(&self.record)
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
            4,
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
    fn record_errors_display_the_line_count_reason_and_record_text() {
        use FastqParseErrorKind::{
            InvalidSeparator, MissingQuality, MissingSeparator, MissingSequence,
        };

        for (kind, line, record, reason) in [
            (
                InvalidSeparator,
                3,
                "@r\nAC\n",
                "The FASTQ separator must start with '+'.",
            ),
            (
                MissingSequence,
                0,
                "@r",
                "The FASTQ input ended before the sequence line.",
            ),
            (
                MissingSeparator,
                2,
                "@r\n",
                "The FASTQ input ended before the separator line.",
            ),
            (
                MissingQuality,
                3,
                "@r\nAC\n+",
                "The FASTQ input ended before the quality line.",
            ),
            (
                FormatError::LengthMismatch {
                    sequence_len: 2,
                    quality_len: 1,
                }
                .into(),
                4,
                "@r\nAC\n+\n!",
                "The sequence is 2 bytes long and the quality field is 1 byte long. Their lengths must match.",
            ),
        ] {
            let error = FastqParseError::new(kind, line, record.into());
            assert_eq!(
                error.to_string(),
                format!("{reason} The reader has read {line} lines.\n{record}")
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
                "The FASTQ header must start with '@'. The reader has read 1 line.\n{prefix}末"
            )
        );
    }
}
