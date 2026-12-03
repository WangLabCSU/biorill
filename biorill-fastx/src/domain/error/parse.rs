use std::fmt;

use thiserror::Error;

use super::LengthMismatch;

/// A four-line FASTQ record could not be parsed.
///
/// The message includes the number of complete lines read. The `record` field
/// holds the lines available for the failing record, joined with a newline.
/// Invalid UTF-8 is shown with the replacement character.
#[derive(Debug, Error)]
pub enum ParseError {
    /// The first line does not start with `@`.
    #[error(
        "expected a FASTQ header starting with '@', found {} (complete lines read: {line})",
        preview(record)
    )]
    InvalidHeader { line: usize, record: String },
    /// The sequence and quality byte lengths differ.
    #[error("FASTQ record {} (complete lines read: {line}): {}", header_preview(record), LengthMismatch::new(*.sequence_len, *.quality_len))]
    LengthMismatch {
        line: usize,
        record: String,
        sequence_len: usize,
        quality_len: usize,
    },
    /// The third line does not start with `+`.
    #[error("FASTQ record {} (complete lines read: {line}): expected a separator starting with '+', found {}", header_preview(record), preview(record.rsplit('\n').next().unwrap_or_default()))]
    InvalidSeparator { line: usize, record: String },
    /// The input ended before all four record lines were supplied.
    #[error(
        "FASTQ record {} (complete lines read: {line}): input ended before the {} line",
        header_preview(record),
        missing_line(record)
    )]
    UnexpectedEof { line: usize, record: String },
}

impl ParseError {
    /// Returns the number of completed physical lines at the error.
    /// Includes a rejected line's newline when present. An incomplete final
    /// line without a newline is not counted; the result can therefore be zero.
    pub fn line(&self) -> usize {
        match self {
            Self::InvalidHeader { line, .. }
            | Self::LengthMismatch { line, .. }
            | Self::InvalidSeparator { line, .. }
            | Self::UnexpectedEof { line, .. } => *line,
        }
    }
}

fn header_preview(record: &str) -> impl fmt::Display + '_ {
    preview(record.split('\n').next().unwrap_or_default())
}

fn preview(line: &str) -> impl fmt::Display + '_ {
    fmt::from_fn(move |f| {
        if line.is_empty() {
            return f.write_str("an empty line");
        }
        match line.char_indices().nth(60) {
            Some((end, _)) => write!(f, "{:?}…", &line[..end]),
            None => write!(f, "{line:?}"),
        }
    })
}

fn missing_line(record: &str) -> &'static str {
    // A newline separates each available field, including an empty sequence.
    match record.splitn(3, '\n').count() {
        1 => "sequence",
        2 => "separator",
        _ => "quality",
    }
}

#[cfg(test)]
mod tests {
    use super::ParseError;

    #[test]
    fn truncation_after_an_empty_sequence_names_the_missing_separator() {
        let error = ParseError::UnexpectedEof {
            line: 2,
            record: "@r\n".into(),
        };
        assert_eq!(
            error.to_string(),
            r#"FASTQ record "@r" (complete lines read: 2): input ended before the separator line"#
        );
    }

    #[test]
    fn an_empty_separator_is_reported_as_an_empty_line() {
        let error = ParseError::InvalidSeparator {
            line: 3,
            record: "@r\nAC\n".into(),
        };
        assert_eq!(
            error.to_string(),
            r#"FASTQ record "@r" (complete lines read: 3): expected a separator starting with '+', found an empty line"#
        );
    }

    #[test]
    fn a_long_header_preview_ends_at_a_character_boundary() {
        let prefix = "读".repeat(60);
        let error = ParseError::InvalidHeader {
            line: 1,
            record: format!("{prefix}末"),
        };
        assert_eq!(
            error.to_string(),
            format!(
                r#"expected a FASTQ header starting with '@', found "{prefix}"… (complete lines read: 1)"#
            )
        );
    }
}
