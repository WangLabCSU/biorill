use thiserror::Error;

/// A four-line FASTQ record could not be parsed.
#[derive(Debug, Error)]
pub enum ParseError {
    /// The first line does not start with `@`.
    #[error("expected '@' at record start\n{record}")]
    InvalidHead { line: usize, record: String },
    /// The sequence and quality byte lengths differ.
    #[error("sequence and quality lengths do not match ({seq} vs {qual})\n{record}")]
    UnequalLength {
        line: usize,
        record: String,
        seq: usize,
        qual: usize,
    },
    /// The third line does not start with `+`.
    #[error("expected '+' at separator line start\n{record}")]
    InvalidSep { line: usize, record: String },
    /// The input ended before all four record lines were supplied.
    #[error("unexpected EOF\n{record}")]
    UnexpectedEof { line: usize, record: String },
}

impl ParseError {
    /// Returns the number of completed physical lines at the error.
    /// Includes a rejected line's newline when present. An incomplete final
    /// line without a newline is not counted; the result can therefore be zero.
    pub fn line(&self) -> usize {
        match self {
            Self::InvalidHead { line, .. }
            | Self::UnequalLength { line, .. }
            | Self::InvalidSep { line, .. }
            | Self::UnexpectedEof { line, .. } => *line,
        }
    }
}
