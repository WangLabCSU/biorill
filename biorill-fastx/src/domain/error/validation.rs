use std::fmt;

use thiserror::Error;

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
    pub(in crate::domain) fn new(sequence_len: usize, quality_len: usize) -> Self {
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
    /// The sequence contains a line feed or fails the optional nucleotide check.
    #[error("{}", field_byte_error("sequence", *.index, *.byte, "an IUPAC nucleotide"))]
    InvalidSequence {
        /// Zero-based byte position in the sequence.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// The quality contains a line feed or fails the optional Phred+33 check.
    #[error("{}", field_byte_error("quality", *.index, *.byte, "a Phred+33 character ('!' through '~')"))]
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
    #[error("{}", field_byte_error("separator", *.index, *.byte, "a single line"))]
    InvalidSeparator {
        /// Zero-based byte position in the content after the leading `+`.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}

/// A FASTQ header failed validation.
#[derive(Debug, Error)]
pub enum HeaderError {
    /// A complete header contains a line feed.
    #[error("{}", field_byte_error("header", *.index, *.byte, "a single line"))]
    InvalidHeader {
        /// Zero-based byte position in the complete header.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// A separately supplied ID contains an ASCII space or line feed.
    #[error("FASTQ identifier must fit on one line and contain no ASCII spaces")]
    InvalidId,
    /// A separately supplied description contains a line feed.
    #[error("{}", field_byte_error("description", *.index, *.byte, "a single line"))]
    InvalidDescription {
        /// Zero-based byte position in the description.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}

fn field_byte_error(
    field: &'static str,
    index: usize,
    byte: u8,
    expected: &'static str,
) -> impl fmt::Display {
    fmt::from_fn(move |f| {
        if byte == b'\n' {
            return write!(
                f,
                "unexpected newline in FASTQ {field} at byte offset {index}"
            );
        }
        write!(
            f,
            "invalid FASTQ {field} at byte offset {index}: expected {expected}, found "
        )?;
        match byte {
            b' ' => f.write_str("a space"),
            b'\t' => f.write_str("a tab"),
            b'\r' => f.write_str("a carriage return"),
            b'!'..=b'~' => write!(f, "{:?}", char::from(byte)),
            _ => write!(f, "0x{byte:02X}"),
        }
    })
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
            "unexpected newline in FASTQ sequence at byte offset 2"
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
            "invalid FASTQ quality at byte offset 1: expected a Phred+33 character ('!' through '~'), found 0xFF"
        );
    }
}
