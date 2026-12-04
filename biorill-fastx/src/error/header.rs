use thiserror::Error;

use super::field_byte_error;

/// A FASTQ header failed validation.
#[derive(Debug, Error)]
pub enum HeaderError {
    /// A complete header contains a line feed.
    #[error("{}", field_byte_error("FASTQ header", *.index, *.byte, "a single line"))]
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
    #[error("{}", field_byte_error("FASTQ description", *.index, *.byte, "a single line"))]
    InvalidDescription {
        /// Zero-based byte position in the description.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}
