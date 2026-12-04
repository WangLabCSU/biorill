use thiserror::Error;

/// A FASTQ header failed validation.
#[derive(Debug, Error)]
pub enum HeaderError {
    /// A complete header contains a line feed.
    #[error("unexpected newline in FASTQ header at byte offset {index}")]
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
    #[error("unexpected newline in FASTQ description at byte offset {index}")]
    InvalidDescription {
        /// Zero-based byte position in the description.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}
