use thiserror::Error;

/// A FASTA or FASTQ header failed validation.
#[derive(Debug, Error)]
pub enum HeaderError {
    /// A complete header contains a line feed.
    #[error("unexpected newline in header at byte offset {index}")]
    InvalidHeader {
        /// Zero-based byte position in the complete header.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// A separately supplied sequence ID contains an ASCII space or line feed.
    #[error("sequence identifier must fit on one line and contain no ASCII spaces")]
    InvalidSeqid,
    /// A separately supplied description contains a line feed.
    #[error("unexpected newline in description at byte offset {index}")]
    InvalidDescription {
        /// Zero-based byte position in the description.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}
