//! Header validation and UTF-8 conversion errors shared by FASTA and FASTQ.
//! For format-specific errors, see [`crate::fasta::error`] and [`crate::fastq::error`].

mod header;
mod utf8;

pub use self::header::HeaderError;
pub use self::utf8::{FieldFromUtf8Error, FieldUtf8Error};
