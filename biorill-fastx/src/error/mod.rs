//! Header validation and UTF-8 conversion errors.
//! For FASTQ reading and validation errors, see [`crate::fastq::error`].

mod header;
mod utf8;

pub use self::header::HeaderError;
pub use self::utf8::{FieldFromUtf8Error, FieldUtf8Error};
