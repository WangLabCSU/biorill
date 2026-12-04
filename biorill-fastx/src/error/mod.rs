//! Errors returned when reading, validating, or converting FASTQ records.

mod read;
mod utf8;
mod validation;

pub use self::read::{ParseError, ParseErrorKind, ReadError};
pub use self::utf8::{FieldFromUtf8Error, FieldUtf8Error};
pub use self::validation::{FastqError, HeaderError, LengthMismatch};
