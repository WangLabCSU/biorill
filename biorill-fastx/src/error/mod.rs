//! Header validation and UTF-8 conversion errors.
//! For FASTQ reading and validation errors, see [`crate::fastq::error`].

use std::fmt;

mod header;
mod utf8;

pub use self::header::HeaderError;
pub use self::utf8::{FieldFromUtf8Error, FieldUtf8Error};

pub(crate) fn field_byte_error(
    field: &'static str,
    index: usize,
    byte: u8,
    expected: &'static str,
) -> impl fmt::Display {
    fmt::from_fn(move |f| {
        if byte == b'\n' {
            return write!(f, "unexpected newline in {field} at byte offset {index}");
        }
        write!(
            f,
            "invalid {field} at byte offset {index}: expected {expected}, found "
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
