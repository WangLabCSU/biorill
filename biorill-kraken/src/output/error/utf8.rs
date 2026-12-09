use std::fmt;

use stringbytes::{AsBytes, FromUtf8Error, Utf8Error};
use thiserror::Error;

use super::field_name;

/// A record field could not be borrowed as UTF-8 text.
#[derive(Debug, Error)]
pub struct FieldUtf8Error {
    /// Name of the first invalid field.
    pub field: &'static str,
    /// UTF-8 error relative to the start of the text field.
    pub source: Utf8Error,
}

impl fmt::Display for FieldUtf8Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let reason = if self.source.error_len().is_some() {
            "contains an invalid"
        } else {
            "ends with an incomplete"
        };
        write!(
            f,
            "The {} field {reason} UTF-8 sequence at byte offset {}.",
            field_name(self.field),
            self.source.valid_up_to()
        )
    }
}

/// A record field could not be converted to an owned UTF-8 string.
pub struct FieldFromUtf8Error<T> {
    /// Name of the first invalid field.
    pub field: &'static str,
    /// UTF-8 error and the original text field.
    pub source: FromUtf8Error<T>,
}

impl<T: AsBytes> fmt::Debug for FieldFromUtf8Error<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("FieldFromUtf8Error")
            .field("field", &self.field)
            .field("source", &self.source)
            .finish()
    }
}

impl<T> fmt::Display for FieldFromUtf8Error<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(
            &FieldUtf8Error {
                field: self.field,
                source: self.source.utf8_error(),
            },
            f,
        )
    }
}

impl<T: AsBytes> std::error::Error for FieldFromUtf8Error<T> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        std::error::Error::source(&self.source)
    }
}
