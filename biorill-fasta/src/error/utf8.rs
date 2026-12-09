use std::fmt;

use stringbytes::{AsBytes, FromUtf8Error, Utf8Error};
use thiserror::Error;

use super::field_name;

/// A record field could not be borrowed as UTF-8 text.
///
/// ```
/// use biorill_fasta::FastaFields;
///
/// let fields = FastaFields::new(b"read".as_slice(), b"A\xff");
/// let error = fields.try_str_fields().unwrap_err();
/// assert_eq!(error.field, "seq");
/// assert_eq!(error.source.valid_up_to(), 1);
/// assert_eq!(error.to_string(), "The sequence contains an invalid UTF-8 sequence at byte offset 1.");
/// ```
#[derive(Debug, Error)]
pub struct FieldUtf8Error {
    /// The name of the field containing invalid UTF-8.
    pub field: &'static str,
    /// The UTF-8 error, with its byte offset relative to the field.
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
            "The {} {reason} UTF-8 sequence at byte offset {}.",
            field_name(self.field),
            self.source.valid_up_to()
        )
    }
}

/// A record field could not be converted to an owned string.
///
/// ```
/// use biorill_fasta::FastaFields;
///
/// let fields = FastaFields::new(vec![b'r', 0xe2], vec![]);
/// let error = fields.try_into_string_fields().unwrap_err();
/// assert_eq!(error.field, "header");
/// assert_eq!(error.to_string(), "The header ends with an incomplete UTF-8 sequence at byte offset 1.");
/// assert_eq!(error.source.into_inner(), vec![b'r', 0xe2]);
/// ```
pub struct FieldFromUtf8Error<T> {
    /// The name of the field containing invalid UTF-8.
    pub field: &'static str,
    /// The UTF-8 error together with the field's original storage.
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
        // `T` may borrow local data, so delegate to `FromUtf8Error::source`,
        // which returns the underlying `'static` `Utf8Error`.
        std::error::Error::source(&self.source)
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error;

    use stringbytes::{AsBytes, Utf8Error};

    use super::FieldFromUtf8Error;

    #[test]
    fn source_reports_the_utf8_error_for_locally_borrowed_storage() {
        let bytes = [255];
        let source = bytes.as_slice().try_into_string().unwrap_err();
        let error = FieldFromUtf8Error {
            field: "header",
            source,
        };
        let source = error.source().unwrap().downcast_ref::<Utf8Error>().unwrap();
        assert_eq!(source.valid_up_to(), 0);
    }
}
