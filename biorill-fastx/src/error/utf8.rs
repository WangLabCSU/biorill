use std::fmt;

use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};
use thiserror::Error;

/// A FASTQ field could not be borrowed as UTF-8 text.
///
/// ```
/// use biorill_fastx::Header;
///
/// let header = Header::from_components(b"r1".as_slice(), b"A\xff")?;
/// let error = header.try_str_view().unwrap_err();
/// assert_eq!(error.field, "description");
/// assert_eq!(error.source.valid_up_to(), 1);
/// # Ok::<(), biorill_fastx::error::HeaderError>(())
/// ```
#[derive(Debug, Error)]
#[error("FASTQ {field}: {source}")]
pub struct FieldUtf8Error {
    /// The name of the field containing invalid UTF-8.
    pub field: &'static str,
    /// The UTF-8 error, with its byte offset relative to the field.
    pub source: Utf8Error,
}

/// A FASTQ field could not be converted to an owned string.
///
/// ```
/// use biorill_fastx::Header;
///
/// let header = Header::from_components(b"r1".to_vec(), vec![255])?;
/// let error = header.try_into_string_header().unwrap_err();
/// assert_eq!(error.field, "description");
/// assert_eq!(error.source.into_inner(), vec![255]);
/// # Ok::<(), biorill_fastx::error::HeaderError>(())
/// ```
pub struct FieldFromUtf8Error<T> {
    /// The name of the field containing invalid UTF-8.
    pub field: &'static str,
    /// The UTF-8 error and the field's original storage.
    pub source: FromUtf8Error<T>,
}

impl<T: StringBytes> fmt::Debug for FieldFromUtf8Error<T> {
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

impl<T: StringBytes> std::error::Error for FieldFromUtf8Error<T> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        // The field may borrow local data. The UTF-8 failure itself is always 'static.
        std::error::Error::source(&self.source)
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error;

    use stringbytes::{StringBytes, Utf8Error};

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
