use thiserror::Error;

use super::field_name;

/// A Kraken output record violates a formatting rule.
/// Byte offsets are relative to the field containing the error.
///
/// ```
/// use biorill_kraken::output::error::{FormatError, KrakenOutputError};
/// use biorill_kraken::output::KrakenOutputReader;
///
/// let mut reader = KrakenOutputReader::new(b"U\tr\t0\t10\t0:0\r".as_slice());
/// let entry = reader.borrowed_entry()?.unwrap();
/// assert_eq!(
///     entry.check_format(),
///     Err(KrakenOutputError::Format(FormatError::TrailingCarriageReturn {
///         field: "hitlist",
///         index: 3,
///     }))
/// );
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, PartialEq, Eq, Error)]
pub enum FormatError {
    /// The last byte of the record's final column is a carriage return (`\r`).
    #[error("The {} field ends with a carriage return at byte offset {index}.", field_name(.field))]
    TrailingCarriageReturn {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the carriage return in the field.
        index: usize,
    },
}
