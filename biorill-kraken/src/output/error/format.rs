use thiserror::Error;

use super::field_name;

/// A Kraken output record violates a formatting rule.
/// Byte offsets are relative to the field containing the error.
///
/// ```
/// use biorill_kraken::output::error::{FormatError, KrakenOutputError};
/// use biorill_kraken::output::{Hits, KrakenOutputFields, ReadLength, Status, TaxonLabel};
/// use biorill_kraken::Taxid;
///
/// let fields = KrakenOutputFields::new(
///     Status::Classified,
///     "read\t1",
///     TaxonLabel::from_taxid(Taxid::new(2)),
///     Hits::Raw(ReadLength::Single(50), "0:0"),
/// );
/// assert_eq!(
///     fields.check_format(),
///     Err(KrakenOutputError::Format(FormatError::UnexpectedTab {
///         field: "seqid",
///         index: 4,
///     }))
/// );
/// ```
#[derive(Debug, PartialEq, Eq, Error)]
pub enum FormatError {
    /// The field contains a tab (`\t`), which separates columns in Kraken output.
    #[error("The {} field contains a tab at byte offset {index}.", field_name(.field))]
    UnexpectedTab {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the tab in the field.
        index: usize,
    },
    /// The field contains a line feed (`\n`).
    #[error("The {} field contains a line feed at byte offset {index}.", field_name(.field))]
    UnexpectedLineFeed {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the line feed in the field.
        index: usize,
    },
    /// The last byte of the record's final column is a carriage return (`\r`).
    #[error("The {} field ends with a carriage return at byte offset {index}.", field_name(.field))]
    TrailingCarriageReturn {
        /// The field containing the rejected byte.
        field: &'static str,
        /// Zero-based byte offset of the carriage return in the field.
        index: usize,
    },
}
