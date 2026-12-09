use std::io;

use thiserror::Error;

/// Kraken output could not be read, or an input record could not be parsed.
#[derive(Debug, Error)]
pub enum KrakenOutputReadError {
    /// The underlying input failed.
    #[error("An I/O error occurred while reading the Kraken output.\n{source}")]
    Read {
        /// The underlying I/O error.
        #[from]
        source: io::Error,
    },
    /// A record has missing or extra columns.
    #[error("{source}")]
    Parse {
        /// The rejected record and its position.
        #[from]
        source: KrakenOutputParseError,
    },
    /// Consuming this record or blank line would exceed the largest byte offset.
    #[error("Reading further would exceed the maximum 64-bit byte offset.")]
    OffsetOverflow,
}

/// A Kraken output record does not contain five tab-separated fields.
///
/// ```
/// use biorill_kraken::output::{error::KrakenOutputReadError, KrakenOutputReader};
///
/// let mut reader = KrakenOutputReader::new(b"\r\nC\tread\t562\r\n".as_slice());
/// let Err(KrakenOutputReadError::Parse { source }) = reader.borrowed_entry() else {
///     panic!("expected a record with missing columns");
/// };
/// assert_eq!(source.offset(), 2);
/// assert_eq!(source.record(), "C\tread\t562");
/// ```
#[derive(Debug, PartialEq, Eq, Error)]
#[error("The Kraken output record at byte offset {offset} must contain five tab-separated fields.\n{record}")]
pub struct KrakenOutputParseError {
    offset: u64,
    record: String,
}

impl KrakenOutputParseError {
    pub(crate) fn new(offset: u64, record: &[u8]) -> Self {
        Self {
            offset,
            record: String::from_utf8_lossy(record).into_owned(),
        }
    }

    /// Returns the zero-based byte offset of the rejected record in the input.
    pub fn offset(&self) -> u64 {
        self.offset
    }

    /// Returns the rejected line without its line ending. Invalid UTF-8 is replaced with U+FFFD.
    pub fn record(&self) -> &str {
        &self.record
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error as _;

    use super::{KrakenOutputParseError, KrakenOutputReadError};

    #[test]
    fn read_error_exposes_the_rejected_record_as_its_source() {
        let error = KrakenOutputReadError::from(KrakenOutputParseError::new(7, b"bad"));
        assert!(error.source().unwrap().is::<KrakenOutputParseError>());
        assert_eq!(
            error.to_string(),
            "The Kraken output record at byte offset 7 must contain five tab-separated fields.\nbad"
        );
    }
}
