//! Errors returned when reading or validating FASTA records.

use std::ascii::escape_default;

use thiserror::Error;

mod format;
mod read;
mod utf8;

pub use self::format::FormatError;
pub use self::read::{FastaParseError, FastaReadError};
pub use self::utf8::{FieldFromUtf8Error, FieldUtf8Error};

/// A FASTA record failed a format or sequence check.
///
/// ```
/// use biorill_fasta::error::FastaError;
/// use biorill_fasta::FastaFields;
///
/// fn validate(fields: &FastaFields<&str>) -> Result<(), FastaError> {
///     fields.check_format()?;
///     fields.check_sequence()
/// }
///
/// let fields = FastaFields::new("read", "AC\r\nG*");
/// assert_eq!(validate(&fields), Err(FastaError::Sequence { index: 5, byte: b'*' }));
/// ```
#[derive(Debug, PartialEq, Eq, Error)]
pub enum FastaError {
    /// The record violates a FASTA format rule.
    #[error("{0}")]
    Format(#[from] FormatError),
    /// A sequence byte is not in the allowed alphabet.
    #[error("The FASTA sequence contains an unexpected '{}' at byte offset {index}.", escape_default(*.byte))]
    Sequence {
        /// Zero-based byte offset in the stored sequence, including line endings.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}

fn field_name(field: &str) -> &str {
    match field {
        "seqid" => "sequence ID",
        "seq" => "sequence",
        name => name,
    }
}

#[cfg(test)]
mod tests {
    use super::FastaError;

    #[test]
    fn sequence_message_escapes_a_non_ascii_byte() {
        let error = FastaError::Sequence {
            index: 4,
            byte: 0xff,
        };
        assert_eq!(
            error.to_string(),
            r"The FASTA sequence contains an unexpected '\xff' at byte offset 4."
        );
    }
}
