//! Errors returned when reading or validating FASTA records.

use std::ascii::escape_default;

use thiserror::Error;

mod read;

pub use self::read::{FastaParseError, FastaReadError};

use super::FormatError;

/// A FASTA record failed a format or sequence check.
///
/// ```
/// use biorill_fastx::error::FastaError;
/// use biorill_fastx::fasta::FastaField;
///
/// fn validate(field: &FastaField<&str>) -> Result<(), FastaError> {
///     field.check_format()?;
///     field.check_sequence()
/// }
///
/// let field = FastaField::new("read", "AC\r\nG*");
/// assert_eq!(validate(&field), Err(FastaError::Sequence { index: 5, byte: b'*' }));
/// ```
#[derive(Debug, PartialEq, Eq, Error)]
pub enum FastaError {
    /// The record violates a FASTA format rule.
    #[error("invalid FASTA: {0}")]
    Format(#[from] FormatError),
    /// A sequence byte falls outside the allowed alphabet.
    #[error("FASTA sequence: b'{}' at byte offset {index} is outside the allowed alphabet", escape_default(*.byte))]
    Sequence {
        /// Zero-based offset in the stored sequence, including line endings.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
}
