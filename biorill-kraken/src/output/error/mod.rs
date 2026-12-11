//! Errors returned when reading Kraken output or validating and interpreting its fields.

use thiserror::Error;

mod format;
mod read;
mod utf8;

pub use self::format::FormatError;
pub use self::read::{KrakenOutputParseError, KrakenOutputReadError};
pub use self::utf8::{FieldFromUtf8Error, FieldUtf8Error};

use super::Status;
use crate::{EmptyTermError, Taxid, TaxidParseError};

/// A Kraken output record failed a formatting, field parsing, or consistency check.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum KrakenOutputError {
    /// A field violates Kraken output TSV framing.
    #[error("{0}")]
    Format(#[from] FormatError),
    /// The classification code is neither `C` nor `U`.
    #[error("The classification code must be C or U.")]
    InvalidStatus,
    /// The taxonomy ID is missing, malformed, or exceeds `u64::MAX`.
    #[error(transparent)]
    InvalidTaxid(#[from] TaxidParseError),
    /// A named taxon column does not end with `(taxid ID)`.
    #[error("Expected 'name (taxid ID)' for a named taxon column.")]
    InvalidTaxon,
    /// A taxon name was supplied with zero bytes.
    #[error("A taxon name must be nonempty when supplied.")]
    EmptyTerm,
    /// A read length is missing, malformed, or exceeds `u64::MAX`.
    #[error("Expected one unsigned read length or two lengths separated by '|'.")]
    InvalidLength,
    /// The hit list could not be split into mates or decoded into k-mer runs.
    #[error(transparent)]
    Hits(#[from] HitListError),
    /// The classification code disagrees with whether the assigned taxonomy ID is zero.
    #[error("Classification status {status} disagrees with taxonomy ID {taxid}.")]
    StatusTaxidMismatch {
        /// The record's classification status.
        status: Status,
        /// The assigned taxonomy ID in the taxon column.
        taxid: Taxid,
    },
    /// The quick-mode taxonomy ID in the hit list disagrees with the taxon column.
    #[error("Quick-mode taxonomy ID {quick_taxid} disagrees with taxon column ID {taxon_taxid}.")]
    QuickTaxidMismatch {
        /// The taxonomy ID in the taxon column.
        taxon_taxid: Taxid,
        /// The taxonomy ID in the `<taxid>:Q` hit list.
        quick_taxid: Taxid,
    },
}

impl From<EmptyTermError> for KrakenOutputError {
    #[inline]
    fn from(_: EmptyTermError) -> Self {
        Self::EmptyTerm
    }
}

/// A hit list could not be split into mates or decoded into k-mer runs.
#[derive(Clone, Copy, Debug, Error, PartialEq, Eq)]
pub enum HitListError {
    /// The hit list contains a mate separator in a single read or more than one in a pair.
    #[error("A mate separator may appear only once and only for paired reads.")]
    UnexpectedMateSeparator,
    /// A paired hit list has no mate separator or pair-wide result.
    #[error("Expected a mate separator between the two hit lists.")]
    MissingMateSeparator,
    /// A token is not a mapping followed by a positive decimal count that fits in a u64.
    #[error("Invalid k-mer mapping at byte offset {offset}.")]
    InvalidLca {
        /// Zero-based byte offset of the invalid run within the hit list column
        /// (or within the slice when parsing a single read's hit list directly).
        offset: usize,
    },
}

fn field_name(field: &str) -> &str {
    match field {
        "seqid" => "sequence ID",
        "term" => "taxon name",
        "hitlist" => "hit list",
        name => name,
    }
}
