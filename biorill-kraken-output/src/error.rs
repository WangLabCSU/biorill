//! Errors returned when reading Kraken output or converting its columns to text.

use std::fmt;
use std::io;

use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};
use thiserror::Error;

/// Reading or parsing a line of Kraken classification output failed.
#[derive(Debug, Error)]
pub enum KrakenOutputReadError {
    /// The input source returned an error.
    #[error("Could not read Kraken output line {line}. {source}")]
    Read {
        /// One-based line number.
        line: usize,
        /// The underlying I/O error.
        source: io::Error,
    },
    /// The read lengths and mate separators disagree.
    #[error("Invalid Kraken hit list on line {line}. {source}")]
    Hits {
        /// One-based line number.
        line: usize,
        /// The reason the hit list could not be split by mate.
        source: HitListError,
    },
    /// A complete line could not be parsed.
    #[error("Invalid Kraken output on line {line}. {source}")]
    Parse {
        /// One-based line number.
        line: usize,
        /// The reason the record was rejected.
        source: KrakenOutputParseError,
    },
}

/// A line does not have the structure of a Kraken classification record.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum KrakenOutputParseError {
    /// The record has missing or extra columns.
    #[error("A record must contain five tab-separated fields.")]
    FieldCount,
    /// The classification code is neither `C` nor `U`.
    #[error("The classification code must be C or U.")]
    InvalidStatus,
    /// The taxon column has an invalid taxonomy ID or named taxon.
    #[error("Expected a decimal taxonomy ID or a name followed by (taxid N).")]
    InvalidTaxid,
    /// The classification code and the taxonomy ID disagree.
    #[error(
        "Unclassified reads must have taxonomy ID 0 and classified reads must have a nonzero ID."
    )]
    InconsistentTaxid,
    /// A read length is missing, malformed, or exceeds `u64::MAX`.
    #[error("Expected one unsigned read length or two lengths separated by '|'.")]
    InvalidLength,
}

/// A hit list could not be split into mates or decoded into k-mer runs.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum HitListError {
    /// The hit list contains a mate separator in a single read or more than one in a pair.
    #[error("A mate separator may appear only once and only for paired reads.")]
    UnexpectedMateSeparator,
    /// A paired hit list has no mate separator or pair-wide result.
    #[error("Expected a mate separator between the two hit lists.")]
    MissingMateSeparator,
    /// A token is not a mapping followed by a decimal count that fits in a u64.
    #[error("Invalid k-mer mapping at byte offset {offset}.")]
    InvalidLca {
        /// Byte offset within the hit list being iterated.
        offset: usize,
    },
}

/// A column could not be borrowed as UTF-8 text.
#[derive(Debug, Error)]
#[error("The {field} column contains invalid UTF-8 at byte offset {}.", .source.valid_up_to())]
pub struct FieldUtf8Error {
    /// Name of the first invalid column.
    pub field: &'static str,
    /// UTF-8 error relative to the start of the column.
    pub source: Utf8Error,
}

/// A column could not be converted to an owned UTF-8 string.
pub struct FieldFromUtf8Error<T> {
    /// Name of the first invalid column.
    pub field: &'static str,
    /// UTF-8 error and the original column storage.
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
        FieldUtf8Error {
            field: self.field,
            source: self.source.utf8_error(),
        }
        .fmt(f)
    }
}

impl<T: StringBytes> std::error::Error for FieldFromUtf8Error<T> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        self.source.source()
    }
}
