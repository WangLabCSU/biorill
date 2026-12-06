//! Read [standard Kraken output] one read or read pair at a time.
//!
//! [`KrakenOutputRecord`] retains the original line. [`KrakenOutputFields`] stores
//! the parsed classification. Both expose a [`Status`], sequence ID, decimal
//! taxonomy ID, optional taxon name, [`ReadLength`], and the raw hit list.
//! Call [`KrakenOutputRecord::parse_hits`] when you need k-mer mappings.
//!
//! Use [`KrakenOutputReader::borrowed_record`] or [`KrakenOutputReader::borrowed_fields`]
//! to borrow from the reader. Use [`KrakenOutputReader::owned_record`] or
//! [`KrakenOutputReader::owned_fields`] to retain the data across reads.
//!
//! [standard Kraken output]: https://github.com/DerrickWood/kraken2/wiki/Manual#standard-kraken-output-format
//!
//! # Examples
//!
//! Count classified records across the entire input.
//!
//! ```
//! use biorill_kraken_output::KrakenOutputReader;
//!
//! let input = b"U\tread1\t0\t50\t0:16\nC\tread2\tBacteria (taxid 2)\t150\t2:116\n";
//! let mut reader = KrakenOutputReader::new(input.as_slice());
//! let mut classified = 0;
//! while let Some(record) = reader.borrowed_record()? {
//!     if record.is_classified() {
//!         classified += 1;
//!     }
//! }
//! assert_eq!(classified, 1);
//! # Ok::<(), biorill_kraken_output::error::KrakenOutputReadError>(())
//! ```
#![deny(unnameable_types, unreachable_pub)]

mod domain;
pub mod error;
mod reader;

pub use self::domain::{
    Ends, KrakenOutputFields, KrakenOutputRecord, Lca, Lcas, Mapping, ReadEvidence, ReadHits,
    ReadLength, Status,
};
pub use self::reader::KrakenOutputReader;
