//! Read, edit, validate, and write [standard Kraken output] one read or read pair at a time.
//!
//! - [`KrakenOutputEntry`] keeps the complete line in a single buffer, including its original
//!   line ending. Read one with [`KrakenOutputReader::borrowed_entry`],
//!   [`KrakenOutputReader::owned_entry`], or [`KrakenOutputReader::bytes_mut_entry`].
//! - [`KrakenOutputFields`] holds all five columns (`status`, `seqid`, `taxon`, `length`,
//!   `hitlist`) as individually editable storage. Read directly with
//!   [`KrakenOutputReader::borrowed_fields`] or [`KrakenOutputReader::owned_fields`], or split
//!   an entry with [`KrakenOutputEntry::fields`] or `KrakenOutputFields::from(entry)` without
//!   parsing complex columns. Build records directly from typed values with
//!   [`KrakenOutputFields::from_typed`] or [`KrakenOutputEntry::from_typed`].
//!
//! Parse structured columns on demand with [`KrakenOutputEntry::parse_status`],
//! [`KrakenOutputEntry::parse_taxon`], [`KrakenOutputEntry::parse_lengths`], and
//! [`KrakenOutputEntry::parse_hits`] (available identically on [`KrakenOutputFields`]).
//!
//! [standard Kraken output]: https://github.com/DerrickWood/kraken2/wiki/Manual#standard-kraken-output-format
//!
//! # Examples
//!
//! Count classified records across the entire input without parsing hit lists.
//!
//! ```
//! use biorill_kraken_output::{KrakenOutputReader, Status};
//!
//! let input = b"U\tread1\t0\t50\t0:16\nC\tread2\tBacteria (taxid 2)\t150\t2:116\n";
//! let mut reader = KrakenOutputReader::new(input.as_slice());
//! let mut classified = 0;
//! while let Some(entry) = reader.borrowed_entry()? {
//!     if entry.parse_status()? == Status::Classified {
//!         classified += 1;
//!     }
//! }
//! assert_eq!(classified, 1);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Edit the sequence ID or reclassify a read with copy-on-write storage while keeping the
//! hit list borrowed and unparsed.
//!
//! ```
//! use biorill_kraken_output::{KrakenOutputReader, Status, TaxonLabel};
//!
//! let mut reader = KrakenOutputReader::new(
//!     b"C\tr1\tBacteria (taxid 2)\t98|94\t2:64 |:| 0:10\n".as_slice(),
//! );
//! let mut fields = reader.borrowed_fields()?.unwrap().into_cow_fields();
//! fields.seqid.to_mut().extend_from_slice(b"/1");
//! fields.set_status(Status::Unclassified);
//! fields.set_taxon(&TaxonLabel::<&[u8]>::from_taxid(0));
//!
//! let mut output = Vec::new();
//! fields.write(&mut output)?;
//! assert_eq!(output, b"U\tr1/1\t0\t98|94\t2:64 |:| 0:10\n");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Cargo features
//!
//! - `simdutf8` enables SIMD-accelerated UTF-8 checks during text conversions.
//! - `nightly` uses `Read::read_buf` on nightly Rust.
#![deny(unnameable_types, unreachable_pub)]

mod domain;
pub mod error;
mod reader;

pub use self::domain::{
    FragmentHits, KrakenOutputEntry, KrakenOutputFields, Lca, LcaList, Mapping, ReadHits,
    ReadLength, RecordLayout, Status, TaxonLabel,
};
pub use self::reader::KrakenOutputReader;
