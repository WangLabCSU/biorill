//! Read, edit, validate, and write [standard Kraken output] one read or read pair at a time.
//!
//! - [`KrakenOutputEntry`] keeps the complete line in a single buffer, including its original
//!   line ending. Read one with [`KrakenOutputReader::borrowed_entry`],
//!   [`KrakenOutputReader::owned_entry`], or [`KrakenOutputReader::bytes_mut_entry`], and
//!   parse structured columns on demand with [`KrakenOutputEntry::parse_status`],
//!   [`KrakenOutputEntry::parse_taxon`], [`KrakenOutputEntry::parse_lengths`],
//!   [`KrakenOutputEntry::hits`] (zero-allocation streaming via [`RawHits`]), or
//!   [`KrakenOutputEntry::parse_hits`] (owned decoded [`Hits`]).
//! - [`KrakenOutputFields`] stores lightweight columns (`status`, `taxon` ID, and read length(s)
//!   inside [`Hits`]) directly as typed values while parameterizing only the text payloads
//!   (`seqid`, optional `--use-names` taxon name, and unparsed hits in [`Hits::Raw`]) over
//!   storage `T`. Convert from an entry with [`KrakenOutputEntry::try_fields`] or
//!   [`KrakenOutputFields::try_from_entry`] without decoding the hit list, or construct directly
//!   from typed values with [`KrakenOutputFields::new`].
//!
//! [standard Kraken output]: https://github.com/DerrickWood/kraken2/wiki/Manual#standard-kraken-output-format
//!
//! # Examples
//!
//! Stream k-mer runs without allocating to count hits supporting a target taxon.
//!
//! ```
//! use biorill_kraken::output::{KrakenOutputReader, Mapping, RawHits};
//! use biorill_kraken::Taxid;
//!
//! let input = b"U\tread1\t0\t50\t0:16\nC\tread2\tBacteria (taxid 2)\t150\t2:100 A:16\n";
//! let mut reader = KrakenOutputReader::new(input.as_slice());
//! let target = Taxid::new(2);
//! let mut kmers = 0;
//! while let Some(entry) = reader.borrowed_entry()? {
//!     if let RawHits::Single(_, read) = entry.hits()? {
//!         for run in read.lcas() {
//!             let run = run?;
//!             if run.mapping() == Mapping::Taxon(target) {
//!                 kmers += run.kmer_count();
//!             }
//!         }
//!     }
//! }
//! assert_eq!(kmers, 100);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Edit the sequence ID or reclassify a read with copy-on-write storage while keeping the
//! hit list borrowed and unparsed.
//!
//! ```
//! use biorill_kraken::output::{KrakenOutputReader, Status, TaxonLabel};
//! use biorill_kraken::Taxid;
//!
//! let mut reader = KrakenOutputReader::new(
//!     b"C\tr1\tBacteria (taxid 2)\t98|94\t2:64 |:| 0:10\n".as_slice(),
//! );
//! let entry = reader.borrowed_entry()?.unwrap();
//! let mut fields = entry.try_fields()?.into_cow_fields();
//! fields.seqid.to_mut().extend_from_slice(b"/1");
//! fields.status = Status::Unclassified;
//! fields.taxon = TaxonLabel::from_taxid(Taxid::UNCLASSIFIED);
//!
//! let mut output = Vec::new();
//! fields.write(&mut output)?;
//! assert_eq!(output, b"U\tr1/1\t0\t98|94\t2:64 |:| 0:10\n");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod domain;
pub mod error;
mod reader;

pub use self::domain::{
    Hits, KrakenOutputEntry, KrakenOutputFields, Lca, LcaIter, LcaList, Mapping, RawHits,
    RawLcaList, ReadLength, RecordLayout, Status, TaxonLabel,
};
pub use self::reader::KrakenOutputReader;
