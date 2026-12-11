//! Read, validate, and write [standard Kraken output] one read or read pair at a time.
//!
//! [`KrakenOutputEntry`] keeps the complete line in a single buffer, including its original
//! line ending. Read one with [`KrakenOutputReader::borrowed_entry`],
//! [`KrakenOutputReader::owned_entry`], or [`KrakenOutputReader::bytes_mut_entry`], pass
//! selected records through verbatim with [`KrakenOutputEntry::write`] or
//! [`KrakenOutputEntry::encode_into_vec`], and parse structured columns on demand with
//! [`KrakenOutputEntry::parse_status`], [`KrakenOutputEntry::parse_taxon`],
//! [`KrakenOutputEntry::parse_lengths`], [`KrakenOutputEntry::hits`] (zero-allocation
//! streaming via [`RawHits`]), or [`KrakenOutputEntry::parse_hits`] (owned decoded [`Hits`]).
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
//! Filter records by classification status and pass matching lines through verbatim.
//!
//! ```
//! use biorill_kraken::output::{KrakenOutputReader, Status};
//!
//! let input = b"U\tr1\t0\t50\t0:16\nC\tr2\tBacteria (taxid 2)\t98|94\t2:64 |:| 0:10\n";
//! let mut reader = KrakenOutputReader::new(input.as_slice());
//! let mut output = Vec::new();
//! while let Some(entry) = reader.borrowed_entry()? {
//!     if entry.parse_status()? == Status::Classified {
//!         entry.write(&mut output)?;
//!     }
//! }
//! assert_eq!(output, b"C\tr2\tBacteria (taxid 2)\t98|94\t2:64 |:| 0:10\n");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod domain;
pub mod error;
mod reader;

pub use self::domain::{
    Hits, KrakenOutputEntry, Lca, LcaIter, LcaList, Mapping, RawHits, RawLcaList, ReadLength,
    RecordLayout, Status, TaxonLabel,
};
pub use self::reader::KrakenOutputReader;
