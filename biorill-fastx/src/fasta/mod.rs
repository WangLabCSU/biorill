//! Read, edit, and write FASTA records.
//!
//! [`FastaReader`] accepts wrapped nucleotide and protein sequences.
//! A [`FastaRecord`] holds the complete record. Its [`field()`](FastaRecord::field)
//! borrows the full title and sequence body. [`parts()`](FastaRecord::parts) splits
//! the title into a sequence ID and description. Both keep the original wrapping.
//! Iterate over [`FastaRecord::sequence`] to borrow the contents of individual lines.
//! [`FastaReader::vec_field`] joins the sequence lines into one owned vector.
//!
//! Constructing or editing a [`FastaField`] or [`FastaParts`] takes the supplied
//! bytes as they are. Call `check_format()` to check record boundaries and field endings, and
//! `check_sequence()` when you require IUPAC nucleotides.
//!
//! ```
//! use biorill_fastx::fasta::FastaReader;
//!
//! let mut reader = FastaReader::new(b">r1 sample\r\nAC\r\nGU\n".as_slice());
//! let record = reader.slice_record()?.unwrap();
//! let mut parts = record.parts();
//! parts.set_seqid(b"r2");
//! parts.check_format()?;
//! assert_eq!(parts.sequence, b"AC\r\nGU\n");
//! let mut lines = parts.sequence();
//! assert_eq!(lines.next().unwrap(), b"AC");
//! assert_eq!(lines.next().unwrap(), b"GU");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod domain;
mod reader;

pub use self::domain::{FastaField, FastaParts, FastaRecord, FastaSequence};
pub use self::reader::FastaReader;
