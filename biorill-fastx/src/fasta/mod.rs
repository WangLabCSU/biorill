//! Read, edit, and write FASTA records.
//!
//! [`FastaReader`] accepts wrapped nucleotide and protein sequences.
//! A [`FastaRecord`] holds the complete record. Its [`field()`](FastaRecord::field)
//! borrows the full title and sequence body. [`parts()`](FastaRecord::parts) splits
//! the title into a sequence ID and description. Both keep the original wrapping.
//! Use [`FastaSequence::lines`] to borrow individual lines, or
//! [`FastaSequence::to_unwrapped_vec`] to copy their contents into one vector.
//! [`FastaReader::vec_field`] also joins sequence lines while copying the fields.
//!
//! Constructing or editing a [`FastaField`] or [`FastaParts`] takes the supplied
//! bytes as they are. Call `check_format()` to check the record boundaries and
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
//! assert_eq!(record.sequence().to_unwrapped_vec(), b"ACGU");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod domain;
pub mod error;
mod reader;

pub use self::domain::{FastaField, FastaParts, FastaRecord, FastaSequence};
pub use self::reader::FastaReader;
