//! Read, edit, and write FASTA records.
//!
//! [`FastaReader`] accepts wrapped nucleotide and protein sequences.
//! Use [`FastaSequence::lines`] to borrow and validate individual sequence lines
//! or [`FastaReader::vec_field`] to join it into an editable byte vector.
//! [`FastaRecord::write`] and [`FastaField::write`] preserve sequence wrapping.

mod domain;
pub mod error;
mod reader;

pub use self::domain::{FastaField, FastaParts, FastaRecord, FastaSequence};
pub use self::reader::FastaReader;
