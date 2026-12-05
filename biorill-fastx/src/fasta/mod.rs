//! Read, edit, and write FASTA records.
//!
//! [`FastaReader`] accepts wrapped nucleotide and protein sequences.
//! A [`FastaRecord`] holds the complete record. Its [`field()`](FastaRecord::field)
//! borrows the full title and sequence body. [`parts()`](FastaRecord::parts) splits
//! the title into a sequence ID and description. Both keep the original wrapping.
//! Use [`FastaRecord::seq_lines`] to borrow one sequence line at a time.
//! [`FastaReader::vec_field`] copies the header and sequence, keeping their original contents.
//! Writing appends LF after the header and each sequence line. For example,
//! a sequence field containing `b"AC\r\nGT\n"` is written as `b"AC\nGT\n"`.
//!
//! Constructing or editing a [`FastaField`] or [`FastaParts`] takes the supplied
//! bytes as they are. [`FastaField::check_format`] checks the header and sequence
//! fields. Use [`FastaField::check_seq`] to check the sequence field for a line
//! starting with `>` or a trailing carriage return. Call [`FastaField::check_sequence`]
//! when you require IUPAC nucleotides. [`FastaRecord::try_from_field`] and
//! [`FastaRecord::try_from_parts`] check the format before building a record.
//!
//! ```
//! use biorill_fastx::fasta::FastaReader;
//!
//! let mut reader = FastaReader::new(b">r1 sample\r\nAC\r\nGU\n".as_slice());
//! let record = reader.slice_record()?.unwrap();
//! let mut parts = record.parts();
//! parts.seqid = b"r2";
//! assert_eq!(parts.seq, b"AC\r\nGU\n");
//! let edited = biorill_fastx::fasta::FastaRecord::try_from_parts(parts)?;
//! assert_eq!(edited.header(), b"r2 sample");
//! let mut lines = edited.seq_lines();
//! assert_eq!(lines.next().unwrap(), b"AC");
//! assert_eq!(lines.next().unwrap(), b"GU");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod domain;
mod reader;

pub use self::domain::{FastaField, FastaParts, FastaRecord, FastaSequence, RecordLayout};
pub use self::reader::FastaReader;
