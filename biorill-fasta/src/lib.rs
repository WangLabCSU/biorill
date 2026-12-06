//! Read, edit, and write FASTA records. Sequences can span several lines.
//!
//! - [`FastaRecord`] keeps the complete record in one buffer, including the
//!   leading `>`, header spacing, and sequence line endings. Use
//!   [`seq_lines()`](FastaRecord::seq_lines) to read the sequence a line at a time.
//! - [`FastaFields`] holds an editable header and sequence. Use it to replace
//!   the sequence or the whole header. The sequence keeps its original wrapping.
//! - [`FastaParts`] holds the sequence ID, description, and sequence separately.
//!   Use it to rename a sequence while keeping its description. On output, a
//!   nonempty description follows the ID with one space. A header such as
//!   `b"r "` splits into ID `b"r"` and an empty description and writes back as `b"r"`.
//!
//! All three forms support storage implementing [`stringbytes::StringBytes`].
//!
//! `FastaFields` and `FastaParts` can both hold invalid FASTA data.
//! To check the current values before writing, call
//! [`FastaFields::check_format`] or [`FastaParts::check_format`].
//!
//! [`FastaReader::borrowed_record`] and [`FastaReader::borrowed_fields`] borrow from
//! the reader. To keep the result after the next read, use [`FastaReader::owned_record`]
//! or [`FastaReader::owned_fields`]. Use [`FastaRecord::parts`] or [`FastaFields::parts`]
//! to edit the sequence ID or description separately.
//! [`write()`](FastaFields::write) and the encoding methods on all three forms
//! end the header and each sequence line with LF, preserving empty lines and
//! wrapping. When formatting text fields or parts with `Display`, the sequence
//! is printed as supplied and followed by a newline.
//!
//! # Examples
//!
//! Count the bases across records, including sequences that span several lines.
//!
//! ```
//! use biorill_fasta::FastaReader;
//!
//! let input = b">r1\nAC\nG\n>r2\nTT\n";
//! let mut reader = FastaReader::new(input.as_slice());
//! let mut bases = 0;
//! while let Some(record) = reader.borrowed_record()? {
//!     for line in record.seq_lines() {
//!         bases += line.len();
//!     }
//! }
//! assert_eq!(bases, 5);
//! # Ok::<(), biorill_fasta::error::FastaReadError>(())
//! ```
//!
//! Replace the sequence ID and write the record with its original description and wrapping.
//!
//! ```
//! use biorill_fasta::FastaReader;
//!
//! let mut reader = FastaReader::new(b">r1 sample\r\nAC\r\nGU\n".as_slice());
//! let record = reader.borrowed_record()?.unwrap();
//! let mut parts = record.parts();
//! parts.seqid = b"r2";
//!
//! let mut output = Vec::new();
//! parts.write(&mut output)?;
//! assert_eq!(output, b">r2 sample\nAC\nGU\n");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Format checks
//!
//! FASTA accepts both protein and nucleotide sequences. Call
//! [`check_sequence()`](FastaRecord::check_sequence) when you require IUPAC nucleotides.
//!
//! [`FastaReader`] recognizes `>` at the start of a line as a new header and
//! accepts LF and CRLF line endings. With ordinary FASTA input you can use
//! the record directly. For performance, the reader skips checking for a stray
//! `\r` at the end of the header text or the complete sequence body. If a file
//! ends with `b"AC\r"`, the `\r` belongs to the sequence. Call
//! [`FastaRecord::check_format`] if you need to reject it.
//!
//! [`FastaRecord::try_from_fields`] and [`FastaRecord::try_from_parts`] check
//! the supplied values before encoding them. On success, the record passes
//! [`FastaRecord::check_format`].
//!
//! ```
//! use biorill_fasta::{FastaFields, FastaRecord};
//!
//! let mut fields = FastaFields::new("r1", "AC\n>GT");
//! assert!(fields.check_format().is_err()); // A line starting with '>' opens another record.
//!
//! fields.seq = "AC\nGT";
//! let record = FastaRecord::try_from_fields(fields)?;
//! record.check_format()?;
//! # Ok::<(), biorill_fasta::error::FastaError>(())
//! ```
//!
//! [`FastaRecord::fields`] and [`FastaRecord::parts`] borrow the field bytes
//! without validating them. Both retain a trailing `\r` in the sequence body,
//! so either view can fail its own format check before any edits.
//!
//! # Cargo features
//!
//! - `bytes` adds `bytes_mut_record()` to [`FastaReader`], supports `Bytes` and `BytesMut`
//!   storage, and enables encoding into a `BufMut`.
//! - `simdutf8` enables SIMD-accelerated UTF-8 checks during text conversions.
//! - `nightly` uses `Read::read_buf` on nightly Rust. Reading owned `BytesMut` records
//!   can be faster when the input source can fill fresh buffer space directly.
//!   Borrowed and `Vec` reads normally reuse their buffer, even for large records.
//!   Start with the default features for those reads and benchmark your own input
//!   before enabling `nightly` for performance.

#![deny(unnameable_types, unreachable_pub)]

mod domain;
pub mod error;
mod reader;
mod utils;

pub use self::domain::{FastaFields, FastaParts, FastaRecord, FastaSequence, RecordLayout};
pub use self::reader::FastaReader;
