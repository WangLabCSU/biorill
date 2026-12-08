//! Read, edit, and write FASTA records. Sequences can span several lines.
//!
//! - [`FastaEntry`] keeps the complete record in one buffer, including the
//!   leading `>`, header spacing, and sequence line endings. Use
//!   [`seq_lines()`](FastaEntry::seq_lines) to read the sequence a line at a time.
//! - [`FastaFields`] holds an editable header and sequence. Use it to replace
//!   the sequence or the whole header. The sequence keeps its original wrapping.
//! - [`FastaParts`] holds the sequence ID, description, and sequence separately.
//!   Use it to rename a sequence while keeping its description. On output, a
//!   nonempty description follows the ID with one space. A header such as
//!   `b"r "` splits into ID `b"r"` and an empty description and writes back as `b"r"`.
//!
//! All three forms support storage implementing [`stringbytes::AsBytes`].
//!
//! `FastaFields` and `FastaParts` can both hold invalid FASTA data.
//! To check the current values before writing, call
//! [`FastaFields::check_format`] or [`FastaParts::check_format`].
//!
//! [`FastaReader::borrowed_entry`], [`FastaReader::borrowed_fields`], and
//! [`FastaReader::borrowed_parts`] borrow from the reader. Their `owned_*`
//! counterparts return vectors that can outlive it. [`FastaReader::bytes_mut_entry`]
//! takes the completed entry as an owned [`bytes::BytesMut`] without copying its bytes.
//! Use [`FastaEntry::parts`] or [`FastaParts::from_fields`] to split the header.
//! [`write()`](FastaFields::write) and the encoding methods on all three forms
//! end the header and each sequence line with LF, preserving empty lines and
//! wrapping. When formatting text fields or parts with `Display`, the sequence
//! is printed as supplied and followed by a newline.
//!
//! Use [`FastaFields::try_str_fields`] to borrow byte fields as UTF-8.
//! For text storage such as `String` or `Arc<String>`, [`FastaFields::as_str_fields`]
//! borrows the text directly.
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
//! while let Some(record) = reader.borrowed_entry()? {
//!     for line in record.seq_lines() {
//!         bases += line.len();
//!     }
//! }
//! assert_eq!(bases, 5);
//! # Ok::<(), biorill_fasta::error::FastaReadError>(())
//! ```
//!
//! Append a suffix to the ID while keeping the other fields borrowed. Calling
//! [`Cow::to_mut`](std::borrow::Cow::to_mut) copies only the ID here.
//!
//! ```
//! use std::borrow::Cow;
//! use biorill_fasta::FastaReader;
//!
//! let mut reader = FastaReader::new(b">r1 sample\r\nAC\r\nGU\n".as_slice());
//! let mut parts = reader.borrowed_parts()?.unwrap().into_cow_parts();
//! parts.seqid.to_mut().extend_from_slice(b"/1");
//! assert!(matches!(parts.seq, Cow::Borrowed(_)));
//!
//! let mut output = Vec::new();
//! parts.write(&mut output)?;
//! assert_eq!(output, b">r1/1 sample\nAC\nGU\n");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Validation
//!
//! FASTA accepts both protein and nucleotide sequences. Use
//! [`check_format()`](FastaEntry::check_format) for structural checks or
//! [`check_sequence()`](FastaEntry::check_sequence) to require IUPAC nucleotides.
//! [`check()`](FastaEntry::check) runs both, in that order.
//!
//! [`FastaReader`] recognizes `>` at the start of a line as a new header and
//! accepts LF and CRLF line endings. With ordinary FASTA input you can use
//! the record directly. For performance, the reader skips checking for a stray
//! `\r` at the end of the header text or the complete sequence body. If a file
//! ends with `b"AC\r"`, the `\r` belongs to the sequence. Call
//! [`FastaEntry::check_format`] if you need to reject it.
//!
//! ```
//! use biorill_fasta::FastaFields;
//!
//! let mut fields = FastaFields::new("r1", "AC\n>GT");
//! assert!(fields.check_format().is_err()); // A line starting with '>' opens another record.
//!
//! fields.seq = "AC\nGT";
//! fields.check()?;
//! # Ok::<(), biorill_fasta::error::FastaError>(())
//! ```
//!
//! [`FastaEntry::fields`] and [`FastaEntry::parts`] borrow the field bytes
//! without validating them. Both retain a trailing `\r` in the sequence body,
//! so either view can fail its own format check before any edits.
//!
//! # Cargo features
//!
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

pub use self::domain::{FastaEntry, FastaFields, FastaParts, FastaSequence, RecordLayout};
pub use self::reader::FastaReader;
