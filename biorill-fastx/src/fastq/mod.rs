//! Read, edit, and write four-line FASTQ records.
//!
//! Each record has four lines. The header follows `@` on the first line.
//! [`seq`](FastqRecord::seq) (sequence) holds the second line,
//! [`sep`](FastqRecord::sep) (separator) holds the text after `+` on the third,
//! and [`qual`](FastqRecord::qual) (quality) holds one score character per
//! sequence byte on the fourth. A bare `+` gives an empty `sep`.
//!
//! [`FastqReader`] accepts LF and CRLF, skips whitespace-only lines between
//! records, and checks the four-line structure and the two field lengths.
//! To check the sequence against the IUPAC nucleotide alphabet, call
//! [`FastqRecord::check_sequence`]. To check that quality scores are printable
//! Phred+33 characters (`!` through `~`), call [`FastqRecord::check_quality`].
//!
//! Use [`FastqReader::slice_record`] to borrow a record, or
//! [`FastqReader::vec_record`] to copy it into an independent record.
//! Both methods retain the original line endings and header whitespace.
//! [`FastqRecord`] stores the complete record, including its `@` and `+` markers.
//! It can also be constructed from [`FastqField`] or [`FastqParts`], copying and
//! encoding the fields into a new buffer with LF endings.
//!
//! [`FastqRecord::field`] borrows the fields into an editable value; replacing
//! fields in that value does not modify the source record. [`FastqField`] can
//! also be built with [`FastqField::new`]. Construction and edits keep
//! the supplied bytes. Call [`FastqField::check_format`] to check that the
//! fields fit on four lines and the sequence and quality have equal byte lengths.
//! To check only one field's line structure, use [`FastqField::check_header`],
//! [`FastqField::check_seq`], [`FastqField::check_sep`], or [`FastqField::check_qual`].
//! Both record types support storage implementing [`stringbytes::StringBytes`].
//! Enable `simdutf8` to use SIMD when validating UTF-8 during text conversions
//! on supported CPUs.
//! [`FastqReader::slice_field`] borrows fields directly; [`FastqReader::vec_field`]
//! copies them into independent byte vectors.
//!
//! [`FastqRecord::write`] and [`FastqField::write`] write FASTQ with LF endings
//! and preserve the complete header. Use [`FastqField::as_parts`] to borrow the
//! sequence ID and description separately. [`FastqParts::write`] adds one space before a nonempty description.
//! Use `encode_into_vec` to append FASTQ to a vector. The optional `bytes` feature
//! adds `encode_into_buf`.
//!
//! ```
//! use biorill_fastx::fastq::FastqReader;
//!
//! let input = b"@read1 UMI:AC\r\nAC\r\n+\r\nII\r\n";
//! let mut reader = FastqReader::new(input.as_slice());
//! let record = reader.vec_record()?.unwrap();
//! let (seqid, description) = record.header_components();
//! assert_eq!(seqid, b"read1");
//! assert_eq!(description, b"UMI:AC".as_slice());
//! assert_eq!(record.seq(), b"AC");
//! assert_eq!(record.sep(), b"");
//! assert_eq!(record.qual(), b"II");
//! let mut encoded = Vec::new();
//! record.encode_into_vec(&mut encoded);
//! assert_eq!(encoded, b"@read1 UMI:AC\nAC\n+\nII\n");
//! assert_eq!(record.into_parts().0, input);
//! assert!(reader.vec_record()?.is_none());
//! # Ok::<(), biorill_fastx::error::FastqReadError>(())
//! ```

mod domain;
mod reader;

pub use self::domain::{FastqField, FastqParts, FastqRecord, RecordLayout};
pub use self::reader::FastqReader;
