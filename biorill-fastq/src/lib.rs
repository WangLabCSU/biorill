//! Read, edit, and write four-line FASTQ records.
//!
//! - [`FastqRecord`] keeps the complete record in one buffer, including the
//!   `@` and `+` markers, header spacing, and line endings. Every record has
//!   four lines and one quality byte per sequence byte.
//! - [`FastqFields`] holds the header after `@`, `seq` (sequence), `sep`
//!   (text after `+`), and `qual` (quality scores) as four editable fields.
//!   Use it to trim a sequence and its quality scores together. A bare `+`
//!   gives an empty `sep`.
//! - [`FastqParts`] splits the header into a sequence ID and description so you
//!   can edit either one. It keeps the same sequence, separator, and quality
//!   fields. On output, a nonempty description follows the ID with one space.
//!
//! All three forms support storage implementing [`stringbytes::StringBytes`].
//!
//! `FastqFields` and `FastqParts` can both hold invalid FASTQ data.
//! To check the current values before writing, call
//! [`FastqFields::check_format`] or [`FastqParts::check_format`].
//!
//! [`FastqReader::borrowed_record`] and [`FastqReader::borrowed_fields`] borrow from
//! the reader. To keep the result after the next read, use [`FastqReader::owned_record`]
//! or [`FastqReader::owned_fields`]. Call [`FastqRecord::parts`] or [`FastqFields::parts`]
//! when you want to edit the ID or description separately. All three forms can
//! write FASTQ directly with LF endings.
//!
//! # Examples
//!
//! Count the bases across all reads.
//!
//! ```
//! use biorill_fastq::FastqReader;
//!
//! let input = b"@r1\nACG\n+\n123\n@r2\nTT\n+\n45\n";
//! let mut reader = FastqReader::new(input.as_slice());
//! let mut bases = 0;
//! while let Some(record) = reader.borrowed_record()? {
//!     bases += record.seq().len();
//! }
//! assert_eq!(bases, 5);
//! # Ok::<(), biorill_fastq::error::FastqReadError>(())
//! ```
//!
//! Replace a read's ID and write it with its original description and quality scores.
//!
//! ```
//! use biorill_fastq::FastqFields;
//!
//! let fields = FastqFields::new("r1 sample", "AC", "", "12");
//! let mut parts = fields.parts();
//! parts.seqid = b"r2";
//!
//! let mut output = Vec::new();
//! parts.write(&mut output)?;
//! assert_eq!(output, b"@r2 sample\nAC\n+\n12\n");
//! # Ok::<(), std::io::Error>(())
//! ```
//!
//! # Format checks
//!
//! Use [`check_sequence()`](FastqRecord::check_sequence) when you require IUPAC
//! nucleotides, or [`check_quality()`](FastqRecord::check_quality) to check for
//! printable Phred+33 scores (`!` through `~`).
//!
//! [`FastqReader`] checks the four-line structure, the `@` and `+` markers, and
//! the sequence and quality lengths. It skips whitespace-only lines between
//! records. The reader excludes LF and CRLF line endings from the fields, so
//! with ordinary FASTQ input you can use the record directly. For performance,
//! the reader skips checking for a stray `\r` at the end of a field. Call
//! [`FastqRecord::check_format`] if you need to reject it. For example,
//! `b"@r\r\n"` gives the header `b"r"` and passes the check. The header
//! from `b"@r\r\r\n"` retains an extra `\r` and fails the check.
//!
//! When you build a record from editable values, [`FastqRecord::try_from_fields`]
//! and [`FastqRecord::try_from_parts`] run the full format check before encoding.
//! A successful conversion guarantees that the record passes `check_format()`.
//!
//! ```
//! use biorill_fastq::{FastqFields, FastqRecord};
//!
//! let mut fields = FastqFields::new("r1", "ACGT", "", "1234");
//! fields.seq = "AC";
//! assert!(fields.check_format().is_err());
//!
//! fields.qual = "12";
//! let record = FastqRecord::try_from_fields(fields)?;
//! record.check_format()?;
//! # Ok::<(), biorill_fastq::error::FastqError>(())
//! ```
//!
//! [`fields()`](FastqRecord::fields) borrows the full header.
//! [`parts()`](FastqRecord::parts) splits it at the first ASCII space. For
//! example, `b"r "` gives ID `b"r"` and an empty description, which writes
//! back as `b"r"`. Both views borrow the remaining fields as supplied and can
//! fail their own format check before any edits.
//!
//! # Cargo features
//!
//! - `bytes` adds `bytes_mut_record()` to [`FastqReader`], supports `Bytes` and `BytesMut`
//!   storage, and enables encoding into a `BufMut`.
//! - `simdutf8` enables SIMD-accelerated UTF-8 checks during text conversions.
//! - `nightly` uses `Read::read_buf` on nightly Rust. Reading owned `BytesMut` records
//!   can be faster when the input source can fill fresh buffer space directly.
//!   Borrowed and `Vec` reads normally reuse their buffer, even for large records.
//!   Start with the default features for those reads and benchmark your own input
//!   before enabling `nightly` for performance.
//!   On supported 32-bit ARMv7 CPUs it also enables NEON quality checks.

#![deny(unnameable_types, unreachable_pub)]
#![cfg_attr(
    all(feature = "nightly", target_arch = "arm", target_feature = "v7"),
    feature(
        arm_target_feature,
        stdarch_arm_feature_detection,
        stdarch_arm_neon_intrinsics
    )
)]

mod domain;
pub mod error;
mod reader;
mod utils;

pub use self::domain::{FastqFields, FastqParts, FastqRecord, RecordLayout};
pub use self::reader::FastqReader;
