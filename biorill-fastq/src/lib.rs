//! Read, edit, and write four-line FASTQ records.
//!
//! [`FastqReader`] reads each entry with its original markers, header spacing,
//! and line endings. Use [`FastqEntry::fields`] to edit the full header, sequence,
//! separator, and quality. Use [`FastqEntry::parts`] or `FastqParts::from(&fields)`
//! to edit the sequence ID and description separately. These views borrow the
//! field bytes. To keep edits after advancing the reader, take owned fields or parts.
//!
//! To build a read by hand, start with [`FastqFields::new`] for a full header or
//! [`FastqParts::new`] for a separate ID and description. Both accept the values
//! as supplied. Entries, fields, and parts can all write FASTQ with LF endings.
//!
//! [`FastqReader::borrowed_entry`], [`FastqReader::borrowed_fields`], and
//! [`FastqReader::borrowed_parts`] borrow from the reader. To keep a read after
//! advancing, use [`FastqReader::owned_entry`], [`FastqReader::owned_fields`],
//! or [`FastqReader::owned_parts`]. [`FastqReader::bytes_mut_entry`] takes the
//! completed entry as an owned [`bytes::BytesMut`] without copying its bytes.
//!
//! Use [`FastqFields::try_str_fields`] to borrow byte fields as UTF-8.
//! For text storage such as `String` or `Arc<String>`, [`FastqFields::as_str_fields`]
//! borrows the text directly.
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
//! while let Some(entry) = reader.borrowed_entry()? {
//!     bases += entry.seq().len();
//! }
//! assert_eq!(bases, 5);
//! # Ok::<(), biorill_fastq::error::FastqReadError>(())
//! ```
//!
//! Append a suffix to the ID while keeping the other fields borrowed. Calling
//! [`Cow::to_mut`](std::borrow::Cow::to_mut) copies only the ID here.
//!
//! ```
//! use std::borrow::Cow;
//! use biorill_fastq::FastqReader;
//!
//! let mut reader = FastqReader::new(b"@r1 sample\nAC\n+\n12\n".as_slice());
//! let mut parts = reader.borrowed_parts()?.unwrap().into_cow_parts();
//! parts.seqid.to_mut().extend_from_slice(b"/1");
//! assert!(matches!(parts.seq, Cow::Borrowed(_)));
//!
//! let mut output = Vec::new();
//! parts.write(&mut output)?;
//! assert_eq!(output, b"@r1/1 sample\nAC\n+\n12\n");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Validation
//!
//! The reader recognizes four lines and the `@` and `+` markers. It skips
//! whitespace-only lines between entries. Entries, fields, and parts provide
//! the same checks. Pass the file's [`QualityEncoding`] to [`FastqEntry::check`]
//! to validate the format, sequence, and quality in order.
//! [`check_format()`](FastqEntry::check_format) checks field
//! formatting and requires one quality byte per sequence byte.
//! [`check_sequence()`](FastqEntry::check_sequence) checks for IUPAC nucleotides.
//! For quality alone, pass the encoding to [`FastqEntry::check_quality`], or call
//! [`check_quality_phred33()`](FastqEntry::check_quality_phred33) (`!` through `~`)
//! or [`check_quality_phred64()`](FastqEntry::check_quality_phred64) (`@` through `~`).
//! To read numeric scores, pass the encoding to [`FastqEntry::quality`]. It checks
//! the complete field once. [`Quality::scores`] then yields a `u8` for each base.
//!
//! ```
//! use biorill_fastq::{FastqFields, QualityEncoding};
//!
//! let encoding = QualityEncoding::Phred33;
//! let mut fields = FastqFields::new("r1", "ACGT", "", "1234");
//! fields.seq = "AC";
//! assert!(fields.check(encoding).is_err());
//!
//! fields.qual = "12";
//! fields.check(encoding)?;
//! assert!(fields.check(QualityEncoding::Phred64).is_err());
//! # Ok::<(), biorill_fastq::error::FastqError>(())
//! ```
//!
//! Splitting a full header uses its first ASCII space. For
//! example, `b"r "` gives ID `b"r"` and an empty description, which writes
//! back as `b"r"`. After splitting a header, [`FastqParts::check_format`]
//! also checks whether the ID and description can be written separately.
//!
//! # Cargo features
//!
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

pub use self::domain::{
    FastqEntry, FastqFields, FastqParts, Quality, QualityEncoding, RecordLayout,
};
pub use self::reader::FastqReader;
