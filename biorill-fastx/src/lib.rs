//! Read, edit, and write four-line FASTQ records.
//!
//! [`FastqReader`] accepts LF and CRLF, skips whitespace-only lines between
//! records, and checks the record format and sequence/quality lengths. Each
//! sequence and quality must fit on one line. Use `check_sequence` and
//! `check_quality` on a record or its fields to also check nucleotide and
//! quality characters.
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
//! also be constructed from [`FastqParts`]. Both record types support storage
//! implementing [`stringbytes::StringBytes`].
//! Enable `simdutf8` to use SIMD when validating UTF-8 during text conversions
//! on supported CPUs.
//! [`FastqReader::slice_field`] borrows fields directly; [`FastqReader::vec_field`]
//! copies them into independent byte vectors.
//!
//! With Rust nightly, enable the `nightly` feature to let [`FastqReader`] use
//! `Read::read_buf` when filling its buffer. On 32-bit ARMv7 targets, this
//! feature also lets `check_quality` use NEON when the CPU supports it.
//!
//! [`FastqRecord::write`] and [`FastqField::write`] write FASTQ with LF endings
//! and preserve full header bytes. A nonempty separate description follows one space.
//! Separator values exclude the leading
//! `+`; an empty value produces a bare `+` line. Use `encode_into_vec` to append
//! FASTQ to a vector. The optional `bytes` feature adds `encode_into_buf`.
//!
//! ```
//! use biorill_fastx::FastqReader;
//!
//! let input = b"@read1 UMI:AC\r\nAC\r\n+\r\nII\r\n";
//! let mut reader = FastqReader::new(input.as_slice());
//! let record = reader.vec_record()?.unwrap();
//! let header = record.header();
//! let (id, description) = header.components();
//! assert_eq!(id, b"read1");
//! assert_eq!(description, b"UMI:AC".as_slice());
//! assert_eq!(record.sequence(), b"AC");
//! assert_eq!(record.separator(), b"");
//! let mut encoded = Vec::new();
//! record.encode_into_vec(&mut encoded);
//! assert_eq!(encoded, b"@read1 UMI:AC\nAC\n+\nII\n");
//! assert_eq!(record.into_parts().0, input);
//! assert!(reader.vec_record()?.is_none());
//! # Ok::<(), biorill_fastx::error::ReadError>(())
//! ```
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

pub use self::domain::{
    FastqField, FastqParts, FastqRecord, Header, HeaderBytesView, HeaderParts, HeaderStrView,
    RecordLayout,
};
pub use self::reader::FastqReader;
