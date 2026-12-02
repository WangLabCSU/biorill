//! Read, edit, and write four-line FASTQ records.
//!
//! [`FastqReader`] accepts LF and CRLF, skips whitespace-only lines between
//! records, and checks the record format and sequence/quality lengths. Each
//! sequence and quality must fit on one line. Use `check_sequence` and
//! `check_quality` on a record or its fields to also check nucleotide and
//! quality characters.
//!
//! Use [`FastqReader::read_view`] to borrow a record, or
//! [`FastqReader::read_owned`] to copy it into an independent record.
//! Both methods retain the original line endings and header whitespace.
//! [`FastqRecord`] stores the complete record, including its `@` and `+` markers.
//! It can also be constructed from [`FastqField`] or [`FastqParts`], copying and
//! encoding the fields into a new buffer with LF endings.
//!
//! [`FastqRecord::field`] borrows the fields into an editable value; replacing
//! fields in that value does not modify the source record. [`FastqField`] can
//! also be constructed from [`FastqParts`]. Both record types support storage
//! implementing [`stringbytes::StringBytes`].
//!
//! [`FastqRecord::write`] and [`FastqField::write`] write FASTQ with LF endings
//! and one space before a description. Separator values exclude the leading
//! `+`; an empty value produces a bare `+` line. Use `encode_into_vec` to append
//! FASTQ to a vector. The optional `bytes` feature adds `encode_into_buf`.
//!
//! ```
//! use biorill_fastx::FastqReader;
//!
//! let input = b"@read1\tUMI:AC\r\nAC\r\n+\r\nII\r\n";
//! let mut reader = FastqReader::new(input.as_slice());
//! let record = reader.read_owned()?.unwrap();
//! assert_eq!(record.id(), b"read1");
//! assert_eq!(record.sequence(), b"AC");
//! assert_eq!(record.separator(), b"");
//! let mut encoded = Vec::new();
//! record.encode_into_vec(&mut encoded);
//! assert_eq!(encoded, b"@read1 UMI:AC\nAC\n+\nII\n");
//! assert_eq!(record.into_parts().0, input);
//! assert!(reader.read_owned()?.is_none());
//! # Ok::<(), biorill_fastx::Error>(())
//! ```
#![deny(unnameable_types, unreachable_pub)]
#![cfg_attr(
    target_arch = "arm",
    feature(arm_target_feature, stdarch_arm_feature_detection)
)]
#![cfg_attr(
    all(target_arch = "arm", target_feature = "v7"),
    feature(stdarch_arm_neon_intrinsics)
)]

mod domain;
mod error;
mod reader;

pub use self::domain::{
    FastqField, FastqFieldError, FastqPairError, FastqParts, FastqRecord, FastqRecordError,
    LengthMismatch, ParseError,
};
pub use self::error::Error;
pub use self::reader::FastqReader;

#[cfg(test)]
mod tests {
    use super::FastqParts;

    pub(crate) fn valid_parts() -> FastqParts<&'static [u8]> {
        FastqParts {
            id: b"read1",
            description: Some(b"description"),
            sequence: b"AC",
            separator: b"read1",
            quality: b"12",
        }
    }
}
