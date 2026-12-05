//! Errors returned when reading, validating, or converting FASTA and FASTQ records.

mod fasta;
mod fastq;
mod format;
mod utf8;

pub use self::fasta::{FastaError, FastaParseError, FastaReadError};
pub use self::fastq::{FastqError, FastqParseError, FastqParseErrorKind, FastqReadError};
pub use self::format::FormatError;
pub use self::utf8::{FieldFromUtf8Error, FieldUtf8Error};

fn field_name(field: &str) -> &str {
    match field {
        "seqid" => "sequence ID",
        "seq" => "sequence",
        "sep" => "separator",
        "qual" => "quality",
        name => name,
    }
}
