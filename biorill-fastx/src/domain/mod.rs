mod error;
pub(crate) mod parser;
mod validation;
mod vo;

pub use self::error::{
    FastqError, FieldFromUtf8Error, FieldUtf8Error, HeaderError, LengthMismatch, ParseError,
    ParseErrorKind,
};
pub use self::vo::{
    FastqField, FastqParts, FastqRecord, Header, HeaderBytesView, HeaderParts, HeaderStrView,
    RecordLayout,
};
