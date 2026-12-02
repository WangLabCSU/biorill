mod pair;
pub(crate) mod parser;
mod validation;
mod vo;

pub use self::pair::FastqPairError;
pub use self::parser::ParseError;
pub use self::vo::{
    FastqField, FastqFieldError, FastqParts, FastqRecord, FastqRecordError, LengthMismatch,
};
