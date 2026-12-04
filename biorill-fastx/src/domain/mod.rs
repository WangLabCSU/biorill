pub(crate) mod parser;
mod validation;
mod vo;

pub use self::vo::{
    FastqField, FastqParts, FastqRecord, Header, HeaderBytesView, HeaderParts, HeaderStrView,
    RecordLayout,
};
