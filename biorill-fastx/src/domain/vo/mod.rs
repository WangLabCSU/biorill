mod field;
mod header;
mod parts;
mod record;

pub use self::field::FastqField;
pub use self::header::{Header, HeaderBytesView, HeaderParts, HeaderStrView};
pub use self::parts::FastqParts;
pub use self::record::{FastqRecord, RecordLayout};
