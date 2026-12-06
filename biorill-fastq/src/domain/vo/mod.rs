mod encode;
mod field;
mod parts;
mod record;

pub use self::field::FastqField;
pub use self::parts::FastqParts;
pub use self::record::{FastqRecord, RecordLayout};
