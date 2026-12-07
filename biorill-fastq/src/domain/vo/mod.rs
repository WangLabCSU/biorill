mod encode;
mod entry;
mod fields;
mod parts;
mod quality;

pub use self::entry::{FastqEntry, RecordLayout};
pub use self::fields::FastqFields;
pub use self::parts::FastqParts;
pub use self::quality::{Quality, QualityEncoding};
