mod encode;
mod field;
pub(super) mod parser;
mod parts;
mod record;
mod sequence;

pub use self::field::FastaField;
pub use self::parts::FastaParts;
pub use self::record::{FastaRecord, RecordLayout};
pub use self::sequence::FastaSequence;
