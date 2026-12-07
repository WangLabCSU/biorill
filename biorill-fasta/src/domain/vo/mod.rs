mod encode;
mod entry;
mod fields;
mod parts;
mod sequence;

pub use self::entry::{FastaEntry, RecordLayout};
pub use self::fields::FastaFields;
pub use self::parts::FastaParts;
pub use self::sequence::FastaSequence;
