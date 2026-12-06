mod encode;
mod fields;
mod parts;
mod record;
mod sequence;

pub use self::fields::FastaFields;
pub use self::parts::FastaParts;
pub use self::record::{FastaRecord, RecordLayout};
pub use self::sequence::FastaSequence;
