pub(super) mod parser;
mod vo;

pub(crate) use self::vo::RecordLayout;
pub use self::vo::{
    KrakenOutputFields, KrakenOutputRecord, Lca, LcaList, Lcas, Mapping, ReadHits, SequenceEnds,
    Status,
};
