pub(crate) mod check;
pub(super) mod parser;
mod vo;

pub use self::vo::{
    FragmentHits, KrakenOutputEntry, KrakenOutputFields, Lca, LcaList, Mapping, ReadHits,
    ReadLength, RecordLayout, Status, TaxonLabel,
};
