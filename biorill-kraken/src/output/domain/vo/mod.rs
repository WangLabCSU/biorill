mod encode;
mod entry;
mod fields;
mod lca;
mod lca_list;
mod read_hits;
mod status;
mod taxon_label;

pub use self::entry::{KrakenOutputEntry, RecordLayout};
pub use self::fields::KrakenOutputFields;
pub use self::lca::{Lca, Mapping};
pub use self::lca_list::LcaList;
pub use self::read_hits::{FragmentHits, ReadHits, ReadLength};
pub use self::status::Status;
pub use self::taxon_label::TaxonLabel;

// Parses a strictly positive canonical decimal integer (`[1-9][0-9]*`) fitting in `u64`.
fn parse_positive_u64(bytes: &[u8]) -> Option<u64> {
    match bytes {
        [b'1'..=b'9', ..] => parse_decimal(bytes),
        _ => None,
    }
}

// Parses a nonempty unsigned ASCII decimal integer fitting in `u64` (used for read lengths and k-mer counts).
fn parse_decimal(bytes: &[u8]) -> Option<u64> {
    if bytes.is_empty() {
        return None;
    }
    let mut value = 0u64;
    for &byte in bytes {
        if !byte.is_ascii_digit() {
            return None;
        }
        value = value.checked_mul(10)?.checked_add(u64::from(byte - b'0'))?;
    }
    Some(value)
}
