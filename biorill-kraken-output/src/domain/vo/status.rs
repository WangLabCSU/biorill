/// Kraken's classification code for one read or read pair.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Status {
    /// Kraken assigned a nonzero taxonomy ID (`C`).
    Classified,
    /// Kraken assigned taxonomy ID zero (`U`).
    Unclassified,
}
