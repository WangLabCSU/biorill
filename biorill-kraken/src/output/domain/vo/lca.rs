use std::fmt;
use std::num::NonZeroU64;

use memchr::memchr;

use super::parse_positive_u64;
use crate::Taxid;

/// The mapping shared by a run of consecutive k-mers.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum Mapping {
    /// The taxonomy ID reported for these k-mers.
    Taxon(Taxid),
    /// The k-mers contain an ambiguous nucleotide (`A`).
    Ambiguous,
    /// The k-mers have no database hit (`0`).
    NoHit,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum LcaMapping {
    Taxon {
        taxid: NonZeroU64,
        marked_unique: bool,
    },
    Ambiguous,
    NoHit,
}

/// A nonempty run of consecutive k-mers with the same mapping.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct Lca {
    mapping: LcaMapping,
    kmer_count: NonZeroU64,
}

impl Lca {
    /// Creates a taxon run. Both `taxid` and `kmer_count` must be nonzero.
    #[inline]
    pub fn taxon(taxid: Taxid, kmer_count: u64) -> Option<Self> {
        Some(Self {
            mapping: LcaMapping::Taxon {
                taxid: NonZeroU64::new(taxid.as_u64())?,
                marked_unique: false,
            },
            kmer_count: NonZeroU64::new(kmer_count)?,
        })
    }

    /// Creates a taxon run carrying Kraken's unique-minimizer marker (`*`).
    /// Both `taxid` and `kmer_count` must be nonzero.
    #[inline]
    pub fn marked_taxon(taxid: Taxid, kmer_count: u64) -> Option<Self> {
        Some(Self {
            mapping: LcaMapping::Taxon {
                taxid: NonZeroU64::new(taxid.as_u64())?,
                marked_unique: true,
            },
            kmer_count: NonZeroU64::new(kmer_count)?,
        })
    }

    /// Creates a run of k-mers containing ambiguous nucleotides. `kmer_count` must be nonzero.
    #[inline]
    pub fn ambiguous(kmer_count: u64) -> Option<Self> {
        Some(Self {
            mapping: LcaMapping::Ambiguous,
            kmer_count: NonZeroU64::new(kmer_count)?,
        })
    }

    /// Creates a run of k-mers with no database hit. `kmer_count` must be nonzero.
    #[inline]
    pub fn no_hit(kmer_count: u64) -> Option<Self> {
        Some(Self {
            mapping: LcaMapping::NoHit,
            kmer_count: NonZeroU64::new(kmer_count)?,
        })
    }

    /// Returns the mapping Kraken reported for these k-mers.
    #[inline]
    pub const fn mapping(&self) -> Mapping {
        match self.mapping {
            LcaMapping::Taxon { taxid, .. } => Mapping::Taxon(Taxid::new(taxid.get())),
            LcaMapping::Ambiguous => Mapping::Ambiguous,
            LcaMapping::NoHit => Mapping::NoHit,
        }
    }

    /// Returns the positive number of k-mers in the run.
    #[inline]
    pub const fn kmer_count(&self) -> u64 {
        self.kmer_count.get()
    }

    /// Returns whether Kraken prefixed the taxonomy ID with its unique-minimizer marker.
    #[inline]
    pub const fn is_marked_unique(&self) -> bool {
        matches!(
            self.mapping,
            LcaMapping::Taxon {
                marked_unique: true,
                ..
            }
        )
    }

    /// Parses a single k-mer run token (`562:13`, `*562:13`, `A:4`, or `0:2`).
    #[inline]
    pub fn parse(token: &[u8]) -> Option<Self> {
        // Each run has the form `<mapping>:<count>`, e.g. `562:13`, `*562:13`, `A:4`, or `0:2`.
        let colon = memchr(b':', token)?;
        // SAFETY: `memchr` found ':' at `colon < token.len()`, so both
        // `..colon` and `colon + 1..` (`colon + 1 <= token.len()`) are in bounds.
        let (label, count) = unsafe {
            (
                token.get_unchecked(..colon),
                token.get_unchecked(colon + 1..),
            )
        };
        let kmer_count = parse_positive_u64(count)?;
        let mapping = match label {
            b"A" => LcaMapping::Ambiguous,
            b"0" => LcaMapping::NoHit,
            [b'*', id @ ..] => LcaMapping::Taxon {
                taxid: parse_positive_u64(id)?,
                marked_unique: true,
            },
            id => LcaMapping::Taxon {
                taxid: parse_positive_u64(id)?,
                marked_unique: false,
            },
        };
        Some(Self {
            mapping,
            kmer_count,
        })
    }
}

impl fmt::Display for Lca {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.mapping {
            LcaMapping::Taxon {
                taxid,
                marked_unique: true,
            } => write!(f, "*{taxid}:{}", self.kmer_count),
            LcaMapping::Taxon {
                taxid,
                marked_unique: false,
            } => write!(f, "{taxid}:{}", self.kmer_count),
            LcaMapping::Ambiguous => write!(f, "A:{}", self.kmer_count),
            LcaMapping::NoHit => write!(f, "0:{}", self.kmer_count),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Lca, Mapping};
    use crate::Taxid;

    #[test]
    fn parses_the_largest_taxid_and_count_with_a_unique_marker() {
        let run = Lca::parse(b"*18446744073709551615:18446744073709551615").unwrap();
        assert_eq!(run.mapping(), Mapping::Taxon(Taxid::new(u64::MAX)));
        assert_eq!(run.kmer_count(), u64::MAX);
        assert!(run.is_marked_unique());
        assert_eq!(
            run.to_string(),
            "*18446744073709551615:18446744073709551615"
        );
    }

    #[test]
    fn invalid_ids_and_zero_or_non_canonical_counts_are_rejected() {
        for input in [
            b"02:1".as_slice(),
            b"*0:1",
            b"0:0",
            b"2:0",
            b"A:0",
            b"2:01",
            b"0:+1",
            b":2",
            b"A:",
            b"1:2:3",
            b"18446744073709551616:1",
            b"A:18446744073709551616",
        ] {
            assert_eq!(Lca::parse(input), None, "input {input:?}");
        }
        assert_eq!(Lca::taxon(Taxid::UNCLASSIFIED, 1), None);
        assert_eq!(Lca::taxon(Taxid::new(1), 0), None);
        assert_eq!(Lca::ambiguous(0), None);
        assert_eq!(Lca::no_hit(0), None);
    }
}
