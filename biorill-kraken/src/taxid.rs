use std::fmt;
use std::str::FromStr;

use thiserror::Error;

/// A Kraken taxonomy identifier (`0` for unclassified reads).
///
/// Both Kraken reports and per-read outputs represent taxonomy IDs in canonical
/// unsigned decimal notation without leading zeros (`0`, `2`, `562`).
///
/// ```
/// use std::str::FromStr;
/// use biorill_kraken::Taxid;
///
/// let taxid = Taxid::from_str("562")?;
/// assert_eq!(taxid, Taxid::new(562));
/// assert_eq!(taxid.as_u64(), 562);
/// assert!(!taxid.is_unclassified());
/// assert!(Taxid::UNCLASSIFIED.is_unclassified());
/// # Ok::<(), biorill_kraken::TaxidParseError>(())
/// ```
#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct Taxid(u64);

impl Taxid {
    /// The taxonomy identifier used by Kraken for unclassified reads (`0`).
    pub const UNCLASSIFIED: Self = Self(0);

    /// Creates a taxonomy identifier from a numeric ID.
    #[inline]
    pub const fn new(value: u64) -> Self {
        Self(value)
    }

    /// Returns the numeric taxonomy ID (`0` for unclassified reads).
    #[inline]
    pub const fn as_u64(self) -> u64 {
        self.0
    }

    /// Returns `true` when this identifier is `0` (unclassified).
    #[inline]
    pub const fn is_unclassified(self) -> bool {
        self.0 == 0
    }

    /// Parses a taxonomy identifier from canonical ASCII decimal bytes.
    ///
    /// Accepts `"0"` or a positive base-10 integer without leading zeros or signs
    /// that fits in `u64`.
    ///
    /// # Errors
    /// Returns [`TaxidParseError`] when `bytes` is empty, has a leading zero,
    /// contains non-digit bytes, or overflows `u64`.
    pub fn parse_bytes(bytes: &[u8]) -> Result<Self, TaxidParseError> {
        let Some(&first) = bytes.first() else {
            return Err(TaxidParseError::Empty);
        };
        if !bytes.iter().all(u8::is_ascii_digit) {
            return Err(TaxidParseError::InvalidFormat);
        }
        if bytes.len() > 1 && first == b'0' {
            return Err(TaxidParseError::LeadingZero);
        }
        let mut value = 0u64;
        for &byte in bytes {
            value = value
                .checked_mul(10)
                .and_then(|acc| acc.checked_add(u64::from(byte - b'0')))
                .ok_or(TaxidParseError::Overflow)?;
        }
        Ok(Self(value))
    }
}

impl From<u64> for Taxid {
    #[inline]
    fn from(value: u64) -> Self {
        Self(value)
    }
}

impl From<Taxid> for u64 {
    #[inline]
    fn from(value: Taxid) -> Self {
        value.0
    }
}

impl FromStr for Taxid {
    type Err = TaxidParseError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse_bytes(s.as_bytes())
    }
}

impl fmt::Display for Taxid {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "{}", self.0)
    }
}

/// Error returned when a taxonomy identifier cannot be parsed.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Error)]
pub enum TaxidParseError {
    /// The input was empty.
    #[error("Empty taxid")]
    Empty,

    /// The input contained characters other than ASCII decimal digits.
    #[error("Invalid taxid, expected ASCII decimal digits without a sign or whitespace")]
    InvalidFormat,

    /// A multi-digit identifier began with `0`.
    #[error("Invalid taxid, leading zeros are not accepted")]
    LeadingZero,

    /// The numeric value exceeded `u64::MAX`.
    #[error("Invalid taxid, value exceeds u64::MAX")]
    Overflow,
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::str::FromStr;

    use super::{Taxid, TaxidParseError};

    #[test]
    fn accepts_canonical_decimal_taxids_including_zero_and_u64_max() {
        for (text, expected) in [
            ("0", 0),
            ("1", 1),
            ("2", 2),
            ("562", 562),
            ("4294967296", 4_294_967_296),
            ("18446744073709551615", u64::MAX),
        ] {
            let taxid = Taxid::from_str(text).unwrap();
            assert_eq!(taxid, Taxid::new(expected));
            assert_eq!(taxid.as_u64(), expected);
            assert_eq!(u64::from(taxid), expected);
            assert_eq!(taxid.to_string(), text);
        }
        assert!(Taxid::UNCLASSIFIED.is_unclassified());
        assert!(!Taxid::new(2).is_unclassified());
    }

    #[test]
    fn taxid_equality_and_hashing_use_numeric_identity() {
        let taxid = Taxid::from_str("2").unwrap();
        assert_ne!(taxid, Taxid::new(3));
        let ids: HashSet<_> = [taxid, Taxid::new(2)].into_iter().collect();
        assert_eq!(ids.len(), 1);
    }

    #[test]
    fn rejects_empty_leading_zeros_non_digits_and_overflow() {
        assert_eq!(Taxid::from_str(""), Err(TaxidParseError::Empty));
        for value in ["00", "01", "02", "0002", "0562"] {
            assert_eq!(
                Taxid::from_str(value),
                Err(TaxidParseError::LeadingZero),
                "{value:?}"
            );
        }
        for value in [
            "taxon-A", "2a", "+2", "-2", " 2", "2 ", "2\n", "2.0", "1_000", "２", "٢",
        ] {
            assert_eq!(
                Taxid::from_str(value),
                Err(TaxidParseError::InvalidFormat),
                "{value:?}"
            );
        }
        for value in ["18446744073709551616", "999999999999999999999999999"] {
            assert_eq!(
                Taxid::from_str(value),
                Err(TaxidParseError::Overflow),
                "{value:?}"
            );
        }
    }
}
