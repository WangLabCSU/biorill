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

    /// Maximum number of ASCII decimal digits in a valid [`Taxid`] (`20`, for `u64::MAX`).
    pub const MAX_DIGITS: usize = u64::MAX.ilog10() as usize + 1;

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
    pub fn parse(bytes: &[u8]) -> Result<Self, TaxidParseError> {
        // Split off the first byte so we can reject empty input, non-digits,
        // and multi-digit leading zeros ("00", "02") before entering the loop.
        let [first, rest @ ..] = bytes else {
            return Err(TaxidParseError::Empty);
        };
        // Subtracting `b'0'` (48) with wrapping maps ASCII `'0'..='9'` to `0..=9`;
        // any byte below `'0'` wraps around to `208..=255`, and any byte above `'9'`
        // stays `>= 10`. A single `> 9` check therefore rejects all non-ASCII digits.
        let first_digit = first.wrapping_sub(b'0');
        if first_digit > 9 {
            return Err(TaxidParseError::InvalidFormat);
        }
        // Handle leading `'0'` explicitly so every path after this block has `first_digit` in `1..=9`:
        // - standalone `"0"` -> valid `Taxid::UNCLASSIFIED` (`0`)
        // - multi-digit all-ASCII-digits (`"00"`, `"02"`) -> `LeadingZero`
        // - multi-digit with non-digits (`"0a"`, `"0.5"`) -> `InvalidFormat`
        if first_digit == 0 {
            if rest.is_empty() {
                return Ok(Self::UNCLASSIFIED);
            }
            return Err(if rest.iter().all(u8::is_ascii_digit) {
                TaxidParseError::LeadingZero
            } else {
                TaxidParseError::InvalidFormat
            });
        }
        // Fast path for 1..=19 digits (`MAX_DIGITS - 1`, covering all real NCBI/Kraken taxids):
        // the largest 19-digit number (`9_999_999_999_999_999_999`) is strictly less
        // than `u64::MAX` (`18_446_744_073_709_551_615`), so `value * 10 + digit`
        // can never overflow and needs no per-digit overflow checks.
        if bytes.len() < Self::MAX_DIGITS {
            let mut value = u64::from(first_digit);
            for &byte in rest {
                let digit = byte.wrapping_sub(b'0');
                if digit > 9 {
                    return Err(TaxidParseError::InvalidFormat);
                }
                // Shift existing decimal digits left by one place and append `digit`.
                value = value * 10 + u64::from(digit);
            }
            return Ok(Self(value));
        }
        // Cold path for `>= MAX_DIGITS` (20+ digits), where the value may exceed `u64::MAX`.
        Self::parse_long(first_digit, rest)
    }

    // Parses inputs of `MAX_DIGITS` (20) or more bytes whose first byte is in `'1'..='9'`.
    #[cold]
    fn parse_long(first_digit: u8, rest: &[u8]) -> Result<Self, TaxidParseError> {
        // `u64::MAX` has `MAX_DIGITS` (20) digits total (`first` + 19 bytes in `rest`).
        // Any 21+ digit input (`rest.len() >= MAX_DIGITS`) always overflows if all digits,
        // or is `InvalidFormat` if it contains a non-digit byte (e.g. `"18446744073709551616a"`).
        if rest.len() >= Self::MAX_DIGITS {
            return Err(if rest.iter().all(u8::is_ascii_digit) {
                TaxidParseError::Overflow
            } else {
                TaxidParseError::InvalidFormat
            });
        }
        // Exactly `MAX_DIGITS` (20) bytes: split off the final byte (`last`).
        // The first 19 digits (`first` + `middle`) are `< 10^19 < u64::MAX`, so only the
        // 20th digit can overflow. Checking `last_digit > 9` before `checked_mul` ensures
        // inputs like `"9999999999999999999a"` report `InvalidFormat` in a single pass.
        let [middle @ .., last] = rest else {
            unreachable!("rest.len() == MAX_DIGITS - 1 after the >= MAX_DIGITS check above");
        };
        let mut value = u64::from(first_digit);
        for &byte in middle {
            let digit = byte.wrapping_sub(b'0');
            if digit > 9 {
                return Err(TaxidParseError::InvalidFormat);
            }
            value = value * 10 + u64::from(digit);
        }
        let last_digit = last.wrapping_sub(b'0');
        if last_digit > 9 {
            return Err(TaxidParseError::InvalidFormat);
        }
        value
            .checked_mul(10)
            .and_then(|acc| acc.checked_add(u64::from(last_digit)))
            .map(Self)
            .ok_or(TaxidParseError::Overflow)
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
        Self::parse(s.as_bytes())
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
            ("9999999999999999999", 9_999_999_999_999_999_999),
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
        for value in [
            "00",
            "01",
            "02",
            "0002",
            "0562",
            "099999999999999999999999999",
        ] {
            assert_eq!(
                Taxid::from_str(value),
                Err(TaxidParseError::LeadingZero),
                "{value:?}"
            );
        }
        for value in [
            "taxon-A",
            "0a",
            "2a",
            "+2",
            "-2",
            " 2",
            "2 ",
            "2\n",
            "2.0",
            "1_000",
            "9999999999999999999a",
            "18446744073709551616a",
            "２",
            "٢",
        ] {
            assert_eq!(
                Taxid::from_str(value),
                Err(TaxidParseError::InvalidFormat),
                "{value:?}"
            );
        }
        assert_eq!(Taxid::parse(b"\xff"), Err(TaxidParseError::InvalidFormat));
        for value in ["18446744073709551616", "999999999999999999999999999"] {
            assert_eq!(
                Taxid::from_str(value),
                Err(TaxidParseError::Overflow),
                "{value:?}"
            );
        }
    }
}
