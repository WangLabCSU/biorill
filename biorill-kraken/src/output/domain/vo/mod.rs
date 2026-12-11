use std::num::NonZeroU64;

mod encode;
mod entry;
mod fields;
pub(in crate::output::domain) mod hits;
mod lca;
mod lca_list;
mod status;
mod taxon_label;

pub use self::entry::{KrakenOutputEntry, RecordLayout};
pub use self::fields::KrakenOutputFields;
pub use self::hits::{Hits, RawHits, ReadLength};
pub use self::lca::{Lca, Mapping};
pub use self::lca_list::{LcaIter, LcaList, RawLcaList};
pub use self::status::Status;
pub use self::taxon_label::TaxonLabel;

// Maximum number of ASCII decimal digits in `u64::MAX` (20).
const MAX_U64_DIGITS: usize = u64::MAX.ilog10() as usize + 1;

// Parses a strictly positive canonical decimal integer (`[1-9][0-9]*`) fitting in `u64`.
fn parse_positive_u64(bytes: &[u8]) -> Option<NonZeroU64> {
    let [first, rest @ ..] = bytes else {
        return None;
    };
    let first_digit = first.wrapping_sub(b'0');
    if first_digit == 0 || first_digit > 9 {
        return None;
    }
    // Fast path for 1..=19 digits: `10^19 - 1 < u64::MAX`, so multiplication cannot overflow.
    if bytes.len() < MAX_U64_DIGITS {
        let mut value = u64::from(first_digit);
        for &byte in rest {
            let digit = byte.wrapping_sub(b'0');
            if digit > 9 {
                return None;
            }
            value = value * 10 + u64::from(digit);
        }
        // SAFETY: `first_digit` is in `1..=9` and `value` only increases via `* 10 + digit`.
        return Some(unsafe { NonZeroU64::new_unchecked(value) });
    }
    parse_positive_u64_long(first_digit, rest)
}

#[cold]
fn parse_positive_u64_long(first_digit: u8, rest: &[u8]) -> Option<NonZeroU64> {
    if rest.len() >= MAX_U64_DIGITS {
        return None;
    }
    let [middle @ .., last] = rest else {
        unreachable!("rest.len() == MAX_U64_DIGITS - 1 after the >= MAX_U64_DIGITS check above");
    };
    let mut value = u64::from(first_digit);
    for &byte in middle {
        let digit = byte.wrapping_sub(b'0');
        if digit > 9 {
            return None;
        }
        value = value * 10 + u64::from(digit);
    }
    let last_digit = last.wrapping_sub(b'0');
    if last_digit > 9 {
        return None;
    }
    let value = value.checked_mul(10)?.checked_add(u64::from(last_digit))?;
    NonZeroU64::new(value)
}

// Parses a nonempty unsigned ASCII decimal integer fitting in `u64` (leading zeros allowed).
fn parse_decimal(bytes: &[u8]) -> Option<u64> {
    if bytes.is_empty() {
        return None;
    }
    // Fast path for 1..=19 digits: `10^19 - 1 < u64::MAX`, so multiplication cannot overflow.
    if bytes.len() < MAX_U64_DIGITS {
        let mut value = 0u64;
        for &byte in bytes {
            let digit = byte.wrapping_sub(b'0');
            if digit > 9 {
                return None;
            }
            value = value * 10 + u64::from(digit);
        }
        return Some(value);
    }
    parse_decimal_long(bytes)
}

#[cold]
fn parse_decimal_long(bytes: &[u8]) -> Option<u64> {
    let mut value = 0u64;
    for &byte in bytes {
        let digit = byte.wrapping_sub(b'0');
        if digit > 9 {
            return None;
        }
        value = value.checked_mul(10)?.checked_add(u64::from(digit))?;
    }
    Some(value)
}

#[cfg(test)]
mod tests {
    use std::num::NonZeroU64;

    use super::{parse_decimal, parse_positive_u64};

    #[test]
    fn decimal_parsers_handle_19_and_20_digit_boundaries() {
        assert_eq!(parse_decimal(b"0"), Some(0));
        assert_eq!(parse_decimal(b"000000000000000000000007"), Some(7));
        assert_eq!(
            parse_decimal(b"9999999999999999999"),
            Some(9_999_999_999_999_999_999)
        );
        assert_eq!(parse_decimal(b"18446744073709551615"), Some(u64::MAX));
        assert_eq!(parse_decimal(b"18446744073709551616"), None);
        assert_eq!(parse_decimal(b""), None);

        assert_eq!(parse_positive_u64(b"0"), None);
        assert_eq!(parse_positive_u64(b"01"), None);
        assert_eq!(
            parse_positive_u64(b"9999999999999999999"),
            NonZeroU64::new(9_999_999_999_999_999_999)
        );
        assert_eq!(
            parse_positive_u64(b"18446744073709551615"),
            NonZeroU64::new(u64::MAX)
        );
        assert_eq!(parse_positive_u64(b"18446744073709551616"), None);
        assert_eq!(parse_positive_u64(b"184467440737095516150"), None);
    }
}
