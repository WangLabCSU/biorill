use stringbytes::StringBytes;

use super::lca_list::token_offsets;
use super::LcaList;
use crate::error::{HitListError, KrakenOutputParseError};

/// A value for one read or a value for each mate in input order.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum SequenceEnds<T> {
    /// A single read.
    Single(T),
    /// The first and second mates, respectively.
    Paired(T, T),
}

impl SequenceEnds<u64> {
    pub(in crate::domain) fn parse(bytes: &[u8]) -> Result<Self, KrakenOutputParseError> {
        use KrakenOutputParseError::InvalidLength;

        let mut first = None;
        let mut length: Option<u64> = None;
        for &byte in bytes {
            match byte {
                b'0'..=b'9' => {
                    let digit = u64::from(byte - b'0');
                    length = Some(
                        length
                            .unwrap_or(0)
                            .checked_mul(10)
                            .and_then(|n| n.checked_add(digit))
                            .ok_or(InvalidLength)?,
                    );
                }
                b'|' if first.is_none() => first = Some(length.take().ok_or(InvalidLength)?),
                _ => return Err(InvalidLength),
            }
        }
        let last = length.ok_or(InvalidLength)?;
        Ok(match first {
            Some(first) => Self::Paired(first, last),
            None => Self::Single(last),
        })
    }
}

pub(super) fn parse_hits<'a>(
    lengths: &SequenceEnds<u64>,
    taxid: &str,
    hits: &'a [u8],
) -> Result<SequenceEnds<ReadHits<&'a [u8]>>, HitListError> {
    // These two tokens apply to the whole record, including both mates.
    let hits_for_each = |hits| match *lengths {
        SequenceEnds::Single(length) => SequenceEnds::Single(ReadHits { length, hits }),
        SequenceEnds::Paired(first, second) => SequenceEnds::Paired(
            ReadHits {
                length: first,
                hits,
            },
            ReadHits {
                length: second,
                hits,
            },
        ),
    };
    if hits == b"0:0" {
        return Ok(hits_for_each(Some(&[][..])));
    }
    if hits.strip_suffix(b":Q") == Some(taxid.as_bytes()) {
        return Ok(hits_for_each(None));
    }

    let mut borders = token_offsets(hits, b"|:|");
    match (lengths, borders.next()) {
        (SequenceEnds::Single(length), None) => Ok(SequenceEnds::Single(ReadHits {
            length: *length,
            hits: Some(hits),
        })),
        (SequenceEnds::Paired(_, _), None) => Err(HitListError::MissingMateSeparator),
        (SequenceEnds::Paired(first, second), Some(pos)) if borders.next().is_none() => {
            // Keep empty mates when the border is the first or last token.
            let left_end = pos.saturating_sub(1);
            let after = pos + 3;
            let right_start = if after == hits.len() {
                after
            } else {
                after + 1
            };
            // SAFETY: the three-byte border is inside hits. Only a space or
            // the end of the column can follow it, so both bounds are in range.
            let (left, right) = unsafe {
                (
                    hits.get_unchecked(..left_end),
                    hits.get_unchecked(right_start..),
                )
            };
            Ok(SequenceEnds::Paired(
                ReadHits {
                    length: *first,
                    hits: Some(left),
                },
                ReadHits {
                    length: *second,
                    hits: Some(right),
                },
            ))
        }
        _ => Err(HitListError::UnexpectedMateSeparator),
    }
}

/// The base-pair length and k-mer mappings of one read.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ReadHits<T> {
    length: u64,
    hits: Option<T>,
}

impl<T> ReadHits<T> {
    /// The length of this read in base pairs.
    pub fn length(&self) -> u64 {
        self.length
    }
}

impl<T: StringBytes> ReadHits<T> {
    /// Borrows the k-mer mappings for this read. Quick mode returns `None`.
    /// A read with zero k-mers has an empty list.
    #[inline]
    pub fn hitlist(&self) -> Option<LcaList<'_>> {
        self.hits.as_ref().map(|hits| LcaList::new(hits.as_bytes()))
    }
}

impl<T> SequenceEnds<ReadHits<T>> {
    pub(super) fn as_ref(&self) -> SequenceEnds<ReadHits<&T>> {
        fn borrow<T>(read: &ReadHits<T>) -> ReadHits<&T> {
            ReadHits {
                length: read.length,
                hits: read.hits.as_ref(),
            }
        }
        match self {
            Self::Single(read) => SequenceEnds::Single(borrow(read)),
            Self::Paired(first, second) => SequenceEnds::Paired(borrow(first), borrow(second)),
        }
    }

    pub(super) fn map_hits<U>(self, map: impl Fn(T) -> U) -> SequenceEnds<ReadHits<U>> {
        let convert = |read: ReadHits<T>| ReadHits {
            length: read.length,
            hits: read.hits.map(&map),
        };
        match self {
            Self::Single(read) => SequenceEnds::Single(convert(read)),
            Self::Paired(first, second) => SequenceEnds::Paired(convert(first), convert(second)),
        }
    }

    pub(super) fn try_map_hits<U, E>(
        self,
        map: impl Fn(T) -> Result<U, E>,
    ) -> Result<SequenceEnds<ReadHits<U>>, E> {
        let convert = |read: ReadHits<T>| {
            Ok(ReadHits {
                length: read.length,
                hits: read.hits.map(&map).transpose()?,
            })
        };
        Ok(match self {
            Self::Single(read) => SequenceEnds::Single(convert(read)?),
            Self::Paired(first, second) => SequenceEnds::Paired(convert(first)?, convert(second)?),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{parse_hits, SequenceEnds};
    use crate::error::HitListError;

    #[test]
    fn empty_mates_keep_their_lengths() {
        for (hits, left, right) in [
            (b"|:| A:1".as_slice(), b"".as_slice(), b"A:1".as_slice()),
            (b"A:1 |:|", b"A:1", b""),
            (b"|:|", b"", b""),
        ] {
            let SequenceEnds::Paired(first, second) =
                parse_hits(&SequenceEnds::Paired(17, 23), "0", hits).unwrap()
            else {
                panic!("expected both mates");
            };
            assert_eq!((first.length(), second.length()), (17, 23));
            assert_eq!(first.hitlist().unwrap().as_bytes(), left);
            assert_eq!(second.hitlist().unwrap().as_bytes(), right);
        }
    }

    #[test]
    fn quick_mode_omits_hit_details() {
        let SequenceEnds::Paired(first, second) =
            parse_hits(&SequenceEnds::Paired(98, 94), "562", b"562:Q").unwrap()
        else {
            panic!("expected both mates");
        };
        assert_eq!((first.length(), first.hitlist()), (98, None));
        assert_eq!((second.length(), second.hitlist()), (94, None));
    }

    #[test]
    fn zero_kmers_preserves_each_length_with_empty_mappings() {
        let SequenceEnds::Single(read) =
            parse_hits(&SequenceEnds::Single(20), "0", b"0:0").unwrap()
        else {
            panic!("expected a single read");
        };
        assert_eq!(read.length(), 20);
        assert_eq!(read.hitlist().unwrap().as_bytes(), b"");

        let SequenceEnds::Paired(first, second) =
            parse_hits(&SequenceEnds::Paired(98, 94), "0", b"0:0").unwrap()
        else {
            panic!("expected both mates");
        };
        assert_eq!((first.length(), second.length()), (98, 94));
        assert_eq!(first.hitlist().unwrap().as_bytes(), b"");
        assert_eq!(second.hitlist().unwrap().as_bytes(), b"");
    }

    #[test]
    fn single_mate_separator_and_repeated_pair_separator_are_rejected() {
        assert_eq!(
            parse_hits(&SequenceEnds::Single(12), "2", b"2:1 |:| 0:1"),
            Err(HitListError::UnexpectedMateSeparator)
        );
        assert_eq!(
            parse_hits(&SequenceEnds::Paired(12, 12), "2", b"|:| |:|"),
            Err(HitListError::UnexpectedMateSeparator)
        );
        assert_eq!(
            parse_hits(&SequenceEnds::Paired(12, 12), "2", b"2:1"),
            Err(HitListError::MissingMateSeparator)
        );
    }
}
