use std::borrow::Cow;
use std::fmt;
use std::ops::Deref;
use std::str::FromStr;

use memchr::{memchr, memchr_iter};
use stringbytes::{AsBytes, IntoCow};

use super::{parse_decimal, LcaList, RawLcaList};
use crate::output::error::{HitListError, KrakenOutputError};
use crate::Taxid;

/// The base-pair length of a single read or both mates of a read pair.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum ReadLength {
    /// Length of a single read in base pairs.
    Single(u64),
    /// Lengths of the first and second mates in base pairs.
    Paired(u64, u64),
}

impl ReadLength {
    /// Returns `true` for a paired-end read length (`len1|len2`).
    #[inline]
    pub const fn is_paired(&self) -> bool {
        matches!(self, Self::Paired(_, _))
    }

    /// Parses a single (`150`) or paired (`98|94`) Kraken read length column.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::InvalidLength`] if a length is missing, contains
    /// non-digits, has more than one `|`, or exceeds `u64::MAX`.
    #[inline]
    pub fn parse(bytes: &[u8]) -> Result<Self, KrakenOutputError> {
        if let Some(sep) = memchr(b'|', bytes) {
            // SAFETY: `memchr` found `b'|'` at `sep < bytes.len()`, so both
            // `..sep` and `sep + 1..` (`sep + 1 <= bytes.len()`) are in bounds.
            let (first, second) =
                unsafe { (bytes.get_unchecked(..sep), bytes.get_unchecked(sep + 1..)) };
            let first = parse_decimal(first).ok_or(KrakenOutputError::InvalidLength)?;
            let second = parse_decimal(second).ok_or(KrakenOutputError::InvalidLength)?;
            Ok(Self::Paired(first, second))
        } else {
            let len = parse_decimal(bytes).ok_or(KrakenOutputError::InvalidLength)?;
            Ok(Self::Single(len))
        }
    }
}

impl FromStr for ReadLength {
    type Err = KrakenOutputError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse(s.as_bytes())
    }
}

impl TryFrom<&[u8]> for ReadLength {
    type Error = KrakenOutputError;

    #[inline]
    fn try_from(value: &[u8]) -> Result<Self, Self::Error> {
        Self::parse(value)
    }
}

impl fmt::Display for ReadLength {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Single(len) => write!(f, "{len}"),
            Self::Paired(first, second) => write!(f, "{first}|{second}"),
        }
    }
}

/// Zero-allocation borrowed view of a record's read length(s) and hit-list column,
/// split by mate without decoding individual k-mer runs.
///
/// Iterate runs lazily via [`RawLcaList::lcas`] or [`RawLcaList::frames`], validate
/// without allocating via [`Self::check`], or decode into owned [`Hits`] via
/// [`Self::to_owned_hits`].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RawHits<'a> {
    /// A single read's length and unparsed k-mer hit list.
    Single(u64, RawLcaList<'a>),
    /// The first and second mates' lengths and unparsed k-mer hit lists, respectively.
    Paired((u64, RawLcaList<'a>), (u64, RawLcaList<'a>)),
    /// Read length(s) and quick-mode summary (`<taxid>:Q`) covering the whole fragment.
    Quick(ReadLength, Taxid),
}

impl<'a> RawHits<'a> {
    /// Splits a raw hit-list column according to `length` without allocating or
    /// decoding individual k-mer runs.
    ///
    /// # Errors
    /// Returns [`HitListError::UnexpectedMateSeparator`] or
    /// [`HitListError::MissingMateSeparator`] when `|:|` disagrees with `length`.
    pub fn split(length: ReadLength, hits: &'a [u8]) -> Result<Self, HitListError> {
        if let Some(taxid) = parse_quick_taxid(hits) {
            return Ok(Self::Quick(length, taxid));
        }
        if hits == b"0:0" {
            return Ok(match length {
                ReadLength::Single(len) => Self::Single(len, RawLcaList::new(b"")),
                ReadLength::Paired(first, second) => Self::Paired(
                    (first, RawLcaList::new(b"")),
                    (second, RawLcaList::new(b"")),
                ),
            });
        }
        let (left, right) = split_mates(hits)?;
        match (length, right) {
            (ReadLength::Single(len), None) => Ok(Self::Single(len, left)),
            (ReadLength::Paired(first, second), Some(right)) => {
                Ok(Self::Paired((first, left), (second, right)))
            }
            (ReadLength::Single(_), Some(_)) => Err(HitListError::UnexpectedMateSeparator),
            (ReadLength::Paired(_, _), None) => Err(HitListError::MissingMateSeparator),
        }
    }

    /// Returns the single or paired read length in base pairs.
    #[inline]
    pub const fn length(&self) -> ReadLength {
        match *self {
            Self::Single(len, _) => ReadLength::Single(len),
            Self::Paired((first, _), (second, _)) => ReadLength::Paired(first, second),
            Self::Quick(length, _) => length,
        }
    }

    /// Returns `true` for a paired-end fragment.
    #[inline]
    pub const fn is_paired(&self) -> bool {
        self.length().is_paired()
    }

    /// Returns `true` if this fragment carries a quick-mode summary (`<taxid>:Q`).
    #[inline]
    pub const fn is_quick(&self) -> bool {
        matches!(self, Self::Quick(_, _))
    }

    /// Returns the taxonomy ID from `<taxid>:Q` in quick mode, or `None` for detailed hits.
    #[inline]
    pub const fn quick_taxid(&self) -> Option<Taxid> {
        match *self {
            Self::Quick(_, taxid) => Some(taxid),
            _ => None,
        }
    }

    /// Validates every k-mer run in this fragment without allocating.
    ///
    /// # Errors
    /// Returns [`HitListError::InvalidLca`] with the column-relative byte offset
    /// of the first malformed run.
    #[inline]
    pub fn check(&self) -> Result<(), HitListError> {
        match self {
            Self::Single(_, read) => read.check(),
            Self::Paired((_, first), (_, second)) => {
                first.check()?;
                second.check()
            }
            Self::Quick(_, _) => Ok(()),
        }
    }

    /// Decodes the borrowed mate slices into owned [`Hits`].
    ///
    /// # Errors
    /// Returns [`HitListError::InvalidLca`] for the first malformed run.
    pub fn to_owned_hits<T>(&self) -> Result<Hits<T>, HitListError> {
        match self {
            Self::Single(len, read) => Ok(Hits::Single(*len, read.parse_owned()?)),
            Self::Paired((first_len, first), (second_len, second)) => Ok(Hits::Paired(
                (*first_len, first.parse_owned()?),
                (*second_len, second.parse_owned()?),
            )),
            Self::Quick(length, taxid) => Ok(Hits::Quick(*length, *taxid)),
        }
    }
}

/// The coupled read-length and k-mer hit-list columns of a Kraken output record.
///
/// Records converted from [`KrakenOutputEntry`](crate::output::KrakenOutputEntry)
/// keep the fifth column unparsed in [`Self::Raw`] alongside its parsed [`ReadLength`]
/// so untouched hit lists stay zero-copy and are written verbatim. Construct or replace
/// hits directly with [`Self::Single`], [`Self::Paired`], or [`Self::Quick`] without
/// encoding them as text first; single vs. paired parity is enforced by construction.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Hits<T = Vec<u8>> {
    /// Parsed read length(s) paired with unparsed raw bytes of the hit-list column.
    Raw(ReadLength, T),
    /// A single read's length and decoded k-mer runs.
    Single(u64, LcaList),
    /// The first and second mates' lengths and decoded k-mer runs, respectively.
    Paired((u64, LcaList), (u64, LcaList)),
    /// Read length(s) and quick-mode summary (`<taxid>:Q`) covering the whole fragment.
    Quick(ReadLength, Taxid),
}

impl<T> Hits<T> {
    /// Parses a hit-list column according to `length` into decoded [`Hits`].
    ///
    /// # Errors
    /// Returns [`HitListError`] for mate-separator mismatches or malformed k-mer runs.
    #[inline]
    pub fn parse(length: ReadLength, hits: &[u8]) -> Result<Self, HitListError> {
        RawHits::split(length, hits)?.to_owned_hits()
    }

    /// Returns the single or paired read length in base pairs.
    #[inline]
    pub const fn length(&self) -> ReadLength {
        match self {
            Self::Raw(length, _) | Self::Quick(length, _) => *length,
            Self::Single(len, _) => ReadLength::Single(*len),
            Self::Paired((first, _), (second, _)) => ReadLength::Paired(*first, *second),
        }
    }

    /// Returns `true` for a paired-end fragment.
    #[inline]
    pub const fn is_paired(&self) -> bool {
        self.length().is_paired()
    }

    /// Returns `true` if the hit-list column still holds unparsed raw bytes.
    #[inline]
    pub const fn is_raw(&self) -> bool {
        matches!(self, Self::Raw(_, _))
    }

    /// Returns `true` if this fragment holds a typed quick-mode summary (`<taxid>:Q`).
    #[inline]
    pub const fn is_quick(&self) -> bool {
        matches!(self, Self::Quick(_, _))
    }

    /// Returns the taxonomy ID when this fragment is [`Self::Quick`].
    #[inline]
    pub const fn quick_taxid(&self) -> Option<Taxid> {
        match *self {
            Self::Quick(_, taxid) => Some(taxid),
            _ => None,
        }
    }

    /// Borrows the raw hit-list storage when this fragment is [`Self::Raw`].
    #[inline]
    pub const fn as_raw(&self) -> Option<&T> {
        match self {
            Self::Raw(_, raw) => Some(raw),
            _ => None,
        }
    }

    /// Borrows raw storage without copying. For decoded variants (`Single`/`Paired`),
    /// clones the [`LcaList`]s.
    #[inline]
    pub fn as_ref(&self) -> Hits<&T> {
        match self {
            Self::Raw(length, raw) => Hits::Raw(*length, raw),
            Self::Single(len, list) => Hits::Single(*len, list.clone()),
            Self::Paired((first_len, first), (second_len, second)) => {
                Hits::Paired((*first_len, first.clone()), (*second_len, second.clone()))
            }
            Self::Quick(length, taxid) => Hits::Quick(*length, *taxid),
        }
    }

    /// Borrows raw storage through one level of dereference.
    /// For decoded variants (`Single`/`Paired`), clones the [`LcaList`]s.
    #[inline]
    pub fn as_deref(&self) -> Hits<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_raw(Deref::deref)
    }

    /// Converts raw storage to copy-on-write without copying decoded hit lists.
    #[inline]
    pub fn into_cow<'a>(self) -> Hits<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        self.map_raw(IntoCow::into_cow)
    }

    #[inline]
    pub(super) fn map_raw<U>(self, map: impl FnOnce(T) -> U) -> Hits<U> {
        match self {
            Self::Raw(length, raw) => Hits::Raw(length, map(raw)),
            Self::Single(len, list) => Hits::Single(len, list),
            Self::Paired(first, second) => Hits::Paired(first, second),
            Self::Quick(length, taxid) => Hits::Quick(length, taxid),
        }
    }

    #[inline]
    pub(super) fn try_map_raw<U, E>(
        self,
        map: impl FnOnce(T) -> Result<U, E>,
    ) -> Result<Hits<U>, E> {
        Ok(match self {
            Self::Raw(length, raw) => Hits::Raw(length, map(raw)?),
            Self::Single(len, list) => Hits::Single(len, list),
            Self::Paired(first, second) => Hits::Paired(first, second),
            Self::Quick(length, taxid) => Hits::Quick(length, taxid),
        })
    }
}

impl<T: AsBytes> Hits<T> {
    /// Decodes [`Self::Raw`] in place into [`Self::Single`], [`Self::Paired`], or
    /// [`Self::Quick`]. Already-decoded variants are returned unchanged.
    ///
    /// # Errors
    /// Returns [`HitListError`] for mate-separator mismatches or malformed k-mer runs.
    pub fn decode(&mut self) -> Result<&mut Self, HitListError> {
        if let Self::Raw(length, raw) = self {
            *self = Self::parse(*length, raw.as_bytes())?;
        }
        Ok(self)
    }

    /// Validates raw hits against their paired/single length without allocating.
    /// Decoded variants are valid by construction.
    ///
    /// # Errors
    /// Returns [`HitListError`] for mate-separator mismatches or malformed k-mer runs.
    pub fn check(&self) -> Result<(), HitListError> {
        match self {
            Self::Raw(length, raw) => RawHits::split(*length, raw.as_bytes())?.check(),
            Self::Single(_, _) | Self::Paired(_, _) | Self::Quick(_, _) => Ok(()),
        }
    }

    #[inline]
    pub(super) fn effective_quick_taxid(&self) -> Option<Taxid> {
        match self {
            Self::Raw(_, raw) => parse_quick_taxid(raw.as_bytes()),
            Self::Quick(_, taxid) => Some(*taxid),
            Self::Single(_, _) | Self::Paired(_, _) => None,
        }
    }
}

#[inline]
pub(crate) fn parse_quick_taxid(hits: &[u8]) -> Option<Taxid> {
    let [id @ .., b':', b'Q'] = hits else {
        return None;
    };
    Taxid::parse(id).ok()
}

// Splits a hit list on a stand-alone `|:|` mate separator (bounded by start/end or ASCII space).
// Examples:
// - `b"2:1 |:| 0:1"` -> `(RawLcaList(b"2:1"), Some(RawLcaList(b"0:1") at offset 8))`
// - `b"|:| A:1"`     -> `(RawLcaList(b""), Some(RawLcaList(b"A:1") at offset 4))`
// - `b"2:1|:|0:1"`   -> `(RawLcaList(b"2:1|:|0:1"), None)` (not space-delimited)
// Preserves the second mate's byte start offset within `hits` so error offsets stay column-relative.
fn split_mates(hits: &[u8]) -> Result<(RawLcaList<'_>, Option<RawLcaList<'_>>), HitListError> {
    let mut pair = (RawLcaList::new(hits), None);
    for pipe in memchr_iter(b'|', hits) {
        // SAFETY: `memchr_iter` yielded `pipe < hits.len()`.
        let (left, suffix) = unsafe { hits.split_at_unchecked(pipe) };
        let left = match left {
            [] => left,
            [read @ .., b' '] => read,
            _ => continue,
        };
        let (right, right_offset) = match suffix {
            b"|:|" => (b"".as_slice(), pipe + 3),
            [b'|', b':', b'|', b' ', read @ ..] => (read, pipe + 4),
            _ => continue,
        };
        // Reject a second `|:|` separator in the same hit list.
        if pair.1.is_some() {
            return Err(HitListError::UnexpectedMateSeparator);
        }
        pair = (
            RawLcaList::new(left),
            Some(RawLcaList::from_mate_slice(right, right_offset)),
        );
    }
    Ok(pair)
}

#[cfg(test)]
mod tests {
    use std::str::FromStr;

    use super::{Hits, RawHits, ReadLength};
    use crate::output::error::{HitListError, KrakenOutputError};
    use crate::output::Lca;
    use crate::Taxid;

    #[test]
    fn empty_mates_and_zero_zero_mates_parse_uniformly_as_empty_lists() {
        let len = ReadLength::Paired(17, 23);
        for (hits, left, right) in [
            (
                b"|:| A:1".as_slice(),
                None,
                Some(Lca::ambiguous(1).unwrap()),
            ),
            (b"A:1 |:|", Some(Lca::ambiguous(1).unwrap()), None),
            (b"|:|", None, None),
            (b"0:0 |:| A:1", None, Some(Lca::ambiguous(1).unwrap())),
            (b"0:0 |:| 0:0", None, None),
            (b"0:0", None, None),
        ] {
            let split = RawHits::split(len, hits).unwrap();
            assert_eq!(split.length(), len);
            assert!(split.is_paired());
            assert_eq!(split.check(), Ok(()));
            let Hits::Paired((first_len, first), (second_len, second)) =
                split.to_owned_hits::<&[u8]>().unwrap()
            else {
                panic!("expected both mates for {hits:?}");
            };
            assert_eq!((first_len, second_len), (17, 23));
            assert_eq!(&first[..], left.as_slice());
            assert_eq!(&second[..], right.as_slice());
        }
    }

    #[test]
    fn quick_mode_preserves_length_and_quick_taxid() {
        let len = ReadLength::Paired(98, 94);
        let raw = RawHits::split(len, b"562:Q").unwrap();
        assert_eq!(raw.length(), len);
        assert!(raw.is_paired());
        assert!(raw.is_quick());
        assert_eq!(raw.quick_taxid(), Some(Taxid::new(562)));
        assert_eq!(raw.check(), Ok(()));
        assert_eq!(
            Hits::<&[u8]>::parse(len, b"562:Q").unwrap(),
            Hits::Quick(len, Taxid::new(562))
        );
    }

    #[test]
    fn invalid_lengths_are_rejected_and_leading_zeros_are_accepted() {
        for length in [
            b"".as_slice(),
            b"|",
            b"12|",
            b"12|1|2",
            b"18446744073709551616",
        ] {
            assert_eq!(
                ReadLength::parse(length),
                Err(KrakenOutputError::InvalidLength)
            );
        }
        assert_eq!(
            ReadLength::from_str("007|42"),
            Ok(ReadLength::Paired(7, 42))
        );
    }

    #[test]
    fn single_mate_separator_and_repeated_separator_are_rejected() {
        assert_eq!(
            RawHits::split(ReadLength::Single(12), b"2:1 |:| 0:1"),
            Err(HitListError::UnexpectedMateSeparator)
        );
        assert_eq!(
            RawHits::split(ReadLength::Paired(12, 12), b"|:| |:|"),
            Err(HitListError::UnexpectedMateSeparator)
        );
        assert_eq!(
            RawHits::split(ReadLength::Paired(12, 12), b"2:1"),
            Err(HitListError::MissingMateSeparator)
        );
        assert_eq!(
            RawHits::split(ReadLength::Paired(12, 8), b"2:1|:|0:1"),
            Err(HitListError::MissingMateSeparator)
        );
    }

    #[test]
    fn invalid_run_offset_is_relative_to_the_hitlist_column() {
        let hitlist = b"2:1 |:|  A:3 wrong";
        assert_eq!(&hitlist[13..], b"wrong");
        let len = ReadLength::Paired(12, 8);
        assert_eq!(
            Hits::<&[u8]>::parse(len, hitlist),
            Err(HitListError::InvalidLca { offset: 13 })
        );
        let raw = RawHits::split(len, hitlist).unwrap();
        assert_eq!(raw.check(), Err(HitListError::InvalidLca { offset: 13 }));
        let RawHits::Paired(_, (_, second)) = raw else {
            panic!("expected paired hits");
        };
        assert_eq!(
            second.lcas().collect::<Result<Vec<_>, _>>(),
            Err(HitListError::InvalidLca { offset: 13 })
        );
    }
}
