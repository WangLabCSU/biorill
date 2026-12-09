use std::fmt;
use std::sync::Arc;

use memchr::memchr_iter;

use super::lca_list::is_zero_kmer_mate;
use super::{parse_decimal, Lca, LcaList};
use crate::output::error::HitListError;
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

    pub(crate) fn parse(bytes: &[u8]) -> Result<Self, HitListError> {
        let mut lengths = bytes
            .splitn(2, |&b| b == b'|')
            .map(|n| parse_decimal(n).ok_or(HitListError::InvalidLength));
        let first = lengths.next().expect("splitn(2) yields a first field")?;
        match lengths.next().transpose()? {
            None => Ok(Self::Single(first)),
            Some(second) => Ok(Self::Paired(first, second)),
        }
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

/// The per-read lengths and k-mer hits for one fragment in Kraken output.
///
/// Detailed output carries one [`ReadHits`] per read (`Single` or `Paired`).
/// Quick mode (`--quick`) applies a single `<taxid>:Q` result to the entire fragment.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum FragmentHits {
    /// A single read with decoded k-mer hits.
    Single(ReadHits),
    /// The first and second mates, respectively, each with decoded k-mer hits.
    Paired(ReadHits, ReadHits),
    /// Quick-mode summary (`<taxid>:Q`) covering the whole single or paired fragment.
    Quick {
        /// Base-pair length of the single read or read pair.
        length: ReadLength,
        /// Taxonomy ID before `:Q` (`0` for unclassified).
        taxid: Taxid,
    },
}

impl FragmentHits {
    /// Creates detailed hits for a single read.
    #[inline]
    pub fn single(read: ReadHits) -> Self {
        Self::Single(read)
    }

    /// Creates detailed hits for a paired-end fragment in mate order.
    #[inline]
    pub fn paired(first: ReadHits, second: ReadHits) -> Self {
        Self::Paired(first, second)
    }

    /// Creates a quick-mode fragment result (`<taxid>:Q`).
    #[inline]
    pub const fn quick(length: ReadLength, taxid: Taxid) -> Self {
        Self::Quick { length, taxid }
    }

    /// Creates a quick-mode result for a single read of `length` base pairs.
    #[inline]
    pub const fn quick_single(length: u64, taxid: Taxid) -> Self {
        Self::Quick {
            length: ReadLength::Single(length),
            taxid,
        }
    }

    /// Creates a quick-mode result for a read pair with lengths `first` and `second`.
    #[inline]
    pub const fn quick_paired(first: u64, second: u64, taxid: Taxid) -> Self {
        Self::Quick {
            length: ReadLength::Paired(first, second),
            taxid,
        }
    }

    /// Returns the base-pair length of the single read or read pair.
    #[inline]
    pub const fn lengths(&self) -> ReadLength {
        match self {
            Self::Single(read) => ReadLength::Single(read.length),
            Self::Paired(first, second) => ReadLength::Paired(first.length, second.length),
            Self::Quick { length, .. } => *length,
        }
    }

    /// Returns `true` if the fragment is paired-end.
    #[inline]
    pub const fn is_paired(&self) -> bool {
        self.lengths().is_paired()
    }

    /// Returns `true` if this fragment carries a quick-mode summary (`<taxid>:Q`).
    #[inline]
    pub const fn is_quick(&self) -> bool {
        matches!(self, Self::Quick { .. })
    }

    /// Returns the taxonomy ID from `<taxid>:Q` in quick mode, or `None` for detailed hits.
    #[inline]
    pub const fn quick_taxid(&self) -> Option<Taxid> {
        match *self {
            Self::Quick { taxid, .. } => Some(taxid),
            _ => None,
        }
    }

    pub(crate) fn parse(length: &[u8], hits: &[u8]) -> Result<Self, HitListError> {
        let length = ReadLength::parse(length)?;
        if let Some(taxid) = parse_quick_taxid(hits) {
            return Ok(Self::Quick { length, taxid });
        }
        if hits == b"0:0" {
            return Ok(match length {
                ReadLength::Single(first) => Self::Single(ReadHits::empty(first)),
                ReadLength::Paired(first, second) => {
                    Self::Paired(ReadHits::empty(first), ReadHits::empty(second))
                }
            });
        }

        let (left, right) = split_mates(hits)?;
        match (length, right) {
            (ReadLength::Single(first), None) => Ok(Self::Single(ReadHits::from_list(
                first,
                LcaList::parse(left)?,
            ))),
            (ReadLength::Paired(first, second), Some(right)) => Ok(Self::Paired(
                ReadHits::from_list(first, LcaList::parse(left)?),
                ReadHits::from_list(second, LcaList::parse(right)?),
            )),
            (ReadLength::Single(_), Some(_)) => Err(HitListError::UnexpectedMateSeparator),
            (ReadLength::Paired(_, _), None) => Err(HitListError::MissingMateSeparator),
        }
    }

    /// Validates lengths, mate boundaries, and every k-mer run without allocating.
    /// Returns `Some(quick_taxid)` for quick-mode records or `None` for detailed hits.
    pub(crate) fn check_raw(length: &[u8], hits: &[u8]) -> Result<Option<Taxid>, HitListError> {
        let length = ReadLength::parse(length)?;
        if let Some(taxid) = parse_quick_taxid(hits) {
            return Ok(Some(taxid));
        }
        if hits == b"0:0" {
            return Ok(None);
        }

        let (left, right) = split_mates(hits)?;
        match (length, right) {
            (ReadLength::Single(_), None) => {
                check_mate_hits(left)?;
                Ok(None)
            }
            (ReadLength::Paired(_, _), Some(right)) => {
                check_mate_hits(left)?;
                check_mate_hits(right)?;
                Ok(None)
            }
            (ReadLength::Single(_), Some(_)) => Err(HitListError::UnexpectedMateSeparator),
            (ReadLength::Paired(_, _), None) => Err(HitListError::MissingMateSeparator),
        }
    }
}

/// The base-pair length and decoded k-mer mappings of one read.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ReadHits {
    length: u64,
    hits: Arc<LcaList>,
}

impl ReadHits {
    /// Creates a read with zero k-mer hits (written as `0:0`).
    #[inline]
    pub fn empty(length: u64) -> Self {
        Self {
            length,
            hits: Arc::default(),
        }
    }

    /// Creates a read from a pre-built [`LcaList`].
    #[inline]
    pub fn from_list(length: u64, hits: LcaList) -> Self {
        Self {
            length,
            hits: Arc::new(hits),
        }
    }

    /// Collects the ordered k-mer runs of one read.
    pub fn from_runs(length: u64, runs: impl IntoIterator<Item = Lca>) -> Self {
        Self::from_list(length, LcaList::from_runs(runs))
    }

    /// Collects the k-mer runs of each reading frame, preserving empty frames.
    pub fn from_frames<F: IntoIterator<Item = Lca>>(
        length: u64,
        frames: impl IntoIterator<Item = F>,
    ) -> Self {
        Self::from_list(length, LcaList::from_frames(frames))
    }

    /// Returns the length of this read in base pairs.
    #[inline]
    pub const fn length(&self) -> u64 {
        self.length
    }

    /// Borrows the decoded k-mer runs. A read with zero k-mers has an empty list.
    #[inline]
    pub fn hitlist(&self) -> &LcaList {
        &self.hits
    }
}

fn parse_quick_taxid(hits: &[u8]) -> Option<Taxid> {
    let [id @ .., b':', b'Q'] = hits else {
        return None;
    };
    Taxid::parse(id).ok()
}

fn check_mate_hits(hits: &[u8]) -> Result<(), HitListError> {
    if is_zero_kmer_mate(hits) {
        return Ok(());
    }
    let mut offset = 0;
    for token in hits.split(|&b| b == b' ') {
        match token {
            b"" | b"-:-" => {}
            _ => {
                Lca::parse(token).ok_or(HitListError::InvalidLca { offset })?;
            }
        }
        offset += token.len() + 1;
    }
    Ok(())
}

// Splits a hit list on a stand-alone `|:|` mate separator (bounded by start/end or ASCII space).
// Examples:
// - `b"2:1 |:| 0:1"` -> `(b"2:1", Some(b"0:1"))`
// - `b"|:| A:1"`     -> `(b"", Some(b"A:1"))` (first mate had no runs)
// - `b"2:1|:|0:1"`   -> `(b"2:1|:|0:1", None)` (not space-delimited, so not a separator)
// Strips the single space after `|:|` so error offsets in the second mate start at 0.
fn split_mates(hits: &[u8]) -> Result<(&[u8], Option<&[u8]>), HitListError> {
    let mut pair = (hits, None);
    for pipe in memchr_iter(b'|', hits) {
        // SAFETY: `memchr_iter` yielded `pipe < hits.len()`.
        let (left, suffix) = unsafe { hits.split_at_unchecked(pipe) };
        let left = match left {
            [] => left,
            [read @ .., b' '] => read,
            _ => continue,
        };
        let right = match suffix {
            b"|:|" => b"".as_slice(),
            [b'|', b':', b'|', b' ', read @ ..] => read,
            _ => continue,
        };
        // Reject a second `|:|` separator in the same hit list.
        if pair.1.is_some() {
            return Err(HitListError::UnexpectedMateSeparator);
        }
        pair = (left, Some(right));
    }
    Ok(pair)
}

#[cfg(test)]
mod tests {
    use super::{FragmentHits, ReadHits, ReadLength};
    use crate::output::error::HitListError;
    use crate::output::Lca;
    use crate::Taxid;

    #[test]
    fn constructed_frames_preserve_empty_frames_and_marked_runs() {
        let run = Lca::marked_taxon(Taxid::new(562), 13).unwrap();
        let read = ReadHits::from_frames(98, [vec![], vec![run], vec![]]);
        let frames: Vec<_> = read.hitlist().frames().collect();
        assert_eq!(read.length(), 98);
        assert_eq!(frames, [&[][..], std::slice::from_ref(&run), &[]]);
    }

    #[test]
    fn empty_mates_and_zero_zero_mates_parse_uniformly_as_empty_lists() {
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
            let FragmentHits::Paired(first, second) = FragmentHits::parse(b"17|23", hits).unwrap()
            else {
                panic!("expected both mates for {hits:?}");
            };
            assert_eq!((first.length(), second.length()), (17, 23));
            assert_eq!(&first.hitlist()[..], left.as_slice());
            assert_eq!(&second.hitlist()[..], right.as_slice());
            assert_eq!(FragmentHits::check_raw(b"17|23", hits), Ok(None));
        }
    }

    #[test]
    fn quick_mode_preserves_lengths_and_quick_taxid() {
        let hits = FragmentHits::parse(b"98|94", b"562:Q").unwrap();
        assert_eq!(
            hits,
            FragmentHits::Quick {
                length: ReadLength::Paired(98, 94),
                taxid: Taxid::new(562),
            }
        );
        assert!(hits.is_paired());
        assert!(hits.is_quick());
        assert_eq!(hits.quick_taxid(), Some(Taxid::new(562)));
        assert_eq!(
            FragmentHits::check_raw(b"98|94", b"562:Q"),
            Ok(Some(Taxid::new(562)))
        );
    }

    #[test]
    fn invalid_lengths_fail_even_for_pair_wide_results() {
        for length in [
            b"".as_slice(),
            b"|",
            b"12|",
            b"12|1|2",
            b"18446744073709551616",
        ] {
            assert_eq!(
                FragmentHits::parse(length, b"0:0"),
                Err(HitListError::InvalidLength)
            );
            assert_eq!(
                FragmentHits::parse(length, b"2:Q"),
                Err(HitListError::InvalidLength)
            );
        }
    }

    #[test]
    fn single_mate_separator_and_repeated_pair_separator_are_rejected() {
        assert_eq!(
            FragmentHits::parse(b"12", b"2:1 |:| 0:1"),
            Err(HitListError::UnexpectedMateSeparator)
        );
        assert_eq!(
            FragmentHits::parse(b"12|12", b"|:| |:|"),
            Err(HitListError::UnexpectedMateSeparator)
        );
        assert_eq!(
            FragmentHits::parse(b"12|12", b"2:1"),
            Err(HitListError::MissingMateSeparator)
        );
    }

    #[test]
    fn a_marker_inside_a_run_does_not_separate_mates() {
        assert_eq!(
            FragmentHits::parse(b"12|8", b"2:1|:|0:1"),
            Err(HitListError::MissingMateSeparator)
        );
    }

    #[test]
    fn invalid_run_offset_starts_at_the_second_mate() {
        assert_eq!(
            FragmentHits::parse(b"12|8", b"2:1 |:|  A:3 wrong"),
            Err(HitListError::InvalidLca { offset: 5 })
        );
        assert_eq!(
            FragmentHits::check_raw(b"12|8", b"2:1 |:|  A:3 wrong"),
            Err(HitListError::InvalidLca { offset: 5 })
        );
    }
}
