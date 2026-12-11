use std::fmt;
use std::iter;
use std::ops::Deref;
use std::str::FromStr;
use std::sync::LazyLock;

use memchr::memchr;
use memchr::memmem::Finder;

use super::Lca;
use crate::output::error::HitListError;

/// A borrowed, unparsed k-mer hit list for one read.
///
/// Iterate k-mer runs without allocating using [`Self::lcas`] or reading frames
/// using [`Self::frames`], validate every run with [`Self::check`], or decode into
/// an owned [`LcaList`] with [`Self::parse_owned`].
#[derive(Clone, Copy)]
pub struct RawLcaList<'a> {
    bytes: &'a [u8],
    // Byte offset of `bytes` within the enclosing hit-list column (0 for standalone slices,
    // single reads, and mate 1; right mate's column start offset for mate 2).
    base_offset: usize,
}

impl<'a> RawLcaList<'a> {
    /// Borrows a raw hit list for one read without parsing or allocating.
    #[inline]
    pub const fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            base_offset: 0,
        }
    }

    #[inline]
    pub(super) const fn from_mate_slice(bytes: &'a [u8], base_offset: usize) -> Self {
        Self { bytes, base_offset }
    }

    /// Returns the underlying raw hit-list bytes of this read.
    #[inline]
    pub const fn as_bytes(&self) -> &'a [u8] {
        self.bytes
    }

    /// Returns `true` when this read has no k-mer runs and no reading-frame markers
    /// (empty, spaces only, or a standalone `0:0`).
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.bytes.iter().all(|&b| b == b' ') || is_zero_kmer_mate(self.bytes)
    }

    /// Returns `true` when this hit list contains translated reading-frame markers (`-:-`).
    #[inline]
    pub fn is_translated(&self) -> bool {
        find_frame_sep(self.bytes).is_some()
    }

    /// Yields each k-mer run across all reading frames in input order without allocating.
    ///
    /// A standalone `0:0` yields an empty iterator. A malformed token yields
    /// [`HitListError::InvalidLca`] with its byte offset in the hit-list column
    /// (or in `self.as_bytes()` for standalone slices).
    #[inline]
    pub fn lcas(&self) -> LcaIter<'a> {
        if self.bytes.is_empty() || is_zero_kmer_mate(self.bytes) {
            return LcaIter::empty();
        }
        LcaIter {
            tokens: TokenIter::new(self.bytes, self.base_offset),
        }
    }

    /// Yields one [`LcaIter`] per reading frame in input order, including empty frames,
    /// without allocating.
    ///
    /// A list without `-:-` markers (including a standalone `0:0`) yields one frame.
    #[inline]
    pub fn frames(&self) -> impl Iterator<Item = LcaIter<'a>> + 'a {
        if self.bytes.is_empty() || is_zero_kmer_mate(self.bytes) {
            FrameIter {
                remaining: b"",
                base_offset: self.base_offset,
                finished: false,
            }
        } else {
            FrameIter {
                remaining: self.bytes,
                base_offset: self.base_offset,
                finished: false,
            }
        }
    }

    /// Validates every k-mer run in this hit list without allocating.
    ///
    /// # Errors
    /// Returns [`HitListError::InvalidLca`] for the first malformed run.
    #[inline]
    pub fn check(&self) -> Result<(), HitListError> {
        for run in self.lcas() {
            run?;
        }
        Ok(())
    }

    /// Decodes this hit list into an owned [`LcaList`], preserving reading-frame boundaries.
    ///
    /// # Errors
    /// Returns [`HitListError::InvalidLca`] for the first malformed run.
    pub fn parse_owned(&self) -> Result<LcaList, HitListError> {
        if self.bytes.is_empty() || is_zero_kmer_mate(self.bytes) {
            return Ok(LcaList::new());
        }
        let mut runs = Vec::with_capacity((self.bytes.len() / 6).max(1));
        let mut frame_ends = Vec::new();
        for (offset, token) in TokenIter::new(self.bytes, self.base_offset) {
            if token == b"-:-" {
                frame_ends.push(runs.len());
            } else {
                runs.push(Lca::parse(token).ok_or(HitListError::InvalidLca { offset })?);
            }
        }
        Ok(LcaList { runs, frame_ends })
    }
}

impl PartialEq for RawLcaList<'_> {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.bytes == other.bytes
    }
}

impl Eq for RawLcaList<'_> {}

impl fmt::Debug for RawLcaList<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_tuple("RawLcaList").field(&self.bytes).finish()
    }
}

/// Zero-allocation iterator over the k-mer runs of one read or reading frame.
#[derive(Clone, Debug)]
pub struct LcaIter<'a> {
    tokens: TokenIter<'a>,
}

impl<'a> LcaIter<'a> {
    #[inline]
    const fn empty() -> Self {
        Self {
            tokens: TokenIter::new(b"", 0),
        }
    }
}

impl Iterator for LcaIter<'_> {
    type Item = Result<Lca, HitListError>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        for (offset, token) in &mut self.tokens {
            if token == b"-:-" {
                continue;
            }
            return Some(Lca::parse(token).ok_or(HitListError::InvalidLca { offset }));
        }
        None
    }
}

/// The decoded k-mer runs of one read, in input order.
/// Index or iterate the slice directly, or use [`Self::frames`] for translated reads.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct LcaList {
    runs: Vec<Lca>,
    // Each "-:-" ends a frame at the current run count. Consecutive markers
    // have the same end and represent empty frames.
    frame_ends: Vec<usize>,
}

impl LcaList {
    /// Creates an empty hit list representing a read with zero k-mers.
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    /// Collects the ordered k-mer runs of one read without reading-frame separators.
    pub fn from_runs(runs: impl IntoIterator<Item = Lca>) -> Self {
        Self {
            runs: runs.into_iter().collect(),
            frame_ends: Vec::new(),
        }
    }

    /// Collects the k-mer runs of each reading frame, preserving empty frames.
    pub fn from_frames<F: IntoIterator<Item = Lca>>(frames: impl IntoIterator<Item = F>) -> Self {
        let mut list = Self::default();
        let mut frames = frames.into_iter();
        if let Some(first) = frames.next() {
            list.runs.extend(first);
        }
        for frame in frames {
            list.frame_ends.push(list.runs.len());
            list.runs.extend(frame);
        }
        list
    }

    /// Parses one read's space-separated k-mer hit list into an owned [`LcaList`].
    ///
    /// A standalone `0:0` parses as an empty list. Translated `-:-` frame markers
    /// are preserved and exposed through [`Self::frames`].
    ///
    /// # Errors
    /// Returns [`HitListError::InvalidLca`] for the first malformed run.
    #[inline]
    pub fn parse(hits: &[u8]) -> Result<Self, HitListError> {
        RawLcaList::new(hits).parse_owned()
    }

    /// Appends a k-mer run to the current (last) reading frame.
    #[inline]
    pub fn push(&mut self, run: Lca) {
        self.runs.push(run);
    }

    /// Starts a new translated reading frame (`-:-`) after the runs pushed so far.
    #[inline]
    pub fn push_frame(&mut self) {
        self.frame_ends.push(self.runs.len());
    }

    /// Removes all k-mer runs and reading-frame markers, retaining allocated capacity.
    #[inline]
    pub fn clear(&mut self) {
        self.runs.clear();
        self.frame_ends.clear();
    }

    /// Borrows all k-mer runs in input order.
    #[inline]
    pub fn as_slice(&self) -> &[Lca] {
        &self.runs
    }

    /// Mutably borrows all k-mer runs in input order without altering frame boundaries.
    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [Lca] {
        &mut self.runs
    }

    /// Borrows the runs of each reading frame, including empty frames.
    /// A list without frame separators yields one frame.
    pub fn frames(&self) -> impl Iterator<Item = &[Lca]> {
        let mut start = 0;
        self.frame_ends
            .iter()
            .copied()
            .chain(iter::once(self.runs.len()))
            .map(move |end| {
                // SAFETY: `frame_ends` is monotonically non-decreasing with every entry
                // `<= self.runs.len()`, and the chain appends `self.runs.len()` at the end,
                // so `0 <= start <= end <= self.runs.len()`.
                let frame = unsafe { self.runs.get_unchecked(start..end) };
                start = end;
                frame
            })
    }

    /// Returns whether this hit list contains translated reading-frame separators (`-:-`).
    #[inline]
    pub fn is_translated(&self) -> bool {
        !self.frame_ends.is_empty()
    }
}

impl Deref for LcaList {
    type Target = [Lca];

    #[inline]
    fn deref(&self) -> &Self::Target {
        &self.runs
    }
}

impl FromStr for LcaList {
    type Err = HitListError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse(s.as_bytes())
    }
}

impl TryFrom<&[u8]> for LcaList {
    type Error = HitListError;

    #[inline]
    fn try_from(value: &[u8]) -> Result<Self, Self::Error> {
        Self::parse(value)
    }
}

impl fmt::Display for LcaList {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.runs.is_empty() && self.frame_ends.is_empty() {
            return f.write_str("0:0");
        }
        let mut need_space = false;
        for (frame_index, frame) in self.frames().enumerate() {
            if frame_index > 0 {
                if need_space {
                    f.write_str(" ")?;
                }
                f.write_str("-:-")?;
                need_space = true;
            }
            for run in frame {
                if need_space {
                    f.write_str(" ")?;
                }
                write!(f, "{run}")?;
                need_space = true;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
struct TokenIter<'a> {
    remaining: &'a [u8],
    offset: usize,
}

impl<'a> TokenIter<'a> {
    #[inline]
    const fn new(bytes: &'a [u8], base_offset: usize) -> Self {
        Self {
            remaining: bytes,
            offset: base_offset,
        }
    }
}

impl<'a> Iterator for TokenIter<'a> {
    type Item = (usize, &'a [u8]);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while let Some((&b' ', rest)) = self.remaining.split_first() {
            self.remaining = rest;
            self.offset += 1;
        }
        if self.remaining.is_empty() {
            return None;
        }
        let token_offset = self.offset;
        if let Some(space) = memchr(b' ', self.remaining) {
            // SAFETY: `memchr` found `b' '` at `space < self.remaining.len()`, so both
            // `..space` and `space + 1..` (`space + 1 <= self.remaining.len()`) are in bounds.
            let (token, rest) = unsafe {
                (
                    self.remaining.get_unchecked(..space),
                    self.remaining.get_unchecked(space + 1..),
                )
            };
            self.remaining = rest;
            self.offset += space + 1;
            Some((token_offset, token))
        } else {
            let token = self.remaining;
            self.remaining = b"";
            self.offset += token.len();
            Some((token_offset, token))
        }
    }
}

struct FrameIter<'a> {
    remaining: &'a [u8],
    base_offset: usize,
    finished: bool,
}

impl<'a> Iterator for FrameIter<'a> {
    type Item = LcaIter<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }
        if let Some((frame_end, next_start)) = find_frame_sep(self.remaining) {
            let frame_offset = self.base_offset;
            // SAFETY: `find_frame_sep` guarantees `frame_end < next_start <= self.remaining.len()`.
            let (frame, rest) = unsafe {
                (
                    self.remaining.get_unchecked(..frame_end),
                    self.remaining.get_unchecked(next_start..),
                )
            };
            self.remaining = rest;
            self.base_offset += next_start;
            Some(LcaIter {
                tokens: TokenIter::new(frame, frame_offset),
            })
        } else {
            self.finished = true;
            let frame = self.remaining;
            let frame_offset = self.base_offset;
            self.remaining = b"";
            Some(LcaIter {
                tokens: TokenIter::new(frame, frame_offset),
            })
        }
    }
}

// Finds the first standalone `-:-` marker (bounded by start/end or ASCII space),
// returning `(frame_end, next_start)`.
fn find_frame_sep(bytes: &[u8]) -> Option<(usize, usize)> {
    static FINDER: LazyLock<Finder<'static>> = LazyLock::new(|| Finder::new(b"-:-"));
    let mut search_from = 0;
    while let Some(rel) = FINDER.find(
        // SAFETY: `search_from` starts at 0 and only advances to `pos + 3 <= bytes.len()`.
        unsafe { bytes.get_unchecked(search_from..) },
    ) {
        let pos = search_from + rel;
        let left_ok = pos == 0
            // SAFETY: `pos > 0` and `pos < bytes.len()`.
            || unsafe { *bytes.get_unchecked(pos - 1) } == b' ';
        let after = pos + 3;
        let right_ok = after == bytes.len()
            // SAFETY: `after < bytes.len()`.
            || unsafe { *bytes.get_unchecked(after) } == b' ';
        if left_ok && right_ok {
            let next_start = if after < bytes.len() {
                after + 1
            } else {
                after
            };
            return Some((pos, next_start));
        }
        // A standalone `-:-` cannot begin at `pos + 1` (preceded by '-') or `pos + 2`
        // (preceded by ':'), so advancing to `after` never skips a valid marker.
        search_from = after;
    }
    None
}

// Returns `true` when `hits` contains the single token `0:0` (ignoring surrounding spaces),
// which Kraken writes for a read that produced zero k-mers.
fn is_zero_kmer_mate(hits: &[u8]) -> bool {
    let mut tokens = TokenIter::new(hits, 0);
    matches!((tokens.next(), tokens.next()), (Some((_, b"0:0")), None))
}

#[cfg(test)]
mod tests {
    use super::{Lca, LcaList, RawLcaList};
    use crate::output::error::HitListError;
    use crate::Taxid;

    #[test]
    fn parsed_frames_keep_empty_frames_and_run_order() {
        let input = b"-:- 562:3 -:- -:- A:4 -:-";
        let expected = [
            Lca::taxon(Taxid::new(562), 3).unwrap(),
            Lca::ambiguous(4).unwrap(),
        ];
        let raw = RawLcaList::new(input);
        assert!(raw.is_translated());
        assert!(!raw.is_empty());
        assert_eq!(raw.lcas().collect::<Result<Vec<_>, _>>().unwrap(), expected);
        let raw_frames: Vec<Vec<Lca>> = raw
            .frames()
            .map(|frame| frame.collect::<Result<Vec<_>, _>>().unwrap())
            .collect();
        assert_eq!(
            raw_frames,
            vec![
                vec![],
                expected[..1].to_vec(),
                vec![],
                expected[1..].to_vec(),
                vec![],
            ]
        );

        let hits = LcaList::parse(input).unwrap();
        assert_eq!(&hits[..], &expected);
        assert_eq!(
            hits.frames().collect::<Vec<_>>(),
            [&[][..], &expected[..1], &[], &expected[1..], &[]]
        );
        assert_eq!(hits.to_string(), "-:- 562:3 -:- -:- A:4 -:-");
    }

    #[test]
    fn standalone_zero_zero_parses_as_an_empty_list_and_formats_back() {
        let raw = RawLcaList::new(b"0:0");
        assert!(raw.is_empty());
        assert!(!raw.is_translated());
        assert!(raw.lcas().next().is_none());
        assert_eq!(raw.frames().count(), 1);
        assert!(raw.check().is_ok());

        let hits = LcaList::parse(b"0:0").unwrap();
        assert!(hits.is_empty());
        assert!(!hits.is_translated());
        assert_eq!(hits.to_string(), "0:0");
    }

    #[test]
    fn invalid_run_offset_counts_spaces_and_frame_markers() {
        let input = b"-:- 562:3 -:- -:- 562:x";
        assert_eq!(
            LcaList::parse(input),
            Err(HitListError::InvalidLca { offset: 18 })
        );
        let raw = RawLcaList::new(input);
        assert_eq!(raw.check(), Err(HitListError::InvalidLca { offset: 18 }));
        let frame_errors: Vec<_> = raw
            .frames()
            .map(|frame| frame.collect::<Result<Vec<_>, _>>())
            .collect();
        assert_eq!(
            frame_errors[3],
            Err(HitListError::InvalidLca { offset: 18 })
        );
    }

    #[test]
    fn owned_lca_list_supports_in_place_editing() {
        let mut list = LcaList::new();
        list.push(Lca::marked_taxon(Taxid::new(562), 13).unwrap());
        list.push_frame();
        list.push(Lca::no_hit(2).unwrap());
        assert_eq!(list.to_string(), "*562:13 -:- 0:2");

        list.as_mut_slice()[1] = Lca::ambiguous(4).unwrap();
        assert_eq!(list.to_string(), "*562:13 -:- A:4");

        list.clear();
        assert!(list.is_empty());
        assert!(!list.is_translated());
        assert_eq!(list.to_string(), "0:0");
    }
}
