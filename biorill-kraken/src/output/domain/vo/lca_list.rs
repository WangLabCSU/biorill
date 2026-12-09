use std::fmt;
use std::iter;
use std::ops::Deref;

use super::Lca;
use crate::output::error::HitListError;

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

    pub(super) fn parse(hits: &[u8]) -> Result<Self, HitListError> {
        // Kraken emits a standalone `0:0` when a read has zero k-mers (e.g. shorter than k).
        if is_zero_kmer_mate(hits) {
            return Ok(Self::default());
        }
        let mut list = Self::default();
        let mut offset = 0;
        for token in hits.split(|&b| b == b' ') {
            match token {
                // Ignore empty slices from consecutive or leading/trailing spaces while
                // still advancing `offset` by 1 for each space byte.
                b"" => {}
                // `-:-` ends the current reading frame in translated search mode.
                b"-:-" => list.frame_ends.push(list.runs.len()),
                _ => list
                    .runs
                    .push(Lca::parse(token).ok_or(HitListError::InvalidLca { offset })?),
            }
            offset += token.len() + 1;
        }
        Ok(list)
    }
}

impl Deref for LcaList {
    type Target = [Lca];

    #[inline]
    fn deref(&self) -> &Self::Target {
        &self.runs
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

// Returns `true` when `hits` contains the single token `0:0` (ignoring surrounding spaces),
// which Kraken writes for a read that produced zero k-mers.
pub(super) fn is_zero_kmer_mate(hits: &[u8]) -> bool {
    let mut non_empty = hits.split(|&b| b == b' ').filter(|token| !token.is_empty());
    matches!((non_empty.next(), non_empty.next()), (Some(b"0:0"), None))
}

#[cfg(test)]
mod tests {
    use super::{Lca, LcaList};
    use crate::output::error::HitListError;
    use crate::Taxid;

    #[test]
    fn parsed_frames_keep_empty_frames_and_run_order() {
        let hits = LcaList::parse(b"-:- 562:3 -:- -:- A:4 -:-").unwrap();
        let expected = [
            Lca::taxon(Taxid::new(562), 3).unwrap(),
            Lca::ambiguous(4).unwrap(),
        ];
        assert_eq!(&hits[..], &expected);
        assert_eq!(
            hits.frames().collect::<Vec<_>>(),
            [&[][..], &expected[..1], &[], &expected[1..], &[]]
        );
        assert_eq!(hits.to_string(), "-:- 562:3 -:- -:- A:4 -:-");
    }

    #[test]
    fn standalone_zero_zero_parses_as_an_empty_list_and_formats_back() {
        let hits = LcaList::parse(b"0:0").unwrap();
        assert!(hits.is_empty());
        assert!(!hits.is_translated());
        assert_eq!(hits.to_string(), "0:0");
    }

    #[test]
    fn invalid_run_offset_counts_spaces_and_frame_markers() {
        assert_eq!(
            LcaList::parse(b"-:- 562:3 -:- -:- 562:x"),
            Err(HitListError::InvalidLca { offset: 18 })
        );
    }
}
