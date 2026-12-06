use std::iter;

use memchr::memmem;

use super::{Ends, Lcas, ReadLength};
use crate::error::HitListError;

/// The evidence Kraken reported for a read or read pair.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ReadEvidence<'a> {
    /// Each read's length and k-mer mappings.
    Hits(Ends<ReadHits<'a>>),
    /// Quick mode reported the classification without k-mer counts.
    Quick(ReadLength),
    /// Kraken reported zero k-mers for the entire input (`0:0`).
    Empty(ReadLength),
}

impl<'a> ReadEvidence<'a> {
    pub(super) fn parse(
        lengths: &ReadLength,
        taxid: &str,
        hits: &'a [u8],
    ) -> Result<Self, HitListError> {
        if hits == b"0:0" {
            return Ok(Self::Empty(lengths.clone()));
        }
        if hits.strip_suffix(b":Q") == Some(taxid.as_bytes()) {
            return Ok(Self::Quick(lengths.clone()));
        }

        let mut borders = token_offsets(hits, b"|:|");
        match (lengths, borders.next()) {
            (Ends::Single(length), None) => Ok(Self::Hits(Ends::Single(ReadHits {
                length: *length,
                hits,
            }))),
            (Ends::Paired(_, _), None) => Err(HitListError::MissingMateSeparator),
            (Ends::Paired(first, second), Some(pos)) if borders.next().is_none() => {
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
                Ok(Self::Hits(Ends::Paired(
                    ReadHits {
                        length: *first,
                        hits: left,
                    },
                    ReadHits {
                        length: *second,
                        hits: right,
                    },
                )))
            }
            _ => Err(HitListError::UnexpectedMateSeparator),
        }
    }
}

/// The base-pair length and k-mer mappings of one read.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ReadHits<'a> {
    length: u64,
    hits: &'a [u8],
}

impl<'a> ReadHits<'a> {
    /// The length of this read in base pairs.
    pub fn length(&self) -> u64 {
        self.length
    }

    /// Parses one mapping per iteration, in input order across all reading frames.
    /// An invalid token yields an error at its byte offset within this read's hit list.
    pub fn lcas(&self) -> Lcas<'a> {
        Lcas::new(self.hits, 0)
    }

    /// Iterates over reading frames in input order, preserving empty frames.
    /// Each frame yields its own iterator over mappings. Untranslated hits form one frame.
    pub fn frames(&self) -> impl Iterator<Item = Lcas<'a>> + 'a {
        let hits = self.hits;
        let mut start = 0;
        token_offsets(hits, b"-:-")
            .chain(iter::once(hits.len()))
            .map(move |end| {
                // SAFETY: end is the next standalone frame marker or the column end.
                // The preceding marker ended at start, so start <= end <= hits.len().
                let frame = unsafe { hits.get_unchecked(start..end) };
                let lcas = Lcas::new(frame, start);
                if end < hits.len() {
                    start = end + 3;
                }
                lcas
            })
    }
}

fn token_offsets<'a>(hits: &'a [u8], marker: &'static [u8; 3]) -> impl Iterator<Item = usize> + 'a {
    memmem::find_iter(hits, marker).filter(move |&pos| {
        // SAFETY: the three marker bytes are in hits. At either endpoint,
        // short-circuiting excludes the neighboring byte before it is read.
        unsafe {
            (pos == 0 || *hits.get_unchecked(pos - 1) == b' ')
                && (pos + 3 == hits.len() || *hits.get_unchecked(pos + 3) == b' ')
        }
    })
}

#[cfg(test)]
mod tests {
    use super::{Ends, ReadEvidence};
    use crate::error::HitListError;

    #[test]
    fn empty_mates_keep_their_lengths() {
        for (hits, expected) in [
            (b"|:| A:1".as_slice(), (0, 1)),
            (b"A:1 |:|", (1, 0)),
            (b"|:|", (0, 0)),
        ] {
            let ReadEvidence::Hits(Ends::Paired(first, second)) =
                ReadEvidence::parse(&Ends::Paired(17, 23), "0", hits).unwrap()
            else {
                panic!("expected both mates");
            };
            assert_eq!((first.length(), second.length()), (17, 23));
            assert_eq!((first.lcas().count(), second.lcas().count()), expected);
        }
    }

    #[test]
    fn pair_wide_results_preserve_both_lengths() {
        let pair = Ends::Paired(98, 94);
        assert_eq!(
            ReadEvidence::parse(&pair, "562", b"562:Q"),
            Ok(ReadEvidence::Quick(pair.clone()))
        );
        assert_eq!(
            ReadEvidence::parse(&pair, "0", b"0:0"),
            Ok(ReadEvidence::Empty(pair))
        );
    }

    #[test]
    fn single_mate_separator_and_repeated_pair_separator_are_rejected() {
        assert_eq!(
            ReadEvidence::parse(&Ends::Single(12), "2", b"2:1 |:| 0:1"),
            Err(HitListError::UnexpectedMateSeparator)
        );
        assert_eq!(
            ReadEvidence::parse(&Ends::Paired(12, 12), "2", b"|:| |:|"),
            Err(HitListError::UnexpectedMateSeparator)
        );
        assert_eq!(
            ReadEvidence::parse(&Ends::Paired(12, 12), "2", b"2:1"),
            Err(HitListError::MissingMateSeparator)
        );
    }

    #[test]
    fn frame_iteration_preserves_empty_frames_and_mate_relative_error_offsets() {
        let hits = super::ReadHits {
            length: 40,
            hits: b"-:- 562:3 -:- -:- 562:x -:-",
        };
        let mut frames = hits.frames();
        assert_eq!(frames.next().unwrap().next(), None);
        assert_eq!(
            frames.next().unwrap().next().unwrap().unwrap().kmer_count(),
            3
        );
        assert_eq!(frames.next().unwrap().next(), None);
        assert_eq!(
            frames.next().unwrap().next(),
            Some(Err(HitListError::InvalidLca { offset: 18 }))
        );
        assert_eq!(frames.next().unwrap().next(), None);
        assert!(frames.next().is_none());
    }
}
