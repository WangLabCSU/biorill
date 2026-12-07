use std::iter;

use memchr::memmem;

use super::Lcas;

/// A borrowed list of k-mer mappings for one read.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct LcaList<'a> {
    hits: &'a [u8],
}

impl<'a> LcaList<'a> {
    /// Borrows the hit list for one read. Mappings are parsed during iteration.
    pub fn new(hits: &'a [u8]) -> Self {
        Self { hits }
    }

    /// Returns the bytes of this read's hit list, including any frame separators.
    #[inline]
    pub fn as_bytes(&self) -> &'a [u8] {
        self.hits
    }

    /// Yields one mapping per run of consecutive k-mers across all reading frames.
    /// A malformed run yields an error at its byte offset in this read's list.
    pub fn lcas(&self) -> Lcas<'a> {
        Lcas::new(self.hits, 0)
    }

    /// Yields the mappings of each reading frame in order, including empty frames.
    /// Without frame separators, the whole list forms one frame.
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

pub(super) fn token_offsets<'a>(
    hits: &'a [u8],
    marker: &'static [u8; 3],
) -> impl Iterator<Item = usize> + 'a {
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
    use super::LcaList;
    use crate::error::HitListError;

    #[test]
    fn frame_iteration_preserves_empty_frames_and_mate_relative_error_offsets() {
        let hits = LcaList::new(b"-:- 562:3 -:- -:- 562:x -:-");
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
