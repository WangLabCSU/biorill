use std::iter::FusedIterator;
use std::str;

use memchr::memchr;

use crate::error::HitListError;

/// The mapping shared by a run of consecutive k-mers.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Mapping<'a> {
    /// A taxonomy ID in decimal notation.
    Taxon(&'a str),
    /// The k-mers contain an ambiguous nucleotide (`A`).
    Ambiguous,
    /// The k-mers have no database hit (`0`).
    NoHit,
}

/// A run of consecutive k-mers with the same mapping.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Lca<'a> {
    mapping: Mapping<'a>,
    kmer_count: u64,
    marked_unique: bool,
}

impl<'a> Lca<'a> {
    /// The mapping Kraken reported for these k-mers.
    pub fn mapping(&self) -> &Mapping<'a> {
        &self.mapping
    }

    /// The number of k-mers in the run.
    pub fn kmer_count(&self) -> u64 {
        self.kmer_count
    }

    /// Whether Kraken prefixed the taxonomy ID with its unique-minimizer marker (`*`).
    pub fn is_marked_unique(&self) -> bool {
        self.marked_unique
    }

    fn parse(token: &'a [u8]) -> Option<Self> {
        let colon = memchr(b':', token)?;
        // SAFETY: memchr found the colon in token, so both sides lie in token.
        let (label, count) = unsafe {
            (
                token.get_unchecked(..colon),
                token.get_unchecked(colon + 1..),
            )
        };
        let (mapping, marked_unique) = match label {
            b"A" => (Mapping::Ambiguous, false),
            b"0" => (Mapping::NoHit, false),
            _ => {
                let (id, marked) = match label {
                    [b'*', id @ ..] => (id, true),
                    id => (id, false),
                };
                if !matches!(id.first(), Some(b'1'..=b'9')) || !id.iter().all(u8::is_ascii_digit) {
                    return None;
                }
                // SAFETY: the ID is nonempty and each byte is an ASCII digit.
                (
                    Mapping::Taxon(unsafe { str::from_utf8_unchecked(id) }),
                    marked,
                )
            }
        };
        if count.is_empty() {
            return None;
        }
        let mut kmer_count = 0u64;
        for &byte in count {
            if !byte.is_ascii_digit() {
                return None;
            }
            kmer_count = kmer_count
                .checked_mul(10)?
                .checked_add(u64::from(byte - b'0'))?;
        }
        Some(Self {
            mapping,
            kmer_count,
            marked_unique,
        })
    }
}

/// An iterator over the k-mer mappings of a read or reading frame.
pub struct Lcas<'a> {
    remaining: &'a [u8],
    offset: usize,
}

impl<'a> Lcas<'a> {
    pub(super) fn new(remaining: &'a [u8], offset: usize) -> Self {
        Self { remaining, offset }
    }
}

impl<'a> Iterator for Lcas<'a> {
    type Item = Result<Lca<'a>, HitListError>;

    fn next(&mut self) -> Option<Self::Item> {
        while !self.remaining.is_empty() {
            let bytes = self.remaining;
            let offset = self.offset;
            let token = if let Some(space) = memchr(b' ', bytes) {
                // SAFETY: memchr found an in-bounds delimiter. Consume it and
                // keep the remainder for the next call, including after errors.
                unsafe {
                    self.remaining = bytes.get_unchecked(space + 1..);
                    self.offset += space + 1;
                    bytes.get_unchecked(..space)
                }
            } else {
                self.remaining = &[];
                bytes
            };
            if !token.is_empty() && token != b"-:-" {
                return Some(Lca::parse(token).ok_or(HitListError::InvalidLca { offset }));
            }
        }
        None
    }
}

impl FusedIterator for Lcas<'_> {}

#[cfg(test)]
mod tests {
    use super::{Lcas, Mapping};
    use crate::error::HitListError;

    #[test]
    fn the_example_hit_list_decodes_to_five_runs() {
        let runs = Lcas::new(b"562:13 561:4 A:31 0:1 562:3", 0)
            .map(|run| {
                let run = run.unwrap();
                (run.mapping, run.kmer_count)
            })
            .collect::<Vec<_>>();
        assert_eq!(
            runs,
            [
                (Mapping::Taxon("562"), 13),
                (Mapping::Taxon("561"), 4),
                (Mapping::Ambiguous, 31),
                (Mapping::NoHit, 1),
                (Mapping::Taxon("562"), 3)
            ]
        );
    }

    #[test]
    fn invalid_counts_and_mappings_fail_at_the_current_token() {
        for invalid in [
            "562:x",
            "562:+1",
            "562:",
            ":1",
            "562:18446744073709551616",
            "bad:3",
            "562:3:1",
        ] {
            let text = format!("2:1 {invalid} A:4");
            let mut it = Lcas::new(text.as_bytes(), 0);
            assert_eq!(it.next().unwrap().unwrap().kmer_count(), 1);
            assert_eq!(it.next(), Some(Err(HitListError::InvalidLca { offset: 4 })));
            assert_eq!(it.next().unwrap().unwrap().mapping(), &Mapping::Ambiguous);
        }
    }

    #[test]
    fn marked_taxon_borrows_its_decimal_id() {
        let input = b"*562:18446744073709551615";
        let run = Lcas::new(input, 0).next().unwrap().unwrap();
        assert!(run.is_marked_unique());
        let Mapping::Taxon(id) = run.mapping() else {
            panic!("expected a taxon")
        };
        assert_eq!(*id, "562");
        assert_eq!(id.as_ptr(), input[1..].as_ptr());
        assert_eq!(run.kmer_count(), u64::MAX);
    }
}
