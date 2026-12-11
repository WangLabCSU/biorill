use std::borrow::Cow;
use std::fmt;
use std::ops::Deref;
use std::str;
use std::sync::LazyLock;

use memchr::memmem::FinderRev;
use stringbytes::{AsBytes, IntoCow};

use crate::output::error::KrakenOutputError;
use crate::{Taxid, TaxonTerm};

/// The taxonomy ID and optional name of a Kraken classification.
///
/// Without `--use-names`, Kraken writes only the numeric taxonomy ID, such as `562`.
/// With `--use-names`, Kraken writes `name (taxid ID)`, such as `Bacteria (taxid 2)`.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub struct TaxonLabel<T> {
    taxid: Taxid,
    term: Option<TaxonTerm<T>>,
}

impl<T> TaxonLabel<T> {
    /// Creates a label with only a taxonomy ID and no name.
    #[inline]
    pub fn new(taxid: Taxid) -> Self {
        Self { taxid, term: None }
    }

    /// Creates a label with both a validated taxon name and a taxonomy ID (`name (taxid ID)`).
    #[inline]
    pub fn with_term(term: TaxonTerm<T>, taxid: Taxid) -> Self {
        Self {
            taxid,
            term: Some(term),
        }
    }

    /// Returns the taxonomy ID (`0` for unclassified reads).
    #[inline]
    pub fn taxid(&self) -> Taxid {
        self.taxid
    }

    /// Borrows the validated taxon name preceding `(taxid N)`, when present.
    #[inline]
    pub fn term(&self) -> Option<&TaxonTerm<T>> {
        self.term.as_ref()
    }

    /// Borrows the optional taxon name.
    ///
    /// ```
    /// use biorill_kraken::output::TaxonLabel;
    /// use biorill_kraken::{Taxid, TaxonTerm};
    ///
    /// let term = TaxonTerm::new(String::from("Bacteria"))?;
    /// let label = TaxonLabel::with_term(term, Taxid::new(2));
    /// let (id, name) = label.as_ref().into_parts();
    /// assert_eq!(id, Taxid::new(2));
    /// assert_eq!(name.as_ref().map(|t| t.as_str()), Some("Bacteria"));
    /// # Ok::<(), biorill_kraken::EmptyTermError>(())
    /// ```
    #[inline]
    pub fn as_ref(&self) -> TaxonLabel<&T> {
        TaxonLabel {
            taxid: self.taxid,
            term: self.term.as_ref().map(TaxonTerm::as_ref),
        }
    }

    /// Borrows the optional taxon name through one level of dereference.
    #[inline]
    pub fn as_deref(&self) -> TaxonLabel<&T::Target>
    where
        T: Deref,
    {
        TaxonLabel {
            taxid: self.taxid,
            term: self.term.as_ref().map(TaxonTerm::as_deref),
        }
    }

    /// Converts the optional taxon name to copy-on-write storage.
    #[inline]
    pub fn into_cow<'a>(self) -> TaxonLabel<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        TaxonLabel {
            taxid: self.taxid,
            term: self.term.map(TaxonTerm::into_cow),
        }
    }

    /// Takes the taxonomy ID and optional name in their original storage.
    #[inline]
    pub fn into_parts(self) -> (Taxid, Option<TaxonTerm<T>>) {
        (self.taxid, self.term)
    }

    /// Maps the underlying storage of any taxon name without re-validating it.
    ///
    /// # Safety
    /// `map` must preserve the exact underlying byte sequence of the term.
    #[inline]
    pub(super) unsafe fn map_term<U: AsBytes>(self, map: impl FnOnce(T) -> U) -> TaxonLabel<U> {
        TaxonLabel {
            taxid: self.taxid,
            term: self.term.map(|term| {
                // SAFETY: The caller guarantees `map` preserves the term's byte sequence.
                unsafe { TaxonTerm::new_unchecked(map(term.into_inner())) }
            }),
        }
    }

    /// Fallibly maps the underlying storage of any taxon name without re-validating it.
    ///
    /// # Safety
    /// On `Ok`, `map` must preserve the exact underlying byte sequence of the term.
    #[inline]
    pub(super) unsafe fn try_map_term<U: AsBytes, E>(
        self,
        map: impl FnOnce(T) -> Result<U, E>,
    ) -> Result<TaxonLabel<U>, E> {
        Ok(TaxonLabel {
            taxid: self.taxid,
            term: self
                .term
                .map(|term| {
                    let mapped = map(term.into_inner())?;
                    // SAFETY: The caller guarantees `map` preserves the term's byte sequence.
                    Ok(unsafe { TaxonTerm::new_unchecked(mapped) })
                })
                .transpose()?,
        })
    }
}

impl<T: AsBytes> TaxonLabel<T> {
    /// Borrows the taxon name as a byte slice without copying.
    #[inline]
    pub fn as_byte_slice(&self) -> TaxonLabel<&[u8]> {
        TaxonLabel {
            taxid: self.taxid,
            term: self.term.as_ref().map(TaxonTerm::as_byte_slice),
        }
    }
}

impl<'a> TaxonLabel<&'a [u8]> {
    /// Parses a Kraken taxon column (`562` or `Bacteria (taxid 2)`), borrowing any taxon name.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::InvalidTaxid`], [`KrakenOutputError::InvalidTaxon`],
    /// or [`KrakenOutputError::EmptyTerm`] if the column is malformed.
    pub fn parse(column: &'a [u8]) -> Result<Self, KrakenOutputError> {
        const MARKER: &[u8] = b"(taxid ";
        static FINDER: LazyLock<FinderRev> = LazyLock::new(|| FinderRev::new(MARKER));
        // Plain mode (without `--use-names`) has no trailing ')': parse the whole column as a taxid.
        let [body @ .., b')'] = column else {
            let taxid = Taxid::parse(column)?;
            return Ok(Self::new(taxid));
        };
        // Named mode (`name (taxid N)`): search from the right because the scientific name
        // itself may contain an earlier `"(taxid "` (e.g. `"name (taxid 1) (taxid 562)"`).
        let pos = FINDER.rfind(body).ok_or(KrakenOutputError::InvalidTaxon)?;
        // SAFETY: `rfind` matched `MARKER` at `pos`, so `pos + MARKER.len() <= body.len()`.
        let (name, id) = unsafe {
            (
                body.get_unchecked(..pos),
                body.get_unchecked(pos + MARKER.len()..),
            )
        };
        let taxid = Taxid::parse(id)?;
        // Strip the single space between `name` and `(taxid N)` if present.
        let term = TaxonTerm::new(name.strip_suffix(b" ").unwrap_or(name))?;
        Ok(Self::with_term(term, taxid))
    }
}

impl<'a> TryFrom<&'a [u8]> for TaxonLabel<&'a [u8]> {
    type Error = KrakenOutputError;

    #[inline]
    fn try_from(value: &'a [u8]) -> Result<Self, Self::Error> {
        Self::parse(value)
    }
}

impl<'a> TryFrom<&'a str> for TaxonLabel<&'a str> {
    type Error = KrakenOutputError;

    #[inline]
    fn try_from(value: &'a str) -> Result<Self, Self::Error> {
        let parsed = TaxonLabel::parse(value.as_bytes())?;
        let term = parsed.term.map(|term| {
            // SAFETY: `value` is valid UTF-8 and `TaxonLabel::parse` splits only at
            // ASCII delimiters (`b')'`, `b"(taxid "`, and `b' '`), which are always UTF-8
            // boundaries; `term` was already validated by `TaxonTerm::new`.
            unsafe { TaxonTerm::new_unchecked(str::from_utf8_unchecked(term.into_inner())) }
        });
        Ok(Self {
            taxid: parsed.taxid,
            term,
        })
    }
}

impl<T: fmt::Display> fmt::Display for TaxonLabel<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.term {
            Some(term) => write!(f, "{term} (taxid {})", self.taxid),
            None => write!(f, "{}", self.taxid),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::TaxonLabel;
    use crate::output::error::KrakenOutputError;
    use crate::{Taxid, TaxidParseError, TaxonTerm};

    #[test]
    fn parses_plain_and_named_canonical_taxids() {
        let plain = TaxonLabel::parse(b"0").unwrap();
        assert_eq!(plain, TaxonLabel::new(Taxid::new(0)));

        let large = TaxonLabel::parse(b"42949672960").unwrap();
        assert_eq!(large, TaxonLabel::new(Taxid::new(42949672960)));

        let named = TaxonLabel::parse(b"Bacteria (taxid 2)").unwrap();
        assert_eq!(named.taxid(), Taxid::new(2));
        let term = named.term().unwrap();
        assert_eq!(term.as_bytes(), b"Bacteria");
        assert_eq!(term.try_as_str().unwrap(), "Bacteria");

        let text = TaxonLabel::try_from("Escherichia coli (taxid 562)").unwrap();
        assert_eq!(
            text,
            TaxonLabel::with_term(TaxonTerm::new("Escherichia coli").unwrap(), Taxid::new(562))
        );
    }

    #[test]
    fn named_taxon_uses_the_final_taxid_marker() {
        let column = String::from("name (taxid 1) (taxid 562)");
        let taxon = TaxonLabel::parse(column.as_bytes()).unwrap();
        assert_eq!(taxon.taxid(), Taxid::new(562));
        assert_eq!(taxon.term().unwrap().as_bytes(), b"name (taxid 1)");
    }

    #[test]
    fn malformed_and_non_canonical_taxids_preserve_specific_causes() {
        for (column, expected) in [
            (
                b"".as_slice(),
                KrakenOutputError::InvalidTaxid(TaxidParseError::Empty),
            ),
            (
                b"00",
                KrakenOutputError::InvalidTaxid(TaxidParseError::LeadingZero),
            ),
            (
                b"02",
                KrakenOutputError::InvalidTaxid(TaxidParseError::LeadingZero),
            ),
            (
                b"+2",
                KrakenOutputError::InvalidTaxid(TaxidParseError::InvalidFormat),
            ),
            (
                b"name (taxid 2",
                KrakenOutputError::InvalidTaxid(TaxidParseError::InvalidFormat),
            ),
            (b"name (2)", KrakenOutputError::InvalidTaxon),
            (
                b"Bacteria (taxid )",
                KrakenOutputError::InvalidTaxid(TaxidParseError::Empty),
            ),
            (
                b"Bacteria (taxid 02)",
                KrakenOutputError::InvalidTaxid(TaxidParseError::LeadingZero),
            ),
            (
                b"18446744073709551616",
                KrakenOutputError::InvalidTaxid(TaxidParseError::Overflow),
            ),
            (
                b"\xff",
                KrakenOutputError::InvalidTaxid(TaxidParseError::InvalidFormat),
            ),
        ] {
            assert_eq!(TaxonLabel::parse(column), Err(expected), "input {column:?}");
        }
    }

    #[test]
    fn a_supplied_taxon_name_must_be_nonempty() {
        for column in [b"(taxid 2)".as_slice(), b" (taxid 2)"] {
            assert_eq!(TaxonLabel::parse(column), Err(KrakenOutputError::EmptyTerm));
        }
    }

    #[test]
    fn display_formats_plain_and_named_labels() {
        assert_eq!(TaxonLabel::<&str>::new(Taxid::new(562)).to_string(), "562");
        assert_eq!(
            TaxonLabel::with_term(TaxonTerm::new("Escherichia coli").unwrap(), Taxid::new(562))
                .to_string(),
            "Escherichia coli (taxid 562)"
        );
    }
}
