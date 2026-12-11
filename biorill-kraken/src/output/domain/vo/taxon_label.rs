use std::borrow::Cow;
use std::fmt;
use std::ops::Deref;
use std::str;
use std::sync::LazyLock;

use memchr::memmem::FinderRev;
use stringbytes::{AsBytes, IntoCow, Utf8Error};

use crate::output::domain::check;
use crate::output::error::KrakenOutputError;
use crate::Taxid;

/// The taxonomy ID and optional name of a Kraken classification.
///
/// Without `--use-names`, Kraken writes only the numeric taxonomy ID, such as `562`.
/// With `--use-names`, Kraken writes `name (taxid ID)`, such as `Bacteria (taxid 2)`.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub struct TaxonLabel<T> {
    taxid: Taxid,
    term: Option<T>,
}

impl<T> TaxonLabel<T> {
    /// Creates a label with only a taxonomy ID and no name.
    #[inline]
    pub const fn from_taxid(taxid: Taxid) -> Self {
        Self { taxid, term: None }
    }

    /// Creates a label from a taxonomy ID and optional name.
    /// Call [`Self::check_format`] to validate a supplied name before writing.
    #[inline]
    pub const fn new(taxid: Taxid, term: Option<T>) -> Self {
        Self { taxid, term }
    }

    /// Creates a label with both a taxonomy ID and a taxon name.
    #[inline]
    pub const fn with_term(taxid: Taxid, term: T) -> Self {
        Self {
            taxid,
            term: Some(term),
        }
    }

    /// Returns the taxonomy ID (`0` for unclassified reads).
    #[inline]
    pub const fn taxid(&self) -> Taxid {
        self.taxid
    }

    /// Replaces the taxonomy ID.
    #[inline]
    pub fn set_taxid(&mut self, taxid: Taxid) {
        self.taxid = taxid;
    }

    /// Borrows the taxon name mutably when present.
    #[inline]
    pub fn term_mut(&mut self) -> Option<&mut T> {
        self.term.as_mut()
    }

    /// Replaces or clears the taxon name.
    #[inline]
    pub fn set_term(&mut self, term: Option<T>) {
        self.term = term;
    }

    /// Removes the taxon name, leaving only the numeric taxonomy ID.
    #[inline]
    pub fn clear_term(&mut self) {
        self.term = None;
    }

    /// Borrows the optional taxon name.
    ///
    /// ```
    /// use biorill_kraken::output::TaxonLabel;
    /// use biorill_kraken::Taxid;
    ///
    /// let label = TaxonLabel::with_term(Taxid::new(2), String::from("Bacteria"));
    /// let (id, name) = label.as_ref().into_parts();
    /// assert_eq!(id, Taxid::new(2));
    /// assert_eq!(name.map(String::as_str), Some("Bacteria"));
    /// ```
    #[inline]
    pub fn as_ref(&self) -> TaxonLabel<&T> {
        TaxonLabel {
            taxid: self.taxid,
            term: self.term.as_ref(),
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
            term: self.term.as_deref(),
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
            term: self.term.map(IntoCow::into_cow),
        }
    }

    /// Takes the taxonomy ID and optional name in their original storage.
    #[inline]
    pub fn into_parts(self) -> (Taxid, Option<T>) {
        (self.taxid, self.term)
    }

    #[inline]
    pub(super) fn map_term<U>(self, map: impl FnOnce(T) -> U) -> TaxonLabel<U> {
        TaxonLabel {
            taxid: self.taxid,
            term: self.term.map(map),
        }
    }

    #[inline]
    pub(super) fn try_map_term<U, E>(
        self,
        map: impl FnOnce(T) -> Result<U, E>,
    ) -> Result<TaxonLabel<U>, E> {
        Ok(TaxonLabel {
            taxid: self.taxid,
            term: self.term.map(map).transpose()?,
        })
    }
}

impl<T: AsBytes> TaxonLabel<T> {
    /// Borrows the taxon name preceding `(taxid N)`, when present.
    #[inline]
    pub fn term(&self) -> Option<&[u8]> {
        self.term.as_ref().map(AsBytes::as_bytes)
    }

    /// Borrows the taxon name as UTF-8 text, or returns `Ok(None)` if it is absent.
    ///
    /// # Errors
    /// Returns [`Utf8Error`] with a byte offset within the name.
    #[inline]
    pub fn try_str_term(&self) -> Result<Option<&str>, Utf8Error> {
        self.term.as_ref().map(AsBytes::try_borrow_str).transpose()
    }

    /// Borrows the taxon name as a byte slice without copying.
    #[inline]
    pub fn as_byte_slice(&self) -> TaxonLabel<&[u8]> {
        TaxonLabel {
            taxid: self.taxid,
            term: self.term(),
        }
    }

    /// Checks that a supplied taxon name is nonempty and contains no tabs or line feeds.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::EmptyTerm`] for an empty name or
    /// [`KrakenOutputError::Format`] for a tab or line feed.
    #[inline]
    pub fn check_format(&self) -> Result<(), KrakenOutputError> {
        if let Some(term) = self.term() {
            if term.is_empty() {
                return Err(KrakenOutputError::EmptyTerm);
            }
            check::check_column("term", term)?;
        }
        Ok(())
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
            return Ok(Self::from_taxid(taxid));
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
        let term = name.strip_suffix(b" ").unwrap_or(name);
        if term.is_empty() {
            return Err(KrakenOutputError::EmptyTerm);
        }
        Ok(Self::with_term(taxid, term))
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
        let term = parsed.term.map(|bytes| {
            // SAFETY: `value` is valid UTF-8 and `TaxonLabel::parse` splits only at
            // ASCII delimiters (`b')'`, `b"(taxid "`, and `b' '`), which are always UTF-8 boundaries.
            unsafe { str::from_utf8_unchecked(bytes) }
        });
        Ok(Self::new(parsed.taxid, term))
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
    use crate::output::error::{FormatError, KrakenOutputError};
    use crate::{Taxid, TaxidParseError};

    #[test]
    fn parses_plain_and_named_canonical_taxids() {
        let plain = TaxonLabel::parse(b"0").unwrap();
        assert_eq!(plain, TaxonLabel::from_taxid(Taxid::UNCLASSIFIED));

        let large = TaxonLabel::parse(b"42949672960").unwrap();
        assert_eq!(large, TaxonLabel::from_taxid(Taxid::new(42949672960)));

        let named = TaxonLabel::parse(b"Bacteria (taxid 2)").unwrap();
        assert_eq!(named.taxid(), Taxid::new(2));
        assert_eq!(named.term(), Some(b"Bacteria".as_slice()));
        assert_eq!(named.try_str_term().unwrap(), Some("Bacteria"));

        let text = TaxonLabel::try_from("Escherichia coli (taxid 562)").unwrap();
        assert_eq!(
            text,
            TaxonLabel::with_term(Taxid::new(562), "Escherichia coli")
        );
    }

    #[test]
    fn named_taxon_uses_the_final_taxid_marker() {
        let column = String::from("name (taxid 1) (taxid 562)");
        let taxon = TaxonLabel::parse(column.as_bytes()).unwrap();
        assert_eq!(taxon.taxid(), Taxid::new(562));
        assert_eq!(taxon.term(), Some(b"name (taxid 1)".as_slice()));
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
    fn a_supplied_taxon_name_must_be_nonempty_and_single_column() {
        for column in [b"(taxid 2)".as_slice(), b" (taxid 2)"] {
            assert_eq!(TaxonLabel::parse(column), Err(KrakenOutputError::EmptyTerm));
        }
        assert_eq!(
            TaxonLabel::with_term(Taxid::new(2), "").check_format(),
            Err(KrakenOutputError::EmptyTerm)
        );
        assert_eq!(
            TaxonLabel::with_term(Taxid::new(2), "a\tb").check_format(),
            Err(KrakenOutputError::Format(FormatError::UnexpectedTab {
                field: "term",
                index: 1,
            }))
        );
        assert_eq!(
            TaxonLabel::with_term(Taxid::new(2), "a\nb").check_format(),
            Err(KrakenOutputError::Format(FormatError::UnexpectedLineFeed {
                field: "term",
                index: 1,
            }))
        );
    }

    #[test]
    fn display_formats_plain_and_named_labels() {
        assert_eq!(
            TaxonLabel::<&str>::from_taxid(Taxid::new(562)).to_string(),
            "562"
        );
        assert_eq!(
            TaxonLabel::with_term(Taxid::new(562), "Escherichia coli").to_string(),
            "Escherichia coli (taxid 562)"
        );
    }
}
