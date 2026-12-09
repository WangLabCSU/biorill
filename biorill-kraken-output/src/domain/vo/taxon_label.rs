use std::borrow::Cow;
use std::fmt;
use std::ops::Deref;
use std::sync::LazyLock;

use memchr::memmem::FinderRev;
use stringbytes::{AsBytes, IntoCow, Utf8Error};

use super::parse_canonical_taxid;
use crate::domain::check;
use crate::error::KrakenOutputError;

/// The taxonomy ID and optional name of a Kraken classification.
///
/// Without `--use-names`, Kraken writes only the numeric taxonomy ID, such as `562`.
/// With `--use-names`, Kraken writes `name (taxid ID)`, such as `Bacteria (taxid 2)`.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub struct TaxonLabel<T> {
    taxid: u64,
    term: Option<T>,
}

impl<T> TaxonLabel<T> {
    /// Creates a label from a taxonomy ID and optional name.
    /// Call [`Self::check_format`] to validate a supplied name before writing.
    #[inline]
    pub fn new(taxid: u64, term: Option<T>) -> Self {
        Self { taxid, term }
    }

    /// Creates a label with both a taxonomy ID and a taxon name.
    #[inline]
    pub fn with_term(taxid: u64, term: T) -> Self {
        Self {
            taxid,
            term: Some(term),
        }
    }

    /// Returns the numeric taxonomy ID (`0` for unclassified reads).
    #[inline]
    pub const fn taxid(&self) -> u64 {
        self.taxid
    }

    /// Replaces the taxonomy ID.
    #[inline]
    pub fn set_taxid(&mut self, taxid: u64) {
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
    /// use biorill_kraken_output::TaxonLabel;
    ///
    /// let label = TaxonLabel::with_term(2, String::from("Bacteria"));
    /// let (id, name) = label.as_ref().into_parts();
    /// assert_eq!(id, 2);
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
    pub fn into_parts(self) -> (u64, Option<T>) {
        (self.taxid, self.term)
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

impl TaxonLabel<&'static [u8]> {
    /// Creates a label with only a taxonomy ID and no name.
    #[inline]
    pub const fn from_taxid(taxid: u64) -> Self {
        Self { taxid, term: None }
    }
}

impl<'a> TaxonLabel<&'a [u8]> {
    pub(crate) fn parse<T: AsBytes + ?Sized>(column: &'a T) -> Result<Self, KrakenOutputError> {
        const MARKER: &[u8] = b"(taxid ";
        static FINDER: LazyLock<FinderRev> = LazyLock::new(|| FinderRev::new(MARKER));
        let column = column.as_bytes();
        let [body @ .., b')'] = column else {
            let taxid = parse_canonical_taxid(column).ok_or(KrakenOutputError::InvalidTaxid)?;
            return Ok(TaxonLabel::from_taxid(taxid));
        };
        // An earlier "(taxid " may belong to the name.
        let pos = FINDER.rfind(body).ok_or(KrakenOutputError::InvalidTaxid)?;
        // SAFETY: rfind located the entire marker within body.
        let (name, id) = unsafe {
            (
                body.get_unchecked(..pos),
                body.get_unchecked(pos + MARKER.len()..),
            )
        };
        let taxid = parse_canonical_taxid(id).ok_or(KrakenOutputError::InvalidTaxid)?;
        let term = name.strip_suffix(b" ").unwrap_or(name);
        if term.is_empty() {
            return Err(KrakenOutputError::EmptyTerm);
        }
        Ok(Self::with_term(taxid, term))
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
    use crate::error::{FormatError, KrakenOutputError};

    #[test]
    fn parses_plain_and_named_canonical_taxids() {
        let plain = TaxonLabel::parse(b"0").unwrap();
        assert_eq!(plain, TaxonLabel::from_taxid(0));

        let large = TaxonLabel::parse(b"42949672960").unwrap();
        assert_eq!(large, TaxonLabel::from_taxid(42949672960));

        let named = TaxonLabel::parse(b"Bacteria (taxid 2)").unwrap();
        assert_eq!(named.taxid(), 2);
        assert_eq!(named.term(), Some(b"Bacteria".as_slice()));
        assert_eq!(named.try_str_term().unwrap(), Some("Bacteria"));
    }

    #[test]
    fn named_taxon_uses_the_final_taxid_marker() {
        let column = String::from("name (taxid 1) (taxid 562)");
        let taxon = TaxonLabel::parse(&column).unwrap();
        assert_eq!(taxon.taxid(), 562);
        assert_eq!(taxon.term(), Some(b"name (taxid 1)".as_slice()));
    }

    #[test]
    fn malformed_and_non_canonical_taxids_are_rejected() {
        for column in [
            b"".as_slice(),
            b"00",
            b"02",
            b"+2",
            b"name (taxid 2",
            b"name (2)",
            b"Bacteria (taxid )",
            b"Bacteria (taxid 02)",
            b"18446744073709551616",
            b"\xff",
        ] {
            assert_eq!(
                TaxonLabel::parse(column),
                Err(KrakenOutputError::InvalidTaxid),
                "input {column:?}"
            );
        }
    }

    #[test]
    fn a_supplied_taxon_name_must_be_nonempty_and_single_column() {
        for column in [b"(taxid 2)".as_slice(), b" (taxid 2)"] {
            assert_eq!(TaxonLabel::parse(column), Err(KrakenOutputError::EmptyTerm));
        }
        assert_eq!(
            TaxonLabel::with_term(2, "").check_format(),
            Err(KrakenOutputError::EmptyTerm)
        );
        assert_eq!(
            TaxonLabel::with_term(2, "a\tb").check_format(),
            Err(KrakenOutputError::Format(FormatError::UnexpectedTab {
                field: "term",
                index: 1,
            }))
        );
        assert_eq!(
            TaxonLabel::with_term(2, "a\nb").check_format(),
            Err(KrakenOutputError::Format(FormatError::UnexpectedLineFeed {
                field: "term",
                index: 1,
            }))
        );
    }

    #[test]
    fn display_formats_plain_and_named_labels() {
        assert_eq!(TaxonLabel::<&str>::new(562, None).to_string(), "562");
        assert_eq!(
            TaxonLabel::with_term(562, "Escherichia coli").to_string(),
            "Escherichia coli (taxid 562)"
        );
    }
}
