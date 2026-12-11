use std::borrow::{Borrow, Cow};
use std::fmt;
use std::ops::Deref;
use std::str::FromStr;

use stringbytes::{AsBytes, AsStr, FromUtf8Error, IntoCow, Utf8Error};
use thiserror::Error;

/// A nonempty Kraken taxon name shared by reports and per-read outputs.
///
/// Reports always store valid UTF-8 names in `TaxonTerm<String>`, while per-read outputs
/// can keep raw byte storage (`&[u8]`, `Vec<u8>`, `Bytes`, `BytesMut`, `Cow<[u8]>`) and
/// validate UTF-8 on demand with [`Self::try_as_str`] or [`Self::try_into_string`].
/// TSV delimiter checks (`\t`, `\n`) are deferred to record formatting validation.
///
/// ```
/// use biorill_kraken::{EmptyTermError, TaxonTerm};
///
/// let term = TaxonTerm::new("Escherichia coli")?;
/// assert_eq!(term.as_str(), "Escherichia coli");
/// assert_eq!(term, "Escherichia coli");
/// assert_eq!(TaxonTerm::new(""), Err(EmptyTermError));
/// # Ok::<(), EmptyTermError>(())
/// ```
#[derive(Clone, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct TaxonTerm<T>(T);

impl<T> TaxonTerm<T> {
    /// Borrows the underlying storage without copying.
    #[inline]
    pub fn as_ref(&self) -> TaxonTerm<&T> {
        TaxonTerm(&self.0)
    }

    /// Borrows the underlying storage through one level of dereference.
    #[inline]
    pub fn as_deref(&self) -> TaxonTerm<&T::Target>
    where
        T: Deref,
    {
        TaxonTerm(self.0.deref())
    }

    /// Converts the underlying storage to copy-on-write storage.
    /// Slices stay borrowed, and owned vectors and strings keep their allocations.
    #[inline]
    pub fn into_cow<'a>(self) -> TaxonTerm<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        TaxonTerm(self.0.into_cow())
    }

    /// Unwraps the underlying storage.
    #[inline]
    pub fn into_inner(self) -> T {
        self.0
    }

    /// Wraps `value` without checking that it is nonempty.
    ///
    /// # Safety
    /// `value` must represent a nonempty byte sequence.
    #[cfg(any(feature = "report", feature = "output"))]
    #[inline]
    pub(crate) unsafe fn new_unchecked(value: T) -> Self {
        Self(value)
    }
}

impl<T: AsBytes> TaxonTerm<T> {
    /// Wraps a nonempty taxon name.
    ///
    /// # Errors
    /// Returns [`EmptyTermError`] if `value` has zero bytes.
    #[inline]
    pub fn new(value: T) -> Result<Self, EmptyTermError> {
        if value.as_bytes().is_empty() {
            return Err(EmptyTermError);
        }
        Ok(Self(value))
    }

    /// Borrows the taxon name as raw bytes without copying.
    #[inline]
    pub fn as_bytes(&self) -> &[u8] {
        self.0.as_bytes()
    }

    /// Borrows the taxon name as a byte-slice [`TaxonTerm`] without copying.
    #[inline]
    pub fn as_byte_slice(&self) -> TaxonTerm<&[u8]> {
        TaxonTerm(self.0.as_bytes())
    }

    /// Converts the taxon name to an owned byte vector, reusing storage where possible.
    #[inline]
    pub fn into_byte_vec(self) -> TaxonTerm<Vec<u8>> {
        TaxonTerm(self.0.into_bytes())
    }

    /// Borrows the taxon name as UTF-8 text.
    ///
    /// # Errors
    /// Returns [`Utf8Error`] with a byte offset within the name.
    #[inline]
    pub fn try_as_str(&self) -> Result<&str, Utf8Error> {
        self.0.try_borrow_str()
    }

    /// Converts the taxon name to an owned UTF-8 [`TaxonTerm<String>`], reusing storage
    /// where possible. On failure, the error retains the original storage.
    ///
    /// # Errors
    /// Returns [`FromUtf8Error`] if the underlying bytes are not valid UTF-8.
    #[inline]
    pub fn try_into_string(self) -> Result<TaxonTerm<String>, FromUtf8Error<T>> {
        self.0.try_into_string().map(TaxonTerm)
    }
}

impl<T: AsStr> TaxonTerm<T> {
    /// Borrows the taxon name as UTF-8 text without scanning it again.
    #[inline]
    pub fn as_str(&self) -> &str {
        self.0.as_str()
    }

    /// Converts the taxon name to an owned [`TaxonTerm<String>`] without checking UTF-8 again.
    #[inline]
    pub fn into_string(self) -> TaxonTerm<String> {
        TaxonTerm(self.0.into_string())
    }
}

impl<T: AsBytes> AsRef<[u8]> for TaxonTerm<T> {
    #[inline]
    fn as_ref(&self) -> &[u8] {
        self.0.as_bytes()
    }
}

impl<T: AsStr> AsRef<str> for TaxonTerm<T> {
    #[inline]
    fn as_ref(&self) -> &str {
        self.0.as_str()
    }
}

impl Borrow<str> for TaxonTerm<String> {
    #[inline]
    fn borrow(&self) -> &str {
        self.0.as_str()
    }
}

impl Borrow<[u8]> for TaxonTerm<Vec<u8>> {
    #[inline]
    fn borrow(&self) -> &[u8] {
        self.0.as_slice()
    }
}

impl FromStr for TaxonTerm<String> {
    type Err = EmptyTermError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s.is_empty() {
            return Err(EmptyTermError);
        }
        Ok(Self(s.to_owned()))
    }
}

impl<'a> TryFrom<&'a str> for TaxonTerm<&'a str> {
    type Error = EmptyTermError;

    #[inline]
    fn try_from(value: &'a str) -> Result<Self, Self::Error> {
        Self::new(value)
    }
}

impl<'a> TryFrom<&'a [u8]> for TaxonTerm<&'a [u8]> {
    type Error = EmptyTermError;

    #[inline]
    fn try_from(value: &'a [u8]) -> Result<Self, Self::Error> {
        Self::new(value)
    }
}

impl TryFrom<String> for TaxonTerm<String> {
    type Error = EmptyTermError;

    #[inline]
    fn try_from(value: String) -> Result<Self, Self::Error> {
        Self::new(value)
    }
}

impl TryFrom<Vec<u8>> for TaxonTerm<Vec<u8>> {
    type Error = EmptyTermError;

    #[inline]
    fn try_from(value: Vec<u8>) -> Result<Self, Self::Error> {
        Self::new(value)
    }
}

impl<T: AsBytes> PartialEq<str> for TaxonTerm<T> {
    #[inline]
    fn eq(&self, other: &str) -> bool {
        self.0.as_bytes() == other.as_bytes()
    }
}

impl<T: AsBytes> PartialEq<&str> for TaxonTerm<T> {
    #[inline]
    fn eq(&self, other: &&str) -> bool {
        self.0.as_bytes() == other.as_bytes()
    }
}

impl<T: AsBytes> PartialEq<String> for TaxonTerm<T> {
    #[inline]
    fn eq(&self, other: &String) -> bool {
        self.0.as_bytes() == other.as_bytes()
    }
}

impl<T: AsBytes> PartialEq<[u8]> for TaxonTerm<T> {
    #[inline]
    fn eq(&self, other: &[u8]) -> bool {
        self.0.as_bytes() == other
    }
}

impl<T: AsBytes> PartialEq<&[u8]> for TaxonTerm<T> {
    #[inline]
    fn eq(&self, other: &&[u8]) -> bool {
        self.0.as_bytes() == *other
    }
}

impl<T: fmt::Display> fmt::Display for TaxonTerm<T> {
    #[inline]
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}

/// Error returned when an empty taxon name is supplied.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Error)]
#[error("The taxon name must be nonempty.")]
pub struct EmptyTermError;

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::str::FromStr;

    use super::{EmptyTermError, TaxonTerm};

    #[test]
    fn accepts_nonempty_terms_and_compares_against_str_and_bytes() {
        let owned = TaxonTerm::from_str("Escherichia coli").unwrap();
        assert_eq!(owned.as_str(), "Escherichia coli");
        assert_eq!(owned.as_bytes(), b"Escherichia coli");
        assert_eq!(owned, "Escherichia coli");
        assert_eq!(owned, b"Escherichia coli".as_slice());
        assert_eq!(owned.to_string(), "Escherichia coli");

        let mut set = HashSet::new();
        set.insert(owned.clone());
        assert!(set.contains("Escherichia coli"));

        let raw = TaxonTerm::new(b"Species \xff".as_slice()).unwrap();
        assert_eq!(raw.as_bytes(), b"Species \xff");
        assert_eq!(raw.try_as_str().unwrap_err().valid_up_to(), 8);
    }

    #[test]
    fn rejects_empty_terms() {
        assert_eq!(TaxonTerm::new(""), Err(EmptyTermError));
        assert_eq!(TaxonTerm::new(b"".as_slice()), Err(EmptyTermError));
        assert_eq!(TaxonTerm::from_str(""), Err(EmptyTermError));
    }
}
