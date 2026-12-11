use std::borrow::Cow;
use std::io::{self, Write};
use std::ops::Deref;

use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::{AsBytes, AsStr, FromUtf8Error, IntoCow, Utf8Error};

mod from;

use super::encode;
use super::{Hits, KrakenOutputFields, RawHits, ReadLength, Status, TaxonLabel};
use crate::output::domain::check;
use crate::output::error::KrakenOutputError;

/// One complete Kraken output line in a single buffer, including its original line ending.
///
/// Borrow raw columns with [`Self::status`], [`Self::seqid`], [`Self::taxon`],
/// [`Self::length`], and [`Self::hitlist`]. Use [`Self::try_str_entry`] or
/// [`Self::try_into_string_entry`] for checked UTF-8 access to the complete line.
/// Parse structured fields on demand with [`Self::parse_status`], [`Self::parse_taxon`],
/// [`Self::parse_lengths`], [`Self::hits`] (zero-allocation streaming), or
/// [`Self::parse_hits`] (owned decoded lists).
/// Use [`Self::try_fields`] or [`KrakenOutputFields::try_from_entry`] to convert into
/// editable [`KrakenOutputFields`] while keeping the hit list unparsed in [`Hits::Raw`].
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct KrakenOutputEntry<T> {
    line: T,
    layout: RecordLayout,
}

/// Exclusive end of each column in bytes from the start of the line.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RecordLayout {
    /// Exclusive end of the classification code.
    pub status_end: usize,
    /// Exclusive end of the sequence identifier.
    pub seqid_end: usize,
    /// Exclusive end of the taxon column, including its name when present.
    pub taxon_end: usize,
    /// Exclusive end of the read length column. The hit list starts one byte later.
    pub length_end: usize,
    /// Exclusive end of the hit list, before any LF or CRLF line ending.
    pub hitlist_end: usize,
}

impl<T> KrakenOutputEntry<T> {
    /// Borrows the record's storage.
    #[inline]
    pub fn as_ref(&self) -> KrakenOutputEntry<&T> {
        KrakenOutputEntry {
            line: &self.line,
            layout: self.layout.clone(),
        }
    }

    /// Returns the original line and its column boundaries, consuming the entry.
    ///
    /// ```
    /// use biorill_kraken::output::{KrakenOutputReader, RecordLayout};
    ///
    /// let input = b"C\tread\t562\t98|94\t562:13 |:| 0:2\r\n";
    /// let mut reader = KrakenOutputReader::new(input.as_slice());
    /// let (line, layout) = reader.borrowed_entry()?.unwrap().into_parts();
    /// assert_eq!(
    ///     layout,
    ///     RecordLayout {
    ///         status_end: 1,
    ///         seqid_end: 6,
    ///         taxon_end: 10,
    ///         length_end: 16,
    ///         hitlist_end: 31,
    ///     }
    /// );
    /// assert_eq!(&line[layout.taxon_end + 1..layout.length_end], b"98|94");
    /// assert_eq!(line, input);
    /// # Ok::<(), biorill_kraken::output::error::KrakenOutputReadError>(())
    /// ```
    #[inline]
    pub fn into_parts(self) -> (T, RecordLayout) {
        (self.line, self.layout)
    }

    /// Assembles a record from a five-column input line and its layout.
    ///
    /// # Safety
    /// The four delimiter offsets must point to successive tabs within this line.
    /// `hitlist_end` must follow the last tab and be at most the line length.
    #[inline]
    pub(in crate::output::domain) unsafe fn from_parsed(line: T, layout: RecordLayout) -> Self {
        Self { line, layout }
    }
}

impl<T: AsBytes> KrakenOutputEntry<T> {
    /// Converts the complete record to copy-on-write storage, keeping its column boundaries.
    /// Slices stay borrowed, and owned vectors and strings keep their allocations.
    #[inline]
    pub fn into_cow_entry<'a>(self) -> KrakenOutputEntry<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        KrakenOutputEntry {
            line: self.line.into_cow(),
            layout: self.layout,
        }
    }

    /// Borrows the storage through [`Deref`], for example from `String` to `&str`.
    #[inline]
    pub fn as_deref(&self) -> KrakenOutputEntry<&T::Target>
    where
        T: Deref,
    {
        KrakenOutputEntry {
            line: self.line.deref(),
            layout: self.layout.clone(),
        }
    }

    /// Borrows the raw bytes of the classification status column.
    #[inline]
    pub fn status(&self) -> &[u8] {
        self.layout.status(self.line.as_bytes())
    }

    /// Borrows the original bytes of the sequence identifier.
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        self.layout.seqid(self.line.as_bytes())
    }

    /// Borrows the raw bytes of the taxon column.
    #[inline]
    pub fn taxon(&self) -> &[u8] {
        self.layout.taxon(self.line.as_bytes())
    }

    /// Borrows the raw bytes of the read length column.
    #[inline]
    pub fn length(&self) -> &[u8] {
        self.layout.length(self.line.as_bytes())
    }

    /// Borrows the raw bytes of the k-mer hit list column.
    #[inline]
    pub fn hitlist(&self) -> &[u8] {
        self.layout.hitlist(self.line.as_bytes())
    }

    /// Parses the lightweight header columns (`status`, `taxon`, `length`) and borrows
    /// `seqid`, any taxon name, and the raw hit list as editable [`KrakenOutputFields`].
    ///
    /// # Errors
    /// Returns [`KrakenOutputError`] if `status`, `taxon`, or `length` is malformed.
    #[inline]
    pub fn try_fields(&self) -> Result<KrakenOutputFields<&[u8]>, KrakenOutputError> {
        let status = self.parse_status()?;
        let taxon = self.parse_taxon()?;
        let length = self.parse_lengths()?;
        Ok(KrakenOutputFields::new(
            status,
            self.seqid(),
            taxon,
            Hits::Raw(length, self.hitlist()),
        ))
    }

    /// Parses the classification status (`C` or `U`).
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::InvalidStatus`] for any code other than `C` or `U`.
    #[inline]
    pub fn parse_status(&self) -> Result<Status, KrakenOutputError> {
        Status::parse(self.status())
    }

    /// Parses the numeric taxonomy ID and, when Kraken used `--use-names`, borrows the taxon name.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::InvalidTaxid`], [`KrakenOutputError::InvalidTaxon`],
    /// or [`KrakenOutputError::EmptyTerm`] if the taxon column is malformed.
    #[inline]
    pub fn parse_taxon(&self) -> Result<TaxonLabel<&[u8]>, KrakenOutputError> {
        TaxonLabel::parse(self.taxon())
    }

    /// Parses the read length column into a single or paired [`ReadLength`] without scanning hits.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::InvalidLength`] if the length column is malformed.
    #[inline]
    pub fn parse_lengths(&self) -> Result<ReadLength, KrakenOutputError> {
        ReadLength::parse(self.length())
    }

    /// Parses read lengths and splits mate hit lists without allocating or decoding k-mer runs.
    ///
    /// Iterate runs lazily via [`RawLcaList::lcas`](crate::output::RawLcaList::lcas) or
    /// [`RawLcaList::frames`](crate::output::RawLcaList::frames), validate without allocating
    /// via [`RawHits::check`], or decode into owned [`Hits`] via [`RawHits::to_owned_hits`]
    /// (or [`Self::parse_hits`]).
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::InvalidLength`] or [`KrakenOutputError::Hits`] for
    /// invalid lengths or mismatched mate separators.
    #[inline]
    pub fn hits(&self) -> Result<RawHits<'_>, KrakenOutputError> {
        let length = self.parse_lengths()?;
        Ok(RawHits::split(length, self.hitlist())?)
    }

    /// Decodes the hit-list column into owned [`Hits`].
    ///
    /// Use [`Self::hits`] to stream or validate runs without allocating.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::InvalidLength`] or [`KrakenOutputError::Hits`] for
    /// invalid lengths, mate boundaries, or malformed k-mer runs.
    #[inline]
    pub fn parse_hits(&self) -> Result<Hits, KrakenOutputError> {
        Ok(self.hits()?.to_owned_hits()?)
    }

    /// Checks formatting, all five columns, and cross-field consistency in order,
    /// without allocating.
    ///
    /// # Errors
    /// Returns the first [`KrakenOutputError`] encountered.
    pub fn check(&self) -> Result<(), KrakenOutputError> {
        self.check_format()?;
        check::check_entry_content(self.status(), self.taxon(), self.length(), self.hitlist())
    }

    /// Checks for a trailing carriage return in the final column.
    /// CRLF line endings are accepted.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::Format`] if the hit list ends with `\r`.
    #[inline]
    pub fn check_format(&self) -> Result<(), KrakenOutputError> {
        check::check_trailing_cr("hitlist", self.hitlist()).map_err(KrakenOutputError::from)
    }

    /// Checks read lengths, mate boundaries, and every k-mer run without allocating.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::InvalidLength`] or [`KrakenOutputError::Hits`] on the
    /// first invalid length, mate boundary, or k-mer run.
    #[inline]
    pub fn check_hits(&self) -> Result<(), KrakenOutputError> {
        self.hits()?.check().map_err(Into::into)
    }

    /// Checks cross-field consistency between status, taxon ID, and quick-mode `<taxid>:Q`
    /// without scanning detailed k-mer runs.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError`] if status or taxon is malformed, or if status,
    /// taxonomy ID, and quick-mode taxonomy ID disagree.
    #[inline]
    pub fn check_consistency(&self) -> Result<(), KrakenOutputError> {
        check::check_entry_consistency(self.status(), self.taxon(), self.hitlist())
    }

    /// Writes the record with an LF (`\n`) line ending.
    ///
    /// # Errors
    /// Returns the writer's error if the record cannot be written in full.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        if let Some(record) = self.lf_terminated_bytes() {
            return writer.write_all(record);
        }
        writer.write_all(self.line_without_ending())?;
        writer.write_all(b"\n")
    }

    /// Appends the record to `buf` with an LF line ending.
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        if let Some(record) = self.lf_terminated_bytes() {
            buf.extend_from_slice(record);
        } else {
            let line = self.line_without_ending();
            buf.reserve(line.len() + 1);
            buf.extend_from_slice(line);
            buf.push(b'\n');
        }
    }

    /// Appends the record to `buf` with an LF line ending.
    ///
    /// # Panics
    /// Panics if `buf` cannot accept the record. A prefix may already have been appended.
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        if let Some(record) = self.lf_terminated_bytes() {
            if buf.remaining_mut() >= record.len() {
                buf.put_slice(record);
                return;
            }
        }
        let line = self.line_without_ending();
        if buf.remaining_mut() > line.len() {
            buf.put_slice(line);
            buf.put_u8(b'\n');
            return;
        }
        encode::encode_columns_into_buf(
            self.status(),
            self.seqid(),
            self.taxon(),
            self.length(),
            self.hitlist(),
            buf,
        );
    }

    /// Borrows the complete line as bytes without copying.
    #[inline]
    pub fn as_byte_slice_entry(&self) -> KrakenOutputEntry<&[u8]> {
        KrakenOutputEntry {
            line: self.line.as_bytes(),
            layout: self.layout.clone(),
        }
    }

    /// Takes the complete line as a byte vector, reusing storage where possible.
    /// Borrowed bytes are copied. See [`AsBytes::into_bytes`].
    #[inline]
    pub fn into_byte_vec_entry(self) -> KrakenOutputEntry<Vec<u8>> {
        KrakenOutputEntry {
            line: self.line.into_bytes(),
            layout: self.layout,
        }
    }

    /// Takes the complete line as a boxed byte slice. Excess capacity may be released.
    #[inline]
    pub fn into_boxed_slice_entry(self) -> KrakenOutputEntry<Box<[u8]>> {
        KrakenOutputEntry {
            line: self.line.into_bytes().into_boxed_slice(),
            layout: self.layout,
        }
    }

    /// Converts the complete line to shared [`Bytes`], reusing storage where possible.
    /// Use [`From`] to convert `KrakenOutputEntry<BytesMut>` without copying.
    #[inline]
    pub fn into_bytes_entry(self) -> KrakenOutputEntry<Bytes> {
        KrakenOutputEntry {
            line: Bytes::from(self.line.into_bytes()),
            layout: self.layout,
        }
    }

    /// Converts the complete line to owned mutable [`BytesMut`], reusing storage where possible.
    #[inline]
    pub fn into_bytes_mut_entry(self) -> KrakenOutputEntry<BytesMut> {
        KrakenOutputEntry {
            line: BytesMut::from(Bytes::from(self.line.into_bytes())),
            layout: self.layout,
        }
    }

    /// Borrows the complete line as text. Returns the first UTF-8 error in the line.
    #[inline]
    pub fn try_str_entry(&self) -> Result<KrakenOutputEntry<&str>, Utf8Error> {
        Ok(KrakenOutputEntry {
            line: self.line.try_borrow_str()?,
            layout: self.layout.clone(),
        })
    }

    /// Takes the complete line as a string, reusing storage where possible.
    /// On invalid UTF-8 the error retains the original buffer.
    #[inline]
    pub fn try_into_string_entry(self) -> Result<KrakenOutputEntry<String>, FromUtf8Error<T>> {
        Ok(KrakenOutputEntry {
            line: self.line.try_into_string()?,
            layout: self.layout,
        })
    }

    #[inline]
    fn lf_terminated_bytes(&self) -> Option<&[u8]> {
        let bytes = self.line.as_bytes();
        // `RecordLayout::hitlist_end` excludes LF (1 byte), CRLF (2 bytes), or EOF (0 bytes).
        // `hitlist_end + 1 == bytes.len()` holds only when the line already ends with a single LF,
        // so it can be written verbatim without re-encoding.
        (self.layout.hitlist_end + 1 == bytes.len()).then_some(bytes)
    }

    #[inline]
    fn line_without_ending(&self) -> &[u8] {
        // SAFETY: `KrakenOutputEntry::from_parsed` guarantees `self.layout.hitlist_end <= line.len()`.
        unsafe {
            self.line
                .as_bytes()
                .get_unchecked(..self.layout.hitlist_end)
        }
    }
}

impl<T: AsStr> KrakenOutputEntry<T> {
    /// Borrows the complete line as UTF-8 text without copying or scanning it.
    #[inline]
    pub fn as_str_entry(&self) -> KrakenOutputEntry<&str> {
        KrakenOutputEntry {
            line: self.line.as_str(),
            layout: self.layout.clone(),
        }
    }

    /// Converts the complete line to a string without checking UTF-8 again.
    #[inline]
    pub fn into_string_entry(self) -> KrakenOutputEntry<String> {
        KrakenOutputEntry {
            line: self.line.into_string(),
            layout: self.layout,
        }
    }
}

impl RecordLayout {
    #[inline]
    fn status<'a>(&self, line: &'a [u8]) -> &'a [u8] {
        // SAFETY: `0 <= self.status_end < line.len()` (points to the 1st tab).
        unsafe { line.get_unchecked(..self.status_end) }
    }

    #[inline]
    fn seqid<'a>(&self, line: &'a [u8]) -> &'a [u8] {
        // SAFETY: `self.status_end + 1 <= self.seqid_end < line.len()` (between 1st and 2nd tabs).
        unsafe { line.get_unchecked(self.status_end + 1..self.seqid_end) }
    }

    #[inline]
    fn taxon<'a>(&self, line: &'a [u8]) -> &'a [u8] {
        // SAFETY: `self.seqid_end + 1 <= self.taxon_end < line.len()` (between 2nd and 3rd tabs).
        unsafe { line.get_unchecked(self.seqid_end + 1..self.taxon_end) }
    }

    #[inline]
    fn length<'a>(&self, line: &'a [u8]) -> &'a [u8] {
        // SAFETY: `self.taxon_end + 1 <= self.length_end < line.len()` (between 3rd and 4th tabs).
        unsafe { line.get_unchecked(self.taxon_end + 1..self.length_end) }
    }

    #[inline]
    fn hitlist<'a>(&self, line: &'a [u8]) -> &'a [u8] {
        // SAFETY: `self.length_end + 1 <= self.hitlist_end <= line.len()` (after 4th tab, before line ending).
        unsafe { line.get_unchecked(self.length_end + 1..self.hitlist_end) }
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use crate::output::error::{FormatError, HitListError, KrakenOutputError};
    use crate::output::{KrakenOutputReader, ReadLength, Status};
    use crate::{Taxid, TaxidParseError};

    #[test]
    fn owned_text_entry_reuses_the_buffer_and_preserves_the_original_line() {
        let input = b"C\tr\tGroup (taxid 2)\t001|2\t2:Q\r\n";
        let entry = KrakenOutputReader::new(input.as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let ptr = entry.as_byte_slice_entry().into_parts().0.as_ptr();
        let entry = entry.try_into_string_entry().unwrap();
        assert_eq!(entry.as_deref().into_parts().0.as_ptr(), ptr);
        assert_eq!(entry.as_str_entry().into_parts().0.as_bytes(), input);
        assert_eq!(
            entry.try_str_entry().unwrap().into_parts().0.as_bytes(),
            input
        );
        assert_eq!(entry.into_byte_vec_entry().into_parts().0, input);
    }

    #[test]
    fn cow_entry_borrows_slices_and_moves_owned_buffers() {
        let input = b"C\tr1\t2\t10\t2:5\n";
        let entry = KrakenOutputReader::new(input.as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let ptr = entry.seqid().as_ptr();
        let borrowed = entry.as_ref().into_cow_entry();
        assert!(matches!(borrowed.as_ref().into_parts().0, Cow::Borrowed(_)));
        assert_eq!(borrowed.seqid().as_ptr(), ptr);

        let owned = entry.into_cow_entry();
        assert!(matches!(owned.as_ref().into_parts().0, Cow::Owned(_)));
        assert_eq!(owned.seqid().as_ptr(), ptr);
    }

    #[test]
    fn unrecognized_columns_remain_accessible_as_bytes() {
        let mut reader =
            KrakenOutputReader::with_capacity(1, b"unknown\tid\t\xff\tbad\t0:Q\n".as_slice());
        let entry = reader.borrowed_entry().unwrap().unwrap();
        assert_eq!(entry.status(), b"unknown");
        assert_eq!(entry.seqid(), b"id");
        assert_eq!(entry.taxon(), b"\xff");
        assert_eq!(entry.length(), b"bad");
        assert_eq!(entry.hitlist(), b"0:Q");
        assert_eq!(entry.parse_status(), Err(KrakenOutputError::InvalidStatus));
        assert_eq!(
            entry.parse_taxon(),
            Err(KrakenOutputError::InvalidTaxid(
                TaxidParseError::InvalidFormat
            ))
        );
        assert_eq!(entry.parse_lengths(), Err(KrakenOutputError::InvalidLength));
        assert_eq!(entry.hits(), Err(KrakenOutputError::InvalidLength));
        assert_eq!(entry.parse_hits(), Err(KrakenOutputError::InvalidLength));
        assert_eq!(entry.try_fields(), Err(KrakenOutputError::InvalidStatus));
    }

    #[test]
    fn write_and_encode_normalize_line_endings_to_lf() {
        for input in [
            b"C\tr1\t2\t10\t2:5\n".as_slice(),
            b"C\tr1\t2\t10\t2:5\r\n",
            b"C\tr1\t2\t10\t2:5",
        ] {
            let entry = KrakenOutputReader::new(input)
                .owned_entry()
                .unwrap()
                .unwrap();
            let mut out = Vec::new();
            entry.write(&mut out).unwrap();
            assert_eq!(out, b"C\tr1\t2\t10\t2:5\n");
            out.clear();
            entry.encode_into_vec(&mut out);
            assert_eq!(out, b"C\tr1\t2\t10\t2:5\n");
            out.clear();
            entry.encode_into_buf(&mut out);
            assert_eq!(out, b"C\tr1\t2\t10\t2:5\n");
        }
    }

    #[test]
    fn encode_into_buf_keeps_prefix_when_a_fixed_buffer_fills() {
        let entry = KrakenOutputReader::new(b"C\tr1\t2\t10\t2:5\n".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let mut out = [0u8; 5];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            entry.encode_into_buf(&mut out.as_mut_slice());
        }));
        assert!(result.is_err());
        assert_eq!(&out, b"C\tr1\t");
    }

    #[test]
    fn check_layers_separate_formatting_hits_and_lightweight_consistency() {
        let trailing = KrakenOutputReader::new(b"U\tr\t0\t10\t0:0\r".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        assert_eq!(
            trailing.check(),
            Err(KrakenOutputError::Format(
                FormatError::TrailingCarriageReturn {
                    field: "hitlist",
                    index: 3,
                }
            ))
        );

        let bad_hits_consistent_header =
            KrakenOutputReader::new(b"C\tr\t2\t10\tinvalid_token\n".as_slice())
                .owned_entry()
                .unwrap()
                .unwrap();
        assert_eq!(bad_hits_consistent_header.check_consistency(), Ok(()));
        assert_eq!(
            bad_hits_consistent_header.check_hits(),
            Err(KrakenOutputError::Hits(HitListError::InvalidLca {
                offset: 0
            }))
        );

        let mismatch = KrakenOutputReader::new(b"U\tr\t2\t10\t2:Q\n".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        assert_eq!(
            mismatch.check(),
            Err(KrakenOutputError::StatusTaxidMismatch {
                status: Status::Unclassified,
                taxid: Taxid::new(2),
            })
        );

        let quick_mismatch = KrakenOutputReader::new(b"C\tr\t2\t10|12\t562:Q\n".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        assert_eq!(
            quick_mismatch.parse_lengths().unwrap(),
            ReadLength::Paired(10, 12)
        );
        assert_eq!(
            quick_mismatch.check(),
            Err(KrakenOutputError::QuickTaxidMismatch {
                taxon_taxid: Taxid::new(2),
                quick_taxid: Taxid::new(562),
            })
        );
    }

    #[test]
    fn invalid_entry_utf8_reports_an_offset_within_the_line() {
        let input = b"C\tid\xff\t2\t42\t2:Q\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let entry = reader.borrowed_entry().unwrap().unwrap();
        assert_eq!(entry.seqid(), b"id\xff");
        assert_eq!(entry.try_str_entry().unwrap_err().valid_up_to(), 4);
    }
}
