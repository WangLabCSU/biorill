use std::borrow::Cow;
use std::io::{self, Write};
use std::ops::Deref;

use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::{AsBytes, AsStr, FromUtf8Error, IntoCow, Utf8Error};

mod from;

use super::encode::{self, VecSink};
use super::{FragmentHits, KrakenOutputFields, ReadLength, Status, TaxonLabel};
use crate::output::domain::check;
use crate::output::error::{HitListError, KrakenOutputError};

/// One complete Kraken output line in a single buffer, including its original line ending.
///
/// Borrow the sequence ID as bytes with [`Self::seqid`] or as text with
/// [`Self::try_str_seqid`]. Borrow raw columns with [`Self::status`],
/// [`Self::taxon`], [`Self::length`], and [`Self::hitlist`].
/// Parse structured fields on demand with [`Self::parse_status`], [`Self::parse_taxon`],
/// [`Self::parse_lengths`], or [`Self::parse_hits`].
/// Use [`Self::fields`] to borrow all five columns as editable [`KrakenOutputFields`]
/// without parsing them.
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

impl KrakenOutputEntry<Vec<u8>> {
    /// Creates an owned entry directly from typed values in a single contiguous buffer.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::Format`] or [`KrakenOutputError::EmptyTerm`] if
    /// `seqid` or a supplied taxon name cannot be framed in a single TSV line.
    pub fn from_typed<S: AsBytes>(
        status: Status,
        seqid: impl AsBytes,
        taxon: &TaxonLabel<S>,
        hits: &FragmentHits,
    ) -> Result<Self, KrakenOutputError> {
        let seqid = seqid.as_bytes();
        check::check_column("seqid", seqid)?;
        taxon.check_format()?;

        let mut line = Vec::with_capacity(seqid.len() + 32);
        let mut sink = VecSink(&mut line);
        sink.0.push(status.as_byte());
        let status_end = sink.0.len();
        sink.0.push(b'\t');
        sink.0.extend_from_slice(seqid);
        let seqid_end = sink.0.len();
        sink.0.push(b'\t');
        let _ = encode::encode_taxon_label(taxon, &mut sink);
        let taxon_end = sink.0.len();
        sink.0.push(b'\t');
        let _ = encode::encode_read_length(hits.lengths(), &mut sink);
        let length_end = sink.0.len();
        sink.0.push(b'\t');
        let _ = encode::encode_fragment_hitlist(hits, &mut sink);
        let hitlist_end = sink.0.len();
        sink.0.push(b'\n');

        Ok(Self {
            line,
            layout: RecordLayout {
                status_end,
                seqid_end,
                taxon_end,
                length_end,
                hitlist_end,
            },
        })
    }

    /// Validates TSV framing and encodes [`KrakenOutputFields`] into a single
    /// contiguous owned [`KrakenOutputEntry`] in one pass, without re-parsing.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::Format`] if any column contains `\t`, `\n`,
    /// or a trailing `\r` in the hit list.
    pub fn try_from_fields<S: AsBytes>(
        fields: &KrakenOutputFields<S>,
    ) -> Result<Self, KrakenOutputError> {
        fields.check_format()?;
        let status = fields.status.as_bytes();
        let seqid = fields.seqid.as_bytes();
        let taxon = fields.taxon.as_bytes();
        let length = fields.length.as_bytes();
        let hitlist = fields.hitlist.as_bytes();

        let status_end = status.len();
        let seqid_end = status_end + 1 + seqid.len();
        let taxon_end = seqid_end + 1 + taxon.len();
        let length_end = taxon_end + 1 + length.len();
        let hitlist_end = length_end + 1 + hitlist.len();

        let mut line = Vec::with_capacity(hitlist_end + 1);
        encode::encode_columns_into_vec(status, seqid, taxon, length, hitlist, &mut line);
        Ok(Self {
            line,
            layout: RecordLayout {
                status_end,
                seqid_end,
                taxon_end,
                length_end,
                hitlist_end,
            },
        })
    }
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

    /// Borrows the sequence identifier as UTF-8 text.
    ///
    /// # Errors
    /// Returns [`Utf8Error`] with a byte offset within the identifier.
    #[inline]
    pub fn try_str_seqid(&self) -> Result<&str, Utf8Error> {
        self.seqid().try_borrow_str()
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

    /// Borrows all five columns as editable [`KrakenOutputFields`] without parsing them.
    #[inline]
    pub fn fields(&self) -> KrakenOutputFields<&[u8]> {
        KrakenOutputFields::new(
            self.status(),
            self.seqid(),
            self.taxon(),
            self.length(),
            self.hitlist(),
        )
    }

    /// Returns the classification status. Codes other than `C` and `U`
    /// produce [`KrakenOutputError::InvalidStatus`].
    #[inline]
    pub fn parse_status(&self) -> Result<Status, KrakenOutputError> {
        Status::parse(self.status())
    }

    /// Parses the numeric taxonomy ID and, when Kraken used `--use-names`, borrows the taxon name.
    #[inline]
    pub fn parse_taxon(&self) -> Result<TaxonLabel<&[u8]>, KrakenOutputError> {
        TaxonLabel::parse(self.taxon())
    }

    /// Parses the read length column into a single or paired [`ReadLength`] without scanning hits.
    #[inline]
    pub fn parse_lengths(&self) -> Result<ReadLength, HitListError> {
        ReadLength::parse(self.length())
    }

    /// Pairs each read length with its decoded k-mer hit list.
    /// Invalid lengths, mate boundaries, or malformed k-mer runs return an error.
    #[inline]
    pub fn parse_hits(&self) -> Result<FragmentHits, HitListError> {
        FragmentHits::parse(self.length(), self.hitlist())
    }

    /// Checks formatting, all five columns, and cross-field consistency in order,
    /// without allocating.
    pub fn check(&self) -> Result<(), KrakenOutputError> {
        self.check_format()?;
        let status = self.parse_status()?;
        let taxon = self.parse_taxon()?;
        let quick_taxid = FragmentHits::check_raw(self.length(), self.hitlist())?;
        check::check_consistency(status, taxon.taxid(), quick_taxid)
    }

    /// Checks for a trailing carriage return in the final column.
    /// CRLF line endings are accepted.
    #[inline]
    pub fn check_format(&self) -> Result<(), KrakenOutputError> {
        check::check_trailing_cr("hitlist", self.hitlist()).map_err(KrakenOutputError::from)
    }

    /// Checks cross-field consistency between status, taxon ID, and quick-mode `<taxid>:Q`.
    pub fn check_consistency(&self) -> Result<(), KrakenOutputError> {
        let status = self.parse_status()?;
        let taxon = self.parse_taxon()?;
        let quick_taxid = FragmentHits::check_raw(self.length(), self.hitlist())?;
        check::check_consistency(status, taxon.taxid(), quick_taxid)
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
    /// Panics if `buf` cannot accept the record.
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        if let Some(record) = self.lf_terminated_bytes() {
            buf.put_slice(record);
        } else {
            buf.put_slice(self.line_without_ending());
            buf.put_u8(b'\n');
        }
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
    use crate::output::{
        FragmentHits, KrakenOutputEntry, KrakenOutputFields, KrakenOutputReader, Lca, ReadHits,
        ReadLength, Status, TaxonLabel,
    };
    use crate::Taxid;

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
        assert_eq!(entry.try_str_seqid().unwrap(), "id");
        assert_eq!(entry.taxon(), b"\xff");
        assert_eq!(entry.length(), b"bad");
        assert_eq!(entry.hitlist(), b"0:Q");
        assert_eq!(entry.parse_status(), Err(KrakenOutputError::InvalidStatus));
        assert_eq!(entry.parse_taxon(), Err(KrakenOutputError::InvalidTaxid));
        assert_eq!(entry.parse_lengths(), Err(HitListError::InvalidLength));
        assert_eq!(entry.parse_hits(), Err(HitListError::InvalidLength));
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
    fn from_typed_and_try_from_fields_build_valid_contiguous_entries() {
        let ecoli = Taxid::new(562);
        let hits = FragmentHits::single(ReadHits::from_runs(50, [Lca::taxon(ecoli, 16).unwrap()]));
        let entry = KrakenOutputEntry::from_typed(
            Status::Classified,
            "read1",
            &TaxonLabel::with_term(ecoli, "E. coli"),
            &hits,
        )
        .unwrap();
        assert_eq!(entry.seqid(), b"read1");
        assert_eq!(
            entry.parse_taxon().unwrap(),
            TaxonLabel::with_term(ecoli, b"E. coli".as_slice())
        );
        assert_eq!(entry.parse_hits().unwrap(), hits);

        let fields = KrakenOutputFields::from_typed(
            Status::Classified,
            "read1",
            &TaxonLabel::with_term(ecoli, "E. coli"),
            &hits,
        );
        let from_fields = KrakenOutputEntry::try_from_fields(&fields).unwrap();
        assert_eq!(entry, from_fields);
        assert_eq!(
            entry.into_parts().0,
            b"C\tread1\tE. coli (taxid 562)\t50\t562:16\n"
        );
    }

    #[test]
    fn check_reports_trailing_cr_and_cross_field_mismatches() {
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
    fn invalid_seqid_utf8_reports_an_offset_within_the_identifier() {
        let input = b"C\tid\xff\t2\t42\t2:Q\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let entry = reader.borrowed_entry().unwrap().unwrap();
        assert_eq!(entry.seqid(), b"id\xff");
        assert_eq!(entry.try_str_seqid().unwrap_err().valid_up_to(), 2);
    }
}
