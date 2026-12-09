use std::borrow::Cow;
use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::{AsBytes, AsStr, IntoCow, Utf8Error};

mod from;
mod from_entry;

use super::encode::{self, BufMutSink, VecSink};
use super::{FragmentHits, KrakenOutputEntry, ReadLength, Status, TaxonLabel};
use crate::output::domain::check;
use crate::output::error::{FieldFromUtf8Error, FieldUtf8Error, HitListError, KrakenOutputError};

/// A Kraken output record with five individually editable columns.
///
/// Borrow columns from a reader with
/// [`KrakenOutputReader::borrowed_fields`](crate::output::KrakenOutputReader::borrowed_fields)
/// or [`KrakenOutputEntry::fields`] without parsing complex columns.
/// Edit individual columns directly (for example with [`Self::into_cow_fields`] or
/// [`BytesMut`]) while untouched columns remain unparsed and uncopied, or construct
/// directly from typed values with [`Self::from_typed`].
///
/// ```
/// use biorill_kraken::output::{FragmentHits, KrakenOutputFields, Lca, ReadHits, Status, TaxonLabel};
/// use biorill_kraken::Taxid;
///
/// let ecoli = Taxid::new(562);
/// let fields = KrakenOutputFields::from_typed(
///     Status::Classified,
///     "sample/read42",
///     &TaxonLabel::from_taxid(ecoli),
///     &FragmentHits::paired(
///         ReadHits::from_runs(98, [Lca::taxon(ecoli, 13).unwrap()]),
///         ReadHits::from_runs(94, [Lca::ambiguous(4).unwrap(), Lca::no_hit(2).unwrap()]),
///     ),
/// );
/// fields.check()?;
/// let mut out = Vec::new();
/// fields.write(&mut out)?;
/// assert_eq!(out, b"C\tsample/read42\t562\t98|94\t562:13 |:| A:4 0:2\n");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct KrakenOutputFields<T> {
    /// Classification status column (`C` or `U`).
    pub status: T,
    /// Sequence identifier from the FASTA or FASTQ header.
    pub seqid: T,
    /// Taxon column (`562` or `Bacteria (taxid 2)`).
    pub taxon: T,
    /// Read length column (`150` or `98|94`).
    pub length: T,
    /// K-mer hit list column (`562:13 |:| 0:2`, `562:Q`, or `0:0`).
    pub hitlist: T,
}

impl KrakenOutputFields<Vec<u8>> {
    /// Creates owned fields directly from typed values without encoding them as text first.
    pub fn from_typed<S: AsBytes>(
        status: Status,
        seqid: impl AsBytes,
        taxon: &TaxonLabel<S>,
        hits: &FragmentHits,
    ) -> Self {
        let mut taxon_buf = Vec::new();
        let _ = encode::encode_taxon_label(taxon, &mut VecSink(&mut taxon_buf));
        let mut length_buf = Vec::new();
        let _ = encode::encode_read_length(hits.lengths(), &mut VecSink(&mut length_buf));
        let mut hitlist_buf = Vec::new();
        let _ = encode::encode_fragment_hitlist(hits, &mut VecSink(&mut hitlist_buf));
        Self {
            status: vec![status.as_byte()],
            seqid: seqid.into_bytes(),
            taxon: taxon_buf,
            length: length_buf,
            hitlist: hitlist_buf,
        }
    }

    /// Encodes `status` into the status column, reusing its allocation.
    #[inline]
    pub fn set_status(&mut self, status: Status) {
        self.status.clear();
        self.status.push(status.as_byte());
    }

    /// Encodes `taxon` into the taxon column, reusing its allocation.
    #[inline]
    pub fn set_taxon<S: AsBytes>(&mut self, taxon: &TaxonLabel<S>) {
        self.taxon.clear();
        let _ = encode::encode_taxon_label(taxon, &mut VecSink(&mut self.taxon));
    }

    /// Encodes `hits` into the length and hit list columns, reusing their allocations.
    #[inline]
    pub fn set_hits(&mut self, hits: &FragmentHits) {
        self.length.clear();
        let _ = encode::encode_read_length(hits.lengths(), &mut VecSink(&mut self.length));
        self.hitlist.clear();
        let _ = encode::encode_fragment_hitlist(hits, &mut VecSink(&mut self.hitlist));
    }
}

impl KrakenOutputFields<Cow<'_, [u8]>> {
    /// Replaces the status column with a static byte slice without allocating.
    #[inline]
    pub fn set_status(&mut self, status: Status) {
        self.status = Cow::Borrowed(status.as_bytes());
    }

    /// Encodes `taxon` into the taxon column without touching any other column.
    #[inline]
    pub fn set_taxon<S: AsBytes>(&mut self, taxon: &TaxonLabel<S>) {
        let mut buf = Vec::new();
        let _ = encode::encode_taxon_label(taxon, &mut VecSink(&mut buf));
        self.taxon = Cow::Owned(buf);
    }

    /// Encodes `hits` into the length and hit list columns without touching any other column.
    #[inline]
    pub fn set_hits(&mut self, hits: &FragmentHits) {
        let mut length = Vec::new();
        let _ = encode::encode_read_length(hits.lengths(), &mut VecSink(&mut length));
        let mut hitlist = Vec::new();
        let _ = encode::encode_fragment_hitlist(hits, &mut VecSink(&mut hitlist));
        self.length = Cow::Owned(length);
        self.hitlist = Cow::Owned(hitlist);
    }
}

impl KrakenOutputFields<BytesMut> {
    /// Encodes `status` into the status column, reusing its allocation.
    #[inline]
    pub fn set_status(&mut self, status: Status) {
        self.status.clear();
        self.status.put_u8(status.as_byte());
    }

    /// Encodes `taxon` into the taxon column, reusing its allocation.
    #[inline]
    pub fn set_taxon<S: AsBytes>(&mut self, taxon: &TaxonLabel<S>) {
        self.taxon.clear();
        let _ = encode::encode_taxon_label(taxon, &mut BufMutSink(&mut self.taxon));
    }

    /// Encodes `hits` into the length and hit list columns, reusing their allocations.
    #[inline]
    pub fn set_hits(&mut self, hits: &FragmentHits) {
        self.length.clear();
        let _ = encode::encode_read_length(hits.lengths(), &mut BufMutSink(&mut self.length));
        self.hitlist.clear();
        let _ = encode::encode_fragment_hitlist(hits, &mut BufMutSink(&mut self.hitlist));
    }
}

impl<T> KrakenOutputFields<T> {
    /// Takes the five raw columns as supplied.
    #[inline]
    pub fn new(status: T, seqid: T, taxon: T, length: T, hitlist: T) -> Self {
        Self {
            status,
            seqid,
            taxon,
            length,
            hitlist,
        }
    }

    /// Borrows all five columns without copying.
    #[inline]
    pub fn as_ref(&self) -> KrakenOutputFields<&T> {
        KrakenOutputFields {
            status: &self.status,
            seqid: &self.seqid,
            taxon: &self.taxon,
            length: &self.length,
            hitlist: &self.hitlist,
        }
    }

    /// Borrows all five columns through one level of dereference, for example `String` to `&str`.
    #[inline]
    pub fn as_deref(&self) -> KrakenOutputFields<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    /// Converts all five columns to copy-on-write storage.
    /// Slices stay borrowed, and owned vectors and strings keep their allocations.
    #[inline]
    pub fn into_cow_fields<'a>(self) -> KrakenOutputFields<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        self.map_fields(IntoCow::into_cow)
    }

    #[inline]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> KrakenOutputFields<U> {
        KrakenOutputFields {
            status: map(self.status),
            seqid: map(self.seqid),
            taxon: map(self.taxon),
            length: map(self.length),
            hitlist: map(self.hitlist),
        }
    }
}

impl<T: AsBytes> KrakenOutputFields<T> {
    /// Borrows the sequence identifier as UTF-8 text.
    #[inline]
    pub fn try_str_seqid(&self) -> Result<&str, Utf8Error> {
        self.seqid.try_borrow_str()
    }

    /// Parses the classification status (`C` or `U`).
    #[inline]
    pub fn parse_status(&self) -> Result<Status, KrakenOutputError> {
        Status::parse(self.status.as_bytes())
    }

    /// Parses the taxonomy ID and borrows any taxon name (`--use-names`).
    #[inline]
    pub fn parse_taxon(&self) -> Result<TaxonLabel<&[u8]>, KrakenOutputError> {
        TaxonLabel::parse(self.taxon.as_bytes())
    }

    /// Parses the single or paired read length without scanning the hit list.
    #[inline]
    pub fn parse_lengths(&self) -> Result<ReadLength, HitListError> {
        ReadLength::parse(self.length.as_bytes())
    }

    /// Pairs each read length with its decoded k-mer hit list.
    #[inline]
    pub fn parse_hits(&self) -> Result<FragmentHits, HitListError> {
        FragmentHits::parse(self.length.as_bytes(), self.hitlist.as_bytes())
    }

    /// Checks formatting, all five columns, and cross-field consistency in order,
    /// without allocating.
    pub fn check(&self) -> Result<(), KrakenOutputError> {
        self.check_format()?;
        let status = self.parse_status()?;
        let taxon = self.parse_taxon()?;
        let quick_taxid = FragmentHits::check_raw(self.length.as_bytes(), self.hitlist.as_bytes())?;
        check::check_consistency(status, taxon.taxid(), quick_taxid)
    }

    /// Checks that all five columns satisfy Kraken output TSV framing (no tabs or line feeds,
    /// and no trailing carriage return in the final column).
    pub fn check_format(&self) -> Result<(), KrakenOutputError> {
        check::check_column("status", self.status.as_bytes())?;
        check::check_column("seqid", self.seqid.as_bytes())?;
        check::check_column("taxon", self.taxon.as_bytes())?;
        check::check_column("length", self.length.as_bytes())?;
        check::check_last_column("hitlist", self.hitlist.as_bytes())?;
        Ok(())
    }

    /// Checks cross-field consistency between status, taxon ID, and quick-mode `<taxid>:Q`.
    pub fn check_consistency(&self) -> Result<(), KrakenOutputError> {
        let status = self.parse_status()?;
        let taxon = self.parse_taxon()?;
        let quick_taxid = FragmentHits::check_raw(self.length.as_bytes(), self.hitlist.as_bytes())?;
        check::check_consistency(status, taxon.taxid(), quick_taxid)
    }

    /// Writes the five columns verbatim with tab delimiters and an LF ending.
    ///
    /// # Errors
    /// Returns the writer's error if the record cannot be written in full.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        encode::write_columns(
            self.status.as_bytes(),
            self.seqid.as_bytes(),
            self.taxon.as_bytes(),
            self.length.as_bytes(),
            self.hitlist.as_bytes(),
            writer,
        )
    }

    /// Appends the record to `buf` in the same Kraken output format as [`Self::write`].
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        encode::encode_columns_into_vec(
            self.status.as_bytes(),
            self.seqid.as_bytes(),
            self.taxon.as_bytes(),
            self.length.as_bytes(),
            self.hitlist.as_bytes(),
            buf,
        );
    }

    /// Appends the record to `buf` in the same Kraken output format as [`Self::write`].
    ///
    /// # Panics
    /// Panics if `buf` cannot accept the record.
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        encode::encode_columns_into_buf(
            self.status.as_bytes(),
            self.seqid.as_bytes(),
            self.taxon.as_bytes(),
            self.length.as_bytes(),
            self.hitlist.as_bytes(),
            buf,
        );
    }

    /// Validates TSV framing and encodes these fields into a single contiguous owned
    /// [`KrakenOutputEntry`] in one pass, without re-parsing.
    #[inline]
    pub fn try_into_owned_entry(&self) -> Result<KrakenOutputEntry<Vec<u8>>, KrakenOutputError> {
        KrakenOutputEntry::try_from_fields(self)
    }

    /// Borrows all five columns as byte slices without copying.
    #[inline]
    pub fn as_byte_slice_fields(&self) -> KrakenOutputFields<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts all five columns to owned byte vectors, reusing allocations where possible.
    #[inline]
    pub fn into_byte_vec_fields(self) -> KrakenOutputFields<Vec<u8>> {
        self.map_fields(AsBytes::into_bytes)
    }

    /// Converts all five columns to boxed byte slices. Excess capacity may be released.
    #[inline]
    pub fn into_boxed_slice_fields(self) -> KrakenOutputFields<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts all five columns to shared [`Bytes`].
    #[inline]
    pub fn into_bytes_fields(self) -> KrakenOutputFields<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts all five columns to owned mutable [`BytesMut`].
    #[inline]
    pub fn into_bytes_mut_fields(self) -> KrakenOutputFields<BytesMut> {
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows all five columns as UTF-8 text.
    /// Error offsets are relative to the first invalid column.
    #[inline]
    pub fn try_str_fields(&self) -> Result<KrakenOutputFields<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Converts all five columns to owned strings, reusing allocations where possible.
    /// On failure, the error retains the first invalid column's name and original storage.
    #[inline]
    pub fn try_into_string_fields(
        self,
    ) -> Result<KrakenOutputFields<String>, FieldFromUtf8Error<T>> {
        self.try_map_fields(|field, value| {
            value
                .try_into_string()
                .map_err(|source| FieldFromUtf8Error { field, source })
        })
    }

    fn try_map_fields<U, E>(
        self,
        map: impl Fn(&'static str, T) -> Result<U, E>,
    ) -> Result<KrakenOutputFields<U>, E> {
        Ok(KrakenOutputFields {
            status: map("status", self.status)?,
            seqid: map("seqid", self.seqid)?,
            taxon: map("taxon", self.taxon)?,
            length: map("length", self.length)?,
            hitlist: map("hitlist", self.hitlist)?,
        })
    }
}

impl<T: AsStr> KrakenOutputFields<T> {
    /// Borrows all five columns as UTF-8 text without copying or scanning them.
    #[inline]
    pub fn as_str_fields(&self) -> KrakenOutputFields<&str> {
        self.as_ref().map_fields(AsStr::as_str)
    }

    /// Converts all five columns to owned strings without checking UTF-8 again.
    #[inline]
    pub fn into_string_fields(self) -> KrakenOutputFields<String> {
        self.map_fields(AsStr::into_string)
    }
}

impl<T: fmt::Display> fmt::Display for KrakenOutputFields<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}",
            self.status, self.seqid, self.taxon, self.length, self.hitlist
        )
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;
    use std::rc::Rc;

    use crate::output::error::{FormatError, KrakenOutputError};
    use crate::output::{
        FragmentHits, KrakenOutputFields, KrakenOutputReader, Lca, ReadHits, ReadLength, Status,
        TaxonLabel,
    };
    use crate::Taxid;

    #[test]
    fn editing_seqid_with_cow_leaves_hitlist_borrowed_and_unparsed() {
        let input = b"C\tr1\tBacteria (taxid 2)\t98|94\tnot_parsed_hits\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let mut fields = reader.borrowed_fields().unwrap().unwrap().into_cow_fields();
        fields.seqid.to_mut().extend_from_slice(b"/1");
        assert!(matches!(fields.hitlist, Cow::Borrowed(_)));

        let mut output = Vec::new();
        fields.write(&mut output).unwrap();
        assert_eq!(
            output,
            b"C\tr1/1\tBacteria (taxid 2)\t98|94\tnot_parsed_hits\n"
        );
    }

    #[test]
    fn typed_setters_update_selected_columns_while_keeping_others_untouched() {
        let input = b"C\tr1\tBacteria (taxid 2)\t98|94\t2:64 |:| 0:10\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let mut fields = reader.borrowed_fields().unwrap().unwrap().into_cow_fields();
        fields.set_status(Status::Unclassified);
        fields.set_taxon(&TaxonLabel::from_taxid(Taxid::UNCLASSIFIED));
        assert!(matches!(fields.status, Cow::Borrowed(b"U")));
        assert!(matches!(fields.seqid, Cow::Borrowed(b"r1")));
        assert!(matches!(fields.hitlist, Cow::Borrowed(b"2:64 |:| 0:10")));
        fields.check().unwrap();

        let mut out = Vec::new();
        fields.encode_into_vec(&mut out);
        assert_eq!(out, b"U\tr1\t0\t98|94\t2:64 |:| 0:10\n");

        fields.set_hits(&FragmentHits::quick_paired(98, 94, Taxid::UNCLASSIFIED));
        assert_eq!(fields.parse_lengths().unwrap(), ReadLength::Paired(98, 94));
        assert_eq!(fields.hitlist.as_ref(), b"0:Q");
        fields.check().unwrap();
    }

    #[test]
    fn from_typed_encodes_all_columns_and_roundtrips() {
        let ecoli = Taxid::new(562);
        let hits = FragmentHits::paired(
            ReadHits::from_runs(98, [Lca::taxon(ecoli, 13).unwrap()]),
            ReadHits::from_runs(94, [Lca::ambiguous(4).unwrap(), Lca::no_hit(2).unwrap()]),
        );
        let fields = KrakenOutputFields::from_typed(
            Status::Classified,
            "read42",
            &TaxonLabel::with_term(ecoli, "E. coli"),
            &hits,
        );
        fields.check().unwrap();
        assert_eq!(fields.parse_status().unwrap(), Status::Classified);
        assert_eq!(fields.seqid, b"read42");
        assert_eq!(
            fields.parse_taxon().unwrap(),
            TaxonLabel::with_term(ecoli, b"E. coli".as_slice())
        );
        assert_eq!(fields.parse_hits().unwrap(), hits);
        let text = fields.try_str_fields().unwrap();
        assert_eq!(
            text.to_string(),
            "C\tread42\tE. coli (taxid 562)\t98|94\t562:13 |:| A:4 0:2\n"
        );
    }

    #[test]
    fn generic_as_deref_and_shared_text_columns_borrow_original_storage() {
        let mut reader = KrakenOutputReader::new(b"C\tread1\t2\t42\t2:Q".as_slice());
        let fields = reader
            .owned_fields()
            .unwrap()
            .unwrap()
            .try_into_string_fields()
            .unwrap()
            .map_fields(Rc::new);
        let seqid = &fields.seqid;
        assert_eq!(fields.as_byte_slice_fields().seqid.as_ptr(), seqid.as_ptr());
        assert_eq!(
            fields.try_str_fields().unwrap().seqid.as_ptr(),
            seqid.as_ptr()
        );
        assert_eq!(fields.as_deref().seqid.as_ptr(), seqid.as_ptr());
    }

    #[test]
    fn invalid_utf8_returns_the_original_column() {
        let fields = KrakenOutputReader::new(b"U\ta\xff\t0\t1\t0:Q".as_slice())
            .owned_fields()
            .unwrap()
            .unwrap();
        let pointer = fields.seqid.as_ptr();
        let borrowed = fields.try_str_fields().unwrap_err();
        assert_eq!(borrowed.field, "seqid");
        assert_eq!(borrowed.source.valid_up_to(), 1);
        let error = fields.try_into_string_fields().unwrap_err();
        assert_eq!(error.field, "seqid");
        let seqid = error.source.into_inner();
        assert_eq!(seqid.as_ptr(), pointer);
        assert_eq!(seqid, b"a\xff");
    }

    #[test]
    fn check_format_rejects_tabs_line_feeds_and_trailing_cr() {
        let mut fields = KrakenOutputFields::new("C", "r\t1", "2", "10", "2:5");
        assert_eq!(
            fields.check_format(),
            Err(KrakenOutputError::Format(FormatError::UnexpectedTab {
                field: "seqid",
                index: 1,
            }))
        );
        fields.seqid = "r1";
        fields.taxon = "Bad\nName (taxid 2)";
        assert_eq!(
            fields.check_format(),
            Err(KrakenOutputError::Format(FormatError::UnexpectedLineFeed {
                field: "taxon",
                index: 3,
            }))
        );
        fields.taxon = "2";
        fields.hitlist = "2:5\r";
        assert_eq!(
            fields.check_format(),
            Err(KrakenOutputError::Format(
                FormatError::TrailingCarriageReturn {
                    field: "hitlist",
                    index: 3,
                }
            ))
        );
    }
}
