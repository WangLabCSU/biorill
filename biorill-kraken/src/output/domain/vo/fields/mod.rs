use std::borrow::Cow;
use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::{AsBytes, AsStr, IntoCow};

mod from;
mod from_entry;

use super::encode;
use super::{Hits, Status, TaxonLabel};
use crate::output::domain::check;
use crate::output::error::{FieldFromUtf8Error, FieldUtf8Error, KrakenOutputError};

/// An editable Kraken output record with typed lightweight columns and lazy hit-list storage.
///
/// `status`, `taxon`'s numeric ID, and read length(s) inside [`Hits`] are stored directly as
/// typed values so single/paired parity is upheld by construction and lightweight columns can
/// be inspected or edited without formatting or reparsing text. Only the variable-length text
/// payloads (`seqid`, any `--use-names` taxon name, and unparsed hits in [`Hits::Raw`]) are
/// parameterized over storage `T`.
///
/// Obtain editable fields from a [`KrakenOutputEntry`](crate::output::KrakenOutputEntry) via
/// [`KrakenOutputEntry::try_fields`](crate::output::KrakenOutputEntry::try_fields) or
/// [`Self::try_from_entry`] while keeping the hit list unparsed in [`Hits::Raw`], or construct
/// directly with [`Self::new`] from typed values without encoding them as text first.
///
/// ```
/// use biorill_kraken::output::{Hits, KrakenOutputFields, Lca, LcaList, Status, TaxonLabel};
/// use biorill_kraken::Taxid;
///
/// let ecoli = Taxid::new(562);
/// let fields = KrakenOutputFields::new(
///     Status::Classified,
///     "sample/read42",
///     TaxonLabel::from_taxid(ecoli),
///     Hits::Paired(
///         (98, LcaList::from_runs([Lca::taxon(ecoli, 13).unwrap()])),
///         (94, LcaList::from_runs([Lca::ambiguous(4).unwrap(), Lca::no_hit(2).unwrap()])),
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
    /// Classification status (`C` or `U`).
    pub status: Status,
    /// Sequence identifier from the FASTA or FASTQ header.
    pub seqid: T,
    /// Assigned taxonomy ID and optional `--use-names` taxon name.
    pub taxon: TaxonLabel<T>,
    /// Coupled read length(s) and k-mer hit list, either unparsed in [`Hits::Raw`] or decoded.
    pub hits: Hits<T>,
}

impl<T> KrakenOutputFields<T> {
    /// Creates a record from typed header values, a sequence identifier, and hits.
    ///
    /// Call [`Self::check`] or [`Self::check_format`] to validate supplied text and
    /// cross-field consistency before writing.
    #[inline]
    pub fn new(status: Status, seqid: T, taxon: TaxonLabel<T>, hits: Hits<T>) -> Self {
        Self {
            status,
            seqid,
            taxon,
            hits,
        }
    }

    /// Borrows the text payloads (`seqid`, any taxon name, and raw hits) without copying.
    /// Decoded [`Hits::Single`] and [`Hits::Paired`] lists are cloned.
    #[inline]
    pub fn as_ref(&self) -> KrakenOutputFields<&T> {
        KrakenOutputFields {
            status: self.status,
            seqid: &self.seqid,
            taxon: self.taxon.as_ref(),
            hits: self.hits.as_ref(),
        }
    }

    /// Borrows the text payloads through one level of dereference, for example `String` to `&str`.
    /// Decoded [`Hits::Single`] and [`Hits::Paired`] lists are cloned.
    #[inline]
    pub fn as_deref(&self) -> KrakenOutputFields<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    /// Converts the text payloads to copy-on-write storage without copying decoded hit lists.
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
            status: self.status,
            seqid: map(self.seqid),
            taxon: self.taxon.map_term(&map),
            hits: self.hits.map_raw(map),
        }
    }
}

impl<T: AsBytes> KrakenOutputFields<T> {
    /// Checks formatting, hit list validity, and cross-field consistency in order,
    /// without allocating.
    ///
    /// # Errors
    /// Returns the first [`KrakenOutputError`] encountered.
    pub fn check(&self) -> Result<(), KrakenOutputError> {
        self.check_format()?;
        self.check_hits()?;
        self.check_consistency()
    }

    /// Checks that all text payloads satisfy Kraken output TSV framing (no tabs or line feeds,
    /// nonempty taxon name if present, and no trailing carriage return in a raw hit list).
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::Format`] or [`KrakenOutputError::EmptyTerm`]
    /// for the first formatting violation.
    pub fn check_format(&self) -> Result<(), KrakenOutputError> {
        check::check_column("seqid", self.seqid.as_bytes())?;
        self.taxon.check_format()?;
        if let Some(raw) = self.hits.as_raw() {
            check::check_last_column("hitlist", raw.as_bytes())?;
        }
        Ok(())
    }

    /// Checks mate boundaries and every k-mer run in [`Self::hits`] without allocating.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::Hits`] on the first mate mismatch or malformed k-mer run.
    #[inline]
    pub fn check_hits(&self) -> Result<(), KrakenOutputError> {
        self.hits.check().map_err(Into::into)
    }

    /// Checks cross-field consistency between status, taxon ID, and quick-mode `<taxid>:Q`
    /// without scanning detailed k-mer runs.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError::StatusTaxidMismatch`] or
    /// [`KrakenOutputError::QuickTaxidMismatch`].
    #[inline]
    pub fn check_consistency(&self) -> Result<(), KrakenOutputError> {
        check::check_consistency(
            self.status,
            self.taxon.taxid(),
            self.hits.effective_quick_taxid(),
        )
    }

    /// Writes the five columns with tab delimiters and an LF ending.
    ///
    /// # Errors
    /// Returns the writer's error if the record cannot be written in full.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        encode::write_fields(self, writer)
    }

    /// Appends the record to `buf` in the same Kraken output format as [`Self::write`].
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        encode::encode_fields_into_vec(self, buf);
    }

    /// Appends the record to `buf` in the same Kraken output format as [`Self::write`].
    ///
    /// # Panics
    /// Panics if `buf` cannot accept the record.
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        encode::encode_fields_into_buf(self, buf);
    }

    /// Borrows the text payloads as byte slices without copying.
    /// Decoded [`Hits::Single`] and [`Hits::Paired`] lists are cloned.
    #[inline]
    pub fn as_byte_slice_fields(&self) -> KrakenOutputFields<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts the text payloads to owned byte vectors, reusing allocations where possible.
    #[inline]
    pub fn into_byte_vec_fields(self) -> KrakenOutputFields<Vec<u8>> {
        self.map_fields(AsBytes::into_bytes)
    }

    /// Converts the text payloads to boxed byte slices. Excess capacity may be released.
    #[inline]
    pub fn into_boxed_slice_fields(self) -> KrakenOutputFields<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts the text payloads to shared [`Bytes`].
    #[inline]
    pub fn into_bytes_fields(self) -> KrakenOutputFields<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts the text payloads to owned mutable [`BytesMut`].
    #[inline]
    pub fn into_bytes_mut_fields(self) -> KrakenOutputFields<BytesMut> {
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows the text payloads as UTF-8 text.
    /// Error offsets are relative to the first invalid field (`"seqid"`, `"term"`, or `"hitlist"`).
    /// Decoded [`Hits::Single`] and [`Hits::Paired`] lists are cloned.
    ///
    /// # Errors
    /// Returns [`FieldUtf8Error`] for the first invalid text field.
    #[inline]
    pub fn try_str_fields(&self) -> Result<KrakenOutputFields<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Converts the text payloads to owned strings, reusing allocations where possible.
    /// On failure, the error retains the first invalid field's name and original storage.
    ///
    /// # Errors
    /// Returns [`FieldFromUtf8Error`] for the first invalid text field.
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
            status: self.status,
            seqid: map("seqid", self.seqid)?,
            taxon: self.taxon.try_map_term(|term| map("term", term))?,
            hits: self.hits.try_map_raw(|raw| map("hitlist", raw))?,
        })
    }
}

impl<T: AsStr> KrakenOutputFields<T> {
    /// Borrows the text payloads as UTF-8 text without copying or scanning them.
    /// Decoded [`Hits::Single`] and [`Hits::Paired`] lists are cloned.
    #[inline]
    pub fn as_str_fields(&self) -> KrakenOutputFields<&str> {
        self.as_ref().map_fields(AsStr::as_str)
    }

    /// Converts the text payloads to owned strings without checking UTF-8 again.
    #[inline]
    pub fn into_string_fields(self) -> KrakenOutputFields<String> {
        self.map_fields(AsStr::into_string)
    }
}

impl<T: fmt::Display> fmt::Display for KrakenOutputFields<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}\t{}\t{}\t", self.status, self.seqid, self.taxon)?;
        match &self.hits {
            Hits::Raw(length, raw) => writeln!(f, "{length}\t{raw}"),
            Hits::Single(len, list) => writeln!(f, "{len}\t{list}"),
            Hits::Paired((first_len, first), (second_len, second)) => {
                writeln!(f, "{first_len}|{second_len}\t{first} |:| {second}")
            }
            Hits::Quick(length, taxid) => writeln!(f, "{length}\t{taxid}:Q"),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;
    use std::rc::Rc;

    use crate::output::error::{FormatError, KrakenOutputError};
    use crate::output::{
        Hits, KrakenOutputFields, KrakenOutputReader, Lca, LcaList, ReadLength, Status, TaxonLabel,
    };
    use crate::Taxid;

    #[test]
    fn editing_with_cow_leaves_raw_hits_borrowed_and_unparsed() {
        let input = b"C\tr1\tBacteria (taxid 2)\t98|94\tnot_parsed_hits\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let entry = reader.borrowed_entry().unwrap().unwrap();
        let mut fields = entry.try_fields().unwrap().into_cow_fields();
        fields.seqid.to_mut().extend_from_slice(b"/1");
        fields.status = Status::Unclassified;
        fields.taxon = TaxonLabel::from_taxid(Taxid::UNCLASSIFIED);
        assert!(matches!(
            fields.hits,
            Hits::Raw(ReadLength::Paired(98, 94), Cow::Borrowed(_))
        ));

        let mut output = Vec::new();
        fields.write(&mut output).unwrap();
        assert_eq!(output, b"U\tr1/1\t0\t98|94\tnot_parsed_hits\n");
    }

    #[test]
    fn direct_editing_and_in_place_decode_roundtrip() {
        let input = b"C\tr1\tBacteria (taxid 2)\t98|94\t2:64 |:| 0:10\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let entry = reader.borrowed_entry().unwrap().unwrap();
        let mut fields = entry.try_fields().unwrap().into_cow_fields();

        if let Hits::Paired((first_len, first), (second_len, second)) =
            fields.hits.decode().unwrap()
        {
            *first_len = 100;
            *second_len = 96;
            first.push(Lca::ambiguous(3).unwrap());
            second.clear();
        } else {
            panic!("expected paired hits");
        }
        assert_eq!(fields.hits.length(), ReadLength::Paired(100, 96));
        fields.taxon.set_taxid(Taxid::new(562));
        fields.taxon.set_term(Some(Cow::Borrowed(b"E. coli")));
        fields.check().unwrap();

        let mut out = Vec::new();
        fields.encode_into_vec(&mut out);
        assert_eq!(
            out,
            b"C\tr1\tE. coli (taxid 562)\t100|96\t2:64 A:3 |:| 0:0\n"
        );

        fields.status = Status::Unclassified;
        fields.taxon = TaxonLabel::from_taxid(Taxid::UNCLASSIFIED);
        fields.hits = Hits::Quick(ReadLength::Paired(100, 96), Taxid::UNCLASSIFIED);
        fields.check().unwrap();
        assert_eq!(
            fields.try_str_fields().unwrap().to_string(),
            "U\tr1\t0\t100|96\t0:Q\n"
        );
    }

    #[test]
    fn constructing_directly_from_typed_values_writes_and_checks_cleanly() {
        let ecoli = Taxid::new(562);
        let fields = KrakenOutputFields::new(
            Status::Classified,
            "read42",
            TaxonLabel::with_term(ecoli, "E. coli"),
            Hits::Paired(
                (98, LcaList::from_runs([Lca::taxon(ecoli, 13).unwrap()])),
                (
                    94,
                    LcaList::from_runs([Lca::ambiguous(4).unwrap(), Lca::no_hit(2).unwrap()]),
                ),
            ),
        );
        fields.check().unwrap();
        assert_eq!(
            fields.to_string(),
            "C\tread42\tE. coli (taxid 562)\t98|94\t562:13 |:| A:4 0:2\n"
        );
    }

    #[test]
    fn generic_as_deref_and_shared_text_payloads_borrow_original_storage() {
        let mut reader =
            KrakenOutputReader::new(b"C\tread1\tBacteria (taxid 2)\t42\t2:Q".as_slice());
        let entry = reader.owned_entry().unwrap().unwrap();
        let fields = KrakenOutputFields::<Vec<u8>>::try_from_entry(entry)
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
        assert_eq!(fields.as_str_fields().seqid.as_ptr(), seqid.as_ptr());
    }

    #[test]
    fn invalid_utf8_reports_field_name_and_retains_original_storage() {
        let entry = KrakenOutputReader::new(b"U\ta\xff\t0\t1\t0:Q".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let fields = KrakenOutputFields::<Vec<u8>>::try_from_entry(entry).unwrap();
        let pointer = fields.seqid.as_ptr();
        let borrowed = fields.try_str_fields().unwrap_err();
        assert_eq!(borrowed.field, "seqid");
        assert_eq!(borrowed.source.valid_up_to(), 1);
        let error = fields.try_into_string_fields().unwrap_err();
        assert_eq!(error.field, "seqid");
        let seqid = error.source.into_inner();
        assert_eq!(seqid.as_ptr(), pointer);
        assert_eq!(seqid, b"a\xff");

        let bad_term = KrakenOutputFields::new(
            Status::Classified,
            b"ok".to_vec(),
            TaxonLabel::with_term(Taxid::new(2), b"b\xff".to_vec()),
            Hits::Raw(ReadLength::Single(10), b"2:5".to_vec()),
        );
        let term_err = bad_term.try_str_fields().unwrap_err();
        assert_eq!(term_err.field, "term");
        assert_eq!(term_err.source.valid_up_to(), 1);

        let bad_hits = KrakenOutputFields::new(
            Status::Classified,
            b"ok".to_vec(),
            TaxonLabel::from_taxid(Taxid::new(2)),
            Hits::Raw(ReadLength::Single(10), b"2:\xff".to_vec()),
        );
        let hits_err = bad_hits.try_str_fields().unwrap_err();
        assert_eq!(hits_err.field, "hitlist");
        assert_eq!(hits_err.source.valid_up_to(), 2);
    }

    #[test]
    fn check_catches_formatting_and_consistency_errors() {
        let mut fields = KrakenOutputFields::new(
            Status::Classified,
            "r\t1",
            TaxonLabel::with_term(Taxid::new(2), "Bacteria"),
            Hits::Raw(ReadLength::Single(10), "2:5"),
        );
        assert_eq!(
            fields.check_format(),
            Err(KrakenOutputError::Format(FormatError::UnexpectedTab {
                field: "seqid",
                index: 1,
            }))
        );
        fields.seqid = "r1";
        fields.taxon = TaxonLabel::with_term(Taxid::new(2), "Bad\nName");
        assert_eq!(
            fields.check_format(),
            Err(KrakenOutputError::Format(FormatError::UnexpectedLineFeed {
                field: "term",
                index: 3,
            }))
        );
        fields.taxon = TaxonLabel::with_term(Taxid::new(2), "");
        assert_eq!(fields.check_format(), Err(KrakenOutputError::EmptyTerm));

        fields.taxon = TaxonLabel::from_taxid(Taxid::new(2));
        fields.hits = Hits::Raw(ReadLength::Single(10), "2:5\r");
        assert_eq!(
            fields.check_format(),
            Err(KrakenOutputError::Format(
                FormatError::TrailingCarriageReturn {
                    field: "hitlist",
                    index: 3,
                }
            ))
        );

        fields.hits = Hits::Quick(ReadLength::Single(10), Taxid::new(562));
        assert_eq!(
            fields.check_consistency(),
            Err(KrakenOutputError::QuickTaxidMismatch {
                taxon_taxid: Taxid::new(2),
                quick_taxid: Taxid::new(562),
            })
        );
    }
}
