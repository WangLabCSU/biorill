use std::ops::Deref;

use stringbytes::StringBytes;

use super::{LcaList, ReadHits, SequenceEnds, Status};
use crate::error::{FieldFromUtf8Error, FieldUtf8Error};

/// The classification and per-read hits for one sequence or read pair.
///
/// Quick-mode classifications retain their read lengths and omit the hit details.
/// A standard classification with zero k-mers has hit details with an empty mapping iterator.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct KrakenOutputFields<T> {
    status: Status,
    seqid: T,
    taxid: T,
    term: Option<T>,
    read_hits: SequenceEnds<ReadHits<T>>,
}

impl<T> KrakenOutputFields<T> {
    #[inline]
    pub(super) fn new(
        status: Status,
        seqid: T,
        taxid: T,
        term: Option<T>,
        read_hits: SequenceEnds<ReadHits<T>>,
    ) -> Self {
        Self {
            status,
            seqid,
            taxid,
            term,
            read_hits,
        }
    }

    /// The classification code for this read or pair.
    #[inline]
    pub fn status(&self) -> &Status {
        &self.status
    }

    /// The length of one read or of both mates, in base pairs.
    #[inline]
    pub fn read_length(&self) -> SequenceEnds<u64> {
        match &self.read_hits {
            SequenceEnds::Single(read) => SequenceEnds::Single(read.length()),
            SequenceEnds::Paired(first, second) => {
                SequenceEnds::Paired(first.length(), second.length())
            }
        }
    }

    /// Borrows the storage of the sequence ID, taxon text, and hits.
    #[inline]
    pub fn as_ref(&self) -> KrakenOutputFields<&T> {
        KrakenOutputFields {
            status: self.status.clone(),
            seqid: &self.seqid,
            taxid: &self.taxid,
            term: self.term.as_ref(),
            read_hits: self.read_hits.as_ref(),
        }
    }

    fn map_fields<U>(self, map: impl Fn(T) -> U) -> KrakenOutputFields<U> {
        KrakenOutputFields {
            status: self.status,
            seqid: map(self.seqid),
            taxid: map(self.taxid),
            term: self.term.map(&map),
            read_hits: self.read_hits.map_hits(map),
        }
    }

    fn try_map_fields<U, E>(
        self,
        map: impl Fn(&'static str, T) -> Result<U, E>,
    ) -> Result<KrakenOutputFields<U>, E> {
        Ok(KrakenOutputFields {
            status: self.status,
            seqid: map("seqid", self.seqid)?,
            taxid: map("taxid", self.taxid)?,
            term: self.term.map(|term| map("term", term)).transpose()?,
            read_hits: self.read_hits.try_map_hits(|hits| map("hitlist", hits))?,
        })
    }
}

impl<T: Deref> KrakenOutputFields<T> {
    /// Sequence identifier from the input FASTA or FASTQ header.
    #[inline]
    pub fn seqid(&self) -> &T::Target {
        &self.seqid
    }

    /// The taxon name when Kraken was run with `--use-names`.
    #[inline]
    pub fn term(&self) -> Option<&T::Target> {
        self.term.as_deref()
    }
}

impl<T: StringBytes> KrakenOutputFields<T> {
    /// Borrows the k-mer hit list for each read in input order.
    /// Quick-mode reads have no hit list. A read with zero k-mers has an empty list.
    ///
    /// ```
    /// use biorill_kraken_output::{KrakenOutputReader, SequenceEnds};
    ///
    /// let input = b"C\tpair\t562\t98|94\t562:13 A:4 |:| 0:2\n";
    /// let mut reader = KrakenOutputReader::new(input.as_slice());
    /// let fields = reader.borrowed_fields()?.unwrap();
    /// let SequenceEnds::Paired(Some(first), Some(second)) = fields.read_hits() else {
    ///     panic!("expected hit lists for both mates");
    /// };
    /// assert_eq!(first.as_bytes(), b"562:13 A:4");
    /// assert_eq!(second.lcas().next().unwrap()?.kmer_count(), 2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub fn read_hits(&self) -> SequenceEnds<Option<LcaList<'_>>> {
        match &self.read_hits {
            SequenceEnds::Single(read) => SequenceEnds::Single(read.hitlist()),
            SequenceEnds::Paired(first, second) => {
                SequenceEnds::Paired(first.hitlist(), second.hitlist())
            }
        }
    }

    /// The taxonomy ID in decimal notation. Unclassified reads have ID `"0"`.
    #[inline]
    pub fn taxid(&self) -> &str {
        // SAFETY: the parser validated the ID as ASCII digits. Storage conversions
        // preserve those bytes and the fields cannot be edited.
        unsafe { std::str::from_utf8_unchecked(self.taxid.as_bytes()) }
    }

    /// Borrows textual fields through [`Deref`], for example from `String` to `&str`.
    #[inline]
    pub fn as_deref(&self) -> KrakenOutputFields<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    /// Borrows all text fields as a byte slice without copying.
    #[inline]
    pub fn as_byte_slice_fields(&self) -> KrakenOutputFields<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts each text field to a vector. Borrowed bytes are copied and owned
    /// storage is reused where possible. See [`StringBytes::into_bytes`].
    #[inline]
    pub fn into_byte_vec_fields(self) -> KrakenOutputFields<Vec<u8>> {
        self.map_fields(StringBytes::into_bytes)
    }

    /// Takes each text field as a boxed byte slice. Excess capacity may be released.
    #[inline]
    pub fn into_boxed_slice_fields(self) -> KrakenOutputFields<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Borrows the text fields as UTF-8. For paired hits, the error offset is
    /// relative to the start of the affected mate's hit list.
    #[inline]
    pub fn try_str_fields(&self) -> Result<KrakenOutputFields<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Takes each text field as a string, reusing storage where possible. An error
    /// retains the first invalid field, or the affected mate's hit list.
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
}

#[cfg(test)]
mod tests {
    use std::rc::Rc;

    use super::{LcaList, SequenceEnds};

    #[test]
    fn single_read_length_is_available_for_quick_and_zero_kmer_output() {
        let input = b"U\ta\t0\t72\t0:Q\nU\tb\t0\t81\t0:0\n";
        let mut reader = crate::KrakenOutputReader::new(input.as_slice());

        let quick = reader.borrowed_fields().unwrap().unwrap();
        assert_eq!(quick.read_length(), SequenceEnds::Single(72));
        assert_eq!(quick.read_hits(), SequenceEnds::Single(None));

        let standard = reader.owned_fields().unwrap().unwrap();
        assert_eq!(standard.read_length(), SequenceEnds::Single(81));
        assert_eq!(
            standard.read_hits(),
            SequenceEnds::Single(Some(LcaList::new(b"")))
        );
    }

    #[test]
    fn shared_text_columns_borrow_the_original_storage() {
        let mut reader = crate::KrakenOutputReader::new(b"C\tread1\t2\t42\t2:Q".as_slice());
        let fields = reader
            .owned_fields()
            .unwrap()
            .unwrap()
            .try_into_string_fields()
            .unwrap()
            .map_fields(Rc::new);
        let seqid = fields.seqid();
        assert_eq!(
            fields.as_byte_slice_fields().seqid().as_ptr(),
            seqid.as_ptr()
        );
        assert_eq!(
            fields.try_str_fields().unwrap().seqid().as_ptr(),
            seqid.as_ptr()
        );
    }

    #[test]
    fn invalid_utf8_returns_the_original_column() {
        let fields = crate::KrakenOutputReader::new(b"U\ta\xff\t0\t1\t0:Q".as_slice())
            .owned_fields()
            .unwrap()
            .unwrap();
        let pointer = fields.seqid().as_ptr();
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
    fn invalid_utf8_in_the_second_mate_returns_its_hit_storage() {
        let input = b"C\tpair\t2\t98|94\t2:1 |:| A:\xff\n";
        let fields = crate::KrakenOutputReader::new(input.as_slice())
            .owned_fields()
            .unwrap()
            .unwrap();
        let SequenceEnds::Paired(_, Some(second)) = fields.read_hits() else {
            panic!("expected both mates");
        };
        let ptr = second.as_bytes().as_ptr();
        let error = fields.try_str_fields().unwrap_err();
        assert_eq!(error.source.valid_up_to(), 2);
        let hits = fields
            .try_into_string_fields()
            .unwrap_err()
            .source
            .into_inner();
        assert_eq!(hits, b"A:\xff");
        assert_eq!(hits.as_ptr(), ptr);
    }
}
