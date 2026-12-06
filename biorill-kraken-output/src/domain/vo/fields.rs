use std::ops::Deref;

use stringbytes::StringBytes;

use super::{ReadEvidence, ReadLength, Status};
use crate::error::{FieldFromUtf8Error, FieldUtf8Error, HitListError};

/// A parsed classification with separately stored sequence ID, taxon text, and hits.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct KrakenOutputFields<T> {
    status: Status,
    seqid: T,
    taxid: T,
    term: Option<T>,
    read_length: ReadLength,
    hitlist: T,
}

impl<T> KrakenOutputFields<T> {
    #[inline]
    pub(super) fn new(
        status: Status,
        seqid: T,
        taxid: T,
        term: Option<T>,
        read_length: ReadLength,
        hitlist: T,
    ) -> Self {
        Self {
            status,
            seqid,
            taxid,
            term,
            read_length,
            hitlist,
        }
    }

    /// The classification code for this read or pair.
    #[inline]
    pub fn status(&self) -> &Status {
        &self.status
    }

    /// The length of one read or of both mates, in base pairs.
    #[inline]
    pub fn read_length(&self) -> &ReadLength {
        &self.read_length
    }

    /// Borrows the storage of the sequence ID, taxon text, and hits.
    #[inline]
    pub fn as_ref(&self) -> KrakenOutputFields<&T> {
        KrakenOutputFields::new(
            self.status.clone(),
            &self.seqid,
            &self.taxid,
            self.term.as_ref(),
            self.read_length.clone(),
            &self.hitlist,
        )
    }

    fn map_fields<U>(self, map: impl Fn(T) -> U) -> KrakenOutputFields<U> {
        KrakenOutputFields::new(
            self.status,
            map(self.seqid),
            map(self.taxid),
            self.term.map(&map),
            self.read_length,
            map(self.hitlist),
        )
    }

    fn try_map_fields<U, E>(
        self,
        map: impl Fn(&'static str, T) -> Result<U, E>,
    ) -> Result<KrakenOutputFields<U>, E> {
        Ok(KrakenOutputFields::new(
            self.status,
            map("seqid", self.seqid)?,
            map("taxid", self.taxid)?,
            self.term.map(|term| map("term", term)).transpose()?,
            self.read_length,
            map("hitlist", self.hitlist)?,
        ))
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

    /// Borrows the fifth column as written, including any mate and frame separators.
    #[inline]
    pub fn hitlist(&self) -> &T::Target {
        &self.hitlist
    }
}

impl<T: StringBytes> KrakenOutputFields<T> {
    /// The taxonomy ID in decimal notation. Unclassified reads have ID `"0"`.
    #[inline]
    pub fn taxid(&self) -> &str {
        // SAFETY: the parser validated the ID as ASCII digits. Storage conversions
        // preserve those bytes and the fields cannot be edited.
        unsafe { std::str::from_utf8_unchecked(self.taxid.as_bytes()) }
    }

    /// Scans the fifth column for mate separators, as in
    /// [`KrakenOutputRecord::parse_hits`](crate::KrakenOutputRecord::parse_hits).
    pub fn parse_hits(&self) -> Result<ReadEvidence<'_>, HitListError> {
        ReadEvidence::parse(self.read_length(), self.taxid(), self.hitlist.as_bytes())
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

    /// Borrows the text fields as UTF-8. The error identifies the first invalid field.
    #[inline]
    pub fn try_str_fields(&self) -> Result<KrakenOutputFields<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Takes each text field as a string, reusing storage where possible. The error
    /// retains the first invalid column's storage. The other columns are dropped.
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

    use super::{KrakenOutputFields, ReadLength, Status};

    #[test]
    fn shared_text_columns_borrow_the_original_storage() {
        let seqid = Rc::new(String::from("read1"));
        let fields = KrakenOutputFields::new(
            Status::Classified,
            Rc::clone(&seqid),
            Rc::new(String::from("2")),
            None,
            ReadLength::Single(42),
            Rc::new(String::from("2:Q")),
        );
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
        let fields = KrakenOutputFields::new(
            Status::Unclassified,
            b"a\xff".as_slice(),
            b"0",
            None,
            ReadLength::Single(1),
            b"0:Q",
        )
        .into_byte_vec_fields();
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
}
