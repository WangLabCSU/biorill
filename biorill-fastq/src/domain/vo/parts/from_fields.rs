use bytes::{Buf, Bytes, BytesMut};
use memchr::memchr;
use stringbytes::AsBytes;

use super::FastqParts;
use crate::utils::header;
use crate::FastqFields;

impl<T> FastqFields<T> {
    /// Splits the header at its first ASCII space and moves the fields into
    /// [`FastqParts`]. Storage reuse follows [`FastqParts::from_fields`].
    ///
    /// ```
    /// use biorill_fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@read  note\nAC\n+\n!!\n".as_slice());
    /// let entry = reader.borrowed_entry()?.unwrap();
    /// let parts = entry.fields().into_parts();
    /// assert_eq!(parts.description, b" note");
    /// assert_eq!(parts.seq.as_ptr(), entry.seq().as_ptr());
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn into_parts(self) -> FastqParts<T>
    where
        FastqParts<T>: From<Self>,
    {
        FastqParts::from_fields(self)
    }
}

impl<T> FastqParts<T> {
    /// Takes the fields and splits the header at its first ASCII space.
    /// The sequence, separator, and quality keep their storage.
    /// For an owned vector or string, a nonempty description is copied into
    /// its own allocation.
    ///
    /// To borrow the components instead, use `FastqParts::from(&fields)`.
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqParts};
    ///
    /// let fields = FastqFields::new("read  note", "AC", "", "!!");
    /// let parts = FastqParts::from_fields(fields);
    /// assert_eq!(parts.seqid, "read");
    /// assert_eq!(parts.description, " note");
    /// ```
    #[inline]
    pub fn from_fields(fields: FastqFields<T>) -> Self
    where
        Self: From<FastqFields<T>>,
    {
        Self::from(fields)
    }
}

impl<'a, T: AsBytes> From<&'a FastqFields<T>> for FastqParts<&'a [u8]> {
    /// Borrows all five components, splitting the header at its first ASCII space.
    #[inline]
    fn from(fields: &'a FastqFields<T>) -> Self {
        Self::from_fields(fields.as_byte_slice_fields())
    }
}

impl<'a> From<FastqFields<&'a [u8]>> for FastqParts<&'a [u8]> {
    /// Splits the header without copying. The parts borrow the original slices.
    #[inline]
    fn from(fields: FastqFields<&'a [u8]>) -> Self {
        let (seqid, description) = header::components(fields.header);
        Self::new(seqid, description, fields.seq, fields.sep, fields.qual)
    }
}

impl<'a> From<FastqFields<&'a str>> for FastqParts<&'a str> {
    /// Splits the header at its first ASCII space, borrowing the original text.
    #[inline]
    fn from(fields: FastqFields<&'a str>) -> Self {
        let (seqid, description) = fields.header.split_once(' ').unwrap_or((fields.header, ""));
        Self::new(seqid, description, fields.seq, fields.sep, fields.qual)
    }
}

impl From<FastqFields<Vec<u8>>> for FastqParts<Vec<u8>> {
    /// Splits the header at its first ASCII space, reusing the header `Vec<u8>`
    /// for `seqid` and copying a non-empty description into a new `Vec<u8>`.
    /// Other fields keep their allocations.
    fn from(fields: FastqFields<Vec<u8>>) -> Self {
        let mut seqid = fields.header;
        let description = match memchr(b' ', &seqid) {
            Some(space) => {
                // Move bytes after the first space into `description`, then drop the space.
                let description = seqid.split_off(space + 1);
                seqid.truncate(space);
                description
            }
            None => Vec::new(),
        };
        Self::new(seqid, description, fields.seq, fields.sep, fields.qual)
    }
}

impl From<FastqFields<String>> for FastqParts<String> {
    /// Splits the header at its first ASCII space, reusing the header `String`
    /// for `seqid` and copying a non-empty description into a new `String`.
    /// Other fields keep their allocations.
    fn from(fields: FastqFields<String>) -> Self {
        let mut seqid = fields.header;
        let description = match memchr(b' ', seqid.as_bytes()) {
            Some(space) => {
                // Move bytes after the first space into `description`, then drop the space.
                let description = seqid.split_off(space + 1);
                seqid.truncate(space);
                description
            }
            None => String::new(),
        };
        Self::new(seqid, description, fields.seq, fields.sep, fields.qual)
    }
}

impl From<FastqFields<BytesMut>> for FastqParts<BytesMut> {
    /// Splits the header at the first ASCII space without copying field bytes.
    fn from(fields: FastqFields<BytesMut>) -> Self {
        let mut seqid = fields.header;
        let description = match memchr(b' ', &seqid) {
            Some(space) => {
                // Split at the space and advance past it so neither slice copies bytes.
                let mut description = seqid.split_off(space);
                description.advance(1);
                description
            }
            None => BytesMut::new(),
        };
        Self::new(seqid, description, fields.seq, fields.sep, fields.qual)
    }
}

impl From<FastqFields<Bytes>> for FastqParts<Bytes> {
    /// Splits the header at the first ASCII space without copying field bytes.
    fn from(fields: FastqFields<Bytes>) -> Self {
        let mut seqid = fields.header;
        let description = match memchr(b' ', &seqid) {
            Some(space) => {
                // Split at the space and advance past it so neither slice copies bytes.
                let mut description = seqid.split_off(space);
                description.advance(1);
                description
            }
            None => Bytes::new(),
        };
        Self::new(seqid, description, fields.seq, fields.sep, fields.qual)
    }
}

#[cfg(test)]
mod tests {
    use super::{FastqFields, FastqParts};

    #[test]
    fn splitting_an_owned_text_header_keeps_the_id_and_sequence_allocations() {
        let fields = FastqFields::new(
            String::from("读  样本"),
            String::from("AC"),
            String::new(),
            String::from("!!"),
        );
        let header = fields.header.as_ptr();
        let seq = fields.seq.as_ptr();
        let parts = fields.into_parts();
        assert_eq!(parts.seqid, "读");
        assert_eq!(parts.description, " 样本");
        assert_eq!(parts.seqid.as_ptr(), header);
        assert_eq!(parts.seq.as_ptr(), seq);
    }

    #[test]
    fn from_fields_reuses_the_sequence_id_and_body_allocations() {
        let fields = FastqFields::new(
            b"old  note".to_vec(),
            b"AC".to_vec(),
            b"+id".to_vec(),
            b"!!".to_vec(),
        );
        let seqid_pointer = fields.header.as_ptr();
        let sequence_pointer = fields.seq.as_ptr();
        let parts = FastqParts::from_fields(fields);
        assert_eq!(parts.seqid, b"old");
        assert_eq!(parts.description, b" note");
        assert_eq!(parts.seqid.as_ptr(), seqid_pointer);
        assert_eq!(parts.seq.as_ptr(), sequence_pointer);
    }

    #[test]
    fn borrowing_fields_preserves_the_header_components_and_sequence() {
        let fields = FastqFields::new(
            "read1 note".to_owned(),
            "AC".to_owned(),
            String::new(),
            "12".to_owned(),
        );
        let parts = FastqParts::from(&fields);
        assert_eq!(parts.seqid.as_ptr(), fields.header.as_ptr());
        assert_eq!(
            parts.description.as_ptr(),
            fields.header.as_bytes()[6..].as_ptr()
        );
        assert_eq!(parts.seq.as_ptr(), fields.seq.as_ptr());
    }

    #[test]
    fn whole_and_split_header_replacements_work_with_fixed_size_storage() {
        let mut fields = FastqFields::new(*b"read", *b"ACGT", *b"read", *b"1234");
        fields.header = *b"r\t x";
        let mut parts = FastqParts::from(&fields);
        parts.seqid = b"next";
        assert_eq!(parts.description, b"x");
        assert_eq!(fields.header, *b"r\t x");
    }
}
