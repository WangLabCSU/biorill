use bytes::{Buf, Bytes, BytesMut};
use memchr::memchr;
use stringbytes::AsBytes;

use super::FastaParts;
use crate::utils::header;
use crate::FastaFields;

impl<T> FastaFields<T> {
    /// Splits the header at the first ASCII space and converts `self` into [`FastaParts`].
    ///
    /// Storage reuse follows [`FastaParts::from_fields`].
    ///
    /// ```
    /// use biorill_fasta::FastaReader;
    ///
    /// let mut reader = FastaReader::new(b">read  note\nAC\nGU\n".as_slice());
    /// let entry = reader.borrowed_entry()?.unwrap();
    /// let parts = entry.fields().into_parts();
    /// assert_eq!(parts.description, b" note");
    /// assert_eq!(parts.seq.as_ptr(), entry.seq().as_ptr());
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    #[inline]
    pub fn into_parts(self) -> FastaParts<T>
    where
        FastaParts<T>: From<Self>,
    {
        FastaParts::from_fields(self)
    }
}

impl<T> FastaParts<T> {
    /// Splits a [`FastaFields`] header at the first ASCII space to produce [`FastaParts`].
    ///
    /// The sequence keeps its storage and original line wrapping. For `Vec<u8>` and `String`,
    /// a nonempty description is copied into its own allocation.
    ///
    /// To borrow the parts instead, use `FastaParts::from(&fields)`.
    ///
    /// ```
    /// use biorill_fasta::{FastaFields, FastaParts};
    ///
    /// let fields = FastaFields::new("read  note", "AC");
    /// let parts = FastaParts::from_fields(fields);
    /// assert_eq!(parts.seqid, "read");
    /// assert_eq!(parts.description, " note");
    /// ```
    #[inline]
    pub fn from_fields(fields: FastaFields<T>) -> Self
    where
        Self: From<FastaFields<T>>,
    {
        Self::from(fields)
    }
}

impl<'a, T: AsBytes> From<&'a FastaFields<T>> for FastaParts<&'a [u8]> {
    /// Borrows the sequence ID, description, and sequence, splitting the header at its first ASCII space.
    #[inline]
    fn from(fields: &'a FastaFields<T>) -> Self {
        Self::from_fields(fields.as_byte_slice_fields())
    }
}

impl<'a> From<FastaFields<&'a [u8]>> for FastaParts<&'a [u8]> {
    /// Splits the header at its first ASCII space without copying, borrowing the original slices.
    #[inline]
    fn from(fields: FastaFields<&'a [u8]>) -> Self {
        let (seqid, description) = header::components(fields.header);
        Self::new(seqid, description, fields.seq)
    }
}

impl<'a> From<FastaFields<&'a str>> for FastaParts<&'a str> {
    /// Splits the header at its first ASCII space without copying, borrowing the original string slices.
    #[inline]
    fn from(fields: FastaFields<&'a str>) -> Self {
        let (seqid, description) = fields.header.split_once(' ').unwrap_or((fields.header, ""));
        Self::new(seqid, description, fields.seq)
    }
}

impl From<FastaFields<Vec<u8>>> for FastaParts<Vec<u8>> {
    /// Reuses the header's `Vec<u8>` for `seqid`, moves `seq`, and copies a nonempty description into a new `Vec<u8>`.
    fn from(fields: FastaFields<Vec<u8>>) -> Self {
        let mut seqid = fields.header;
        let description = match memchr(b' ', &seqid) {
            Some(space) => {
                // Copy the bytes after the space into a new `Vec<u8>`, then drop the space from `seqid`.
                let description = seqid.split_off(space + 1);
                seqid.truncate(space);
                description
            }
            None => Vec::new(),
        };
        Self::new(seqid, description, fields.seq)
    }
}

impl From<FastaFields<String>> for FastaParts<String> {
    /// Reuses the header's `String` for `seqid`, moves `seq`, and copies a nonempty description into a new `String`.
    fn from(fields: FastaFields<String>) -> Self {
        let mut seqid = fields.header;
        let description = match memchr(b' ', seqid.as_bytes()) {
            Some(space) => {
                // Copy the text after the space into a new `String`, then drop the space from `seqid`.
                let description = seqid.split_off(space + 1);
                seqid.truncate(space);
                description
            }
            None => String::new(),
        };
        Self::new(seqid, description, fields.seq)
    }
}

impl From<FastaFields<BytesMut>> for FastaParts<BytesMut> {
    /// Splits the header at its first ASCII space in place without copying bytes.
    fn from(fields: FastaFields<BytesMut>) -> Self {
        let mut seqid = fields.header;
        let description = match memchr(b' ', &seqid) {
            Some(space) => {
                // Split in place right before the space, then skip the space in `description`.
                let mut description = seqid.split_off(space);
                description.advance(1);
                description
            }
            None => BytesMut::new(),
        };
        Self::new(seqid, description, fields.seq)
    }
}

impl From<FastaFields<Bytes>> for FastaParts<Bytes> {
    /// Splits the header at its first ASCII space without copying bytes.
    fn from(fields: FastaFields<Bytes>) -> Self {
        let mut seqid = fields.header;
        let description = match memchr(b' ', &seqid) {
            Some(space) => {
                // Split without copying right before the space, then skip the space in `description`.
                let mut description = seqid.split_off(space);
                description.advance(1);
                description
            }
            None => Bytes::new(),
        };
        Self::new(seqid, description, fields.seq)
    }
}

#[cfg(test)]
mod tests {
    use super::{FastaFields, FastaParts};

    #[test]
    fn splitting_owned_fields_reuses_the_header_and_wrapped_sequence() {
        let fields = FastaFields::new(b"read  note".to_vec(), b"AC\r\n\nGU".to_vec());
        let header = fields.header.as_ptr();
        let seq = fields.seq.as_ptr();
        let parts = FastaParts::from_fields(fields);
        assert_eq!(parts.seqid, b"read");
        assert_eq!(parts.description, b" note");
        assert_eq!(parts.seq, b"AC\r\n\nGU");
        assert_eq!(parts.seqid.as_ptr(), header);
        assert_eq!(parts.seq.as_ptr(), seq);
    }
}
