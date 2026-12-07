use bytes::{Buf, Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastaFields;
use crate::FastaEntry;

impl<T> FastaFields<T> {
    /// Takes the full header and sequence, including its original line endings.
    /// Vector fields are copied separately. Shared and mutable byte fields can
    /// reuse the entry buffer. Use [`FastaEntry::fields`] to borrow both fields.
    #[inline]
    pub fn from_entry<S>(entry: FastaEntry<S>) -> Self
    where
        Self: From<FastaEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<'a, T: StringBytes> From<&'a FastaEntry<T>> for FastaFields<&'a [u8]> {
    #[inline]
    fn from(entry: &'a FastaEntry<T>) -> Self {
        entry.fields()
    }
}

impl<'a> From<FastaEntry<&'a [u8]>> for FastaFields<&'a [u8]> {
    /// Consumes the record, borrowing from its original input slice.
    #[inline]
    fn from(entry: FastaEntry<&'a [u8]>) -> Self {
        let (buf, layout) = entry.into_parts();
        // SAFETY: the header starts after '>', and both offsets came from this record.
        let (header, seq) = unsafe {
            (
                buf.get_unchecked(1..layout.header_end),
                buf.get_unchecked(layout.sequence_start..),
            )
        };
        Self::new(header, seq)
    }
}

impl<T: StringBytes> From<FastaEntry<T>> for FastaFields<Vec<u8>> {
    #[inline]
    fn from(entry: FastaEntry<T>) -> Self {
        entry.fields().into_byte_vec_fields()
    }
}

impl From<&FastaEntry<Bytes>> for FastaFields<Bytes> {
    /// Shares the header and wrapped sequence. Both fields can outlive the entry.
    fn from(entry: &FastaEntry<Bytes>) -> Self {
        let (buf, layout) = entry.as_ref().into_parts();
        Self::new(
            buf.slice(1..layout.header_end),
            buf.slice(layout.sequence_start..),
        )
    }
}

impl<T> From<FastaEntry<T>> for FastaFields<Bytes>
where
    FastaEntry<Bytes>: From<FastaEntry<T>>,
{
    /// Shares the header and sequence without copying their contents.
    fn from(entry: FastaEntry<T>) -> Self {
        let (mut buf, layout) = FastaEntry::<Bytes>::from(entry).into_parts();
        let header = buf.slice(1..layout.header_end);
        // The sequence occupies the entire suffix. An empty sequence needs no backing storage.
        let seq = if layout.sequence_start == buf.len() {
            Bytes::new()
        } else {
            buf.advance(layout.sequence_start);
            buf
        };
        Self::new(header, seq)
    }
}

impl<T> From<FastaEntry<T>> for FastaFields<BytesMut>
where
    FastaEntry<BytesMut>: From<FastaEntry<T>>,
{
    /// Splits the mutable entry buffer into disjoint header and sequence regions.
    /// Converting shared or static input to mutable storage copies it once.
    fn from(entry: FastaEntry<T>) -> Self {
        let (mut header, layout) = FastaEntry::<BytesMut>::from(entry).into_parts();
        let seq = header.split_off(layout.sequence_start);
        header.truncate(layout.header_end);
        header.advance(1);
        Self::new(header, seq)
    }
}

#[cfg(test)]
mod tests {
    use bytes::BytesMut;

    use super::FastaFields;
    use crate::FastaReader;

    #[test]
    fn converting_a_record_to_owned_fields_preserves_folding() {
        let record = FastaReader::new(b">r\nAC\r\nGU\n".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let fields = FastaFields::<Vec<u8>>::from_entry(record.as_ref());
        assert_eq!(fields.seq, b"AC\r\nGU\n");
        let fields: FastaFields<Vec<u8>> = record.into();
        assert_eq!(fields.seq, b"AC\r\nGU\n");
    }

    #[test]
    fn mutable_fields_keep_the_header_and_sequence_in_place() {
        let mut reader = FastaReader::new(b">r note\r\nAC\r\n\nGU\n".as_slice());
        let entry = reader.bytes_mut_entry().unwrap().unwrap();
        let header = entry.header().as_ptr();
        let seq = entry.seq().as_ptr();
        let fields = FastaFields::<BytesMut>::from_entry(entry);
        assert_eq!(&fields.header[..], b"r note");
        assert_eq!(&fields.seq[..], b"AC\r\n\nGU\n");
        assert_eq!(fields.header.as_ptr(), header);
        assert_eq!(fields.seq.as_ptr(), seq);
    }
}
