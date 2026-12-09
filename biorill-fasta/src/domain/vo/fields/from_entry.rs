use bytes::{Buf, Bytes, BytesMut};
use stringbytes::AsBytes;

use super::FastaFields;
use crate::FastaEntry;

impl<T> FastaFields<T> {
    /// Extracts the full header and sequence (keeping original line endings) from a [`FastaEntry`].
    ///
    /// Converting to `Vec<u8>` copies each field into its own vector; [`Bytes`] and [`BytesMut`]
    /// reuse the entry buffer. Use [`FastaEntry::fields`] to borrow both fields.
    #[inline]
    pub fn from_entry<S>(entry: FastaEntry<S>) -> Self
    where
        Self: From<FastaEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<'a, T: AsBytes> From<&'a FastaEntry<T>> for FastaFields<&'a [u8]> {
    #[inline]
    fn from(entry: &'a FastaEntry<T>) -> Self {
        entry.fields()
    }
}

impl<'a> From<FastaEntry<&'a [u8]>> for FastaFields<&'a [u8]> {
    /// Consumes the entry and borrows its header and sequence with the original slice lifetime.
    #[inline]
    fn from(entry: FastaEntry<&'a [u8]>) -> Self {
        let (buf, layout) = entry.into_parts();
        // SAFETY: `FastaEntry::from_parsed` guarantees `1 <= layout.header_end <= layout.sequence_start <= buf.len()`.
        let (header, seq) = unsafe {
            (
                buf.get_unchecked(1..layout.header_end),
                buf.get_unchecked(layout.sequence_start..),
            )
        };
        Self::new(header, seq)
    }
}

impl<T: AsBytes> From<FastaEntry<T>> for FastaFields<Vec<u8>> {
    #[inline]
    fn from(entry: FastaEntry<T>) -> Self {
        entry.fields().into_byte_vec_fields()
    }
}

impl From<&FastaEntry<Bytes>> for FastaFields<Bytes> {
    /// Shares the header and wrapped sequence as [`Bytes`] slices that can outlive the entry.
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
    /// Shares the header and sequence as [`Bytes`] without copying their contents.
    fn from(entry: FastaEntry<T>) -> Self {
        let (mut buf, layout) = FastaEntry::<Bytes>::from(entry).into_parts();
        let header = buf.slice(1..layout.header_end);
        // Reuse `buf` for the sequence suffix via `advance`; when the sequence is empty
        // (`sequence_start == buf.len()`), return an empty `Bytes` so it does not keep the buffer alive.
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
    /// Converts the entry into separate [`BytesMut`] header and sequence buffers without copying
    /// uniquely owned storage; shared or static input is copied once.
    fn from(entry: FastaEntry<T>) -> Self {
        let (mut header, layout) = FastaEntry::<BytesMut>::from(entry).into_parts();
        // Split off the sequence suffix first while offsets match the full buffer,
        // then drop the header line ending (`truncate`) and leading '>' (`advance(1)`).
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
