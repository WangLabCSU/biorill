use bytes::{Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastaParts;
use crate::{FastaEntry, FastaFields};

impl<T> FastaParts<T> {
    /// Consumes an entry and splits its header. Choosing `Vec<u8>` copies each
    /// component into its own vector. Use [`FastaEntry::parts`] to borrow them.
    /// For [`Bytes`] and [`BytesMut`], storage reuse follows [`FastaFields::from_entry`].
    #[inline]
    pub fn from_entry<S>(entry: FastaEntry<S>) -> Self
    where
        Self: From<FastaEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<T: StringBytes> From<FastaEntry<T>> for FastaParts<Vec<u8>> {
    #[inline]
    fn from(entry: FastaEntry<T>) -> Self {
        entry.parts().into_byte_vec_parts()
    }
}

impl<'a, T: StringBytes> From<&'a FastaEntry<T>> for FastaParts<&'a [u8]> {
    #[inline]
    fn from(entry: &'a FastaEntry<T>) -> Self {
        entry.parts()
    }
}

impl<'a> From<FastaEntry<&'a [u8]>> for FastaParts<&'a [u8]> {
    /// Takes the three slices with the lifetime of the original buffer.
    #[inline]
    fn from(entry: FastaEntry<&'a [u8]>) -> Self {
        Self::from_fields(FastaFields::<&[u8]>::from(entry))
    }
}

impl From<&FastaEntry<Bytes>> for FastaParts<Bytes> {
    /// Shares the entry's three components, splitting the header at its first ASCII space.
    /// The components can outlive the entry.
    fn from(entry: &FastaEntry<Bytes>) -> Self {
        FastaFields::<Bytes>::from(entry).into_parts()
    }
}

impl<T> From<FastaEntry<T>> for FastaParts<Bytes>
where
    FastaEntry<Bytes>: From<FastaEntry<T>>,
{
    /// Shares the buffer as in [`FastaFields::<Bytes>::from_entry`] and splits the header.
    fn from(entry: FastaEntry<T>) -> Self {
        Self::from_fields(FastaFields::<Bytes>::from_entry(entry))
    }
}

impl<T> From<FastaEntry<T>> for FastaParts<BytesMut>
where
    FastaEntry<BytesMut>: From<FastaEntry<T>>,
{
    /// Takes the buffer as in [`FastaFields::<BytesMut>::from_entry`] and splits the header.
    fn from(entry: FastaEntry<T>) -> Self {
        Self::from_fields(FastaFields::<BytesMut>::from_entry(entry))
    }
}

#[cfg(test)]
mod tests {
    use bytes::Bytes;

    use super::{FastaEntry, FastaParts};
    use crate::FastaReader;

    #[test]
    fn parts_share_the_wrapped_sequence_after_the_entry_is_dropped() {
        let mut reader = FastaReader::new(b">r  note\nAC\r\nGU".as_slice());
        let entry: FastaEntry<Bytes> = reader.owned_entry().unwrap().unwrap().into();
        let seq = entry.seq().as_ptr();
        let parts = FastaParts::<Bytes>::from(&entry);
        drop(entry);
        assert_eq!(&parts.seqid[..], b"r");
        assert_eq!(&parts.description[..], b" note");
        assert_eq!(&parts.seq[..], b"AC\r\nGU");
        assert_eq!(parts.seq.as_ptr(), seq);
    }
}
