use bytes::{Bytes, BytesMut};
use stringbytes::AsBytes;

use super::FastaParts;
use crate::{FastaEntry, FastaFields};

impl<T> FastaParts<T> {
    /// Consumes a [`FastaEntry`] and splits its header at the first ASCII space.
    ///
    /// Converting to `Vec<u8>` copies each field into its own vector; [`Bytes`] and [`BytesMut`]
    /// reuse storage as in [`FastaFields::from_entry`]. Use [`FastaEntry::parts`] to borrow them.
    #[inline]
    pub fn from_entry<S>(entry: FastaEntry<S>) -> Self
    where
        Self: From<FastaEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<T: AsBytes> From<FastaEntry<T>> for FastaParts<Vec<u8>> {
    #[inline]
    fn from(entry: FastaEntry<T>) -> Self {
        entry.parts().into_byte_vec_parts()
    }
}

impl<'a, T: AsBytes> From<&'a FastaEntry<T>> for FastaParts<&'a [u8]> {
    #[inline]
    fn from(entry: &'a FastaEntry<T>) -> Self {
        entry.parts()
    }
}

impl<'a> From<FastaEntry<&'a [u8]>> for FastaParts<&'a [u8]> {
    /// Splits the entry into three slices that keep the original buffer's lifetime.
    #[inline]
    fn from(entry: FastaEntry<&'a [u8]>) -> Self {
        Self::from_fields(FastaFields::<&[u8]>::from(entry))
    }
}

impl From<&FastaEntry<Bytes>> for FastaParts<Bytes> {
    /// Shares the entry's sequence ID, description, and sequence as [`Bytes`] slices that can outlive the entry.
    fn from(entry: &FastaEntry<Bytes>) -> Self {
        FastaFields::<Bytes>::from(entry).into_parts()
    }
}

impl<T> From<FastaEntry<T>> for FastaParts<Bytes>
where
    FastaEntry<Bytes>: From<FastaEntry<T>>,
{
    /// Converts the entry into shared [`Bytes`] parts without copying, splitting the header at the first ASCII space.
    fn from(entry: FastaEntry<T>) -> Self {
        Self::from_fields(FastaFields::<Bytes>::from_entry(entry))
    }
}

impl<T> From<FastaEntry<T>> for FastaParts<BytesMut>
where
    FastaEntry<BytesMut>: From<FastaEntry<T>>,
{
    /// Converts the entry into separate [`BytesMut`] parts, splitting the header at the first ASCII space
    /// without copying uniquely owned storage.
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
