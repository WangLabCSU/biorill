use bytes::{Bytes, BytesMut};
use stringbytes::AsBytes;

use super::FastqParts;
use crate::{FastqEntry, FastqFields};

impl<T> FastqParts<T> {
    /// Consumes an entry and splits its header. Choosing `Vec<u8>` copies each
    /// component into its own vector. Use [`FastqEntry::parts`] to borrow them.
    /// For [`Bytes`] and [`BytesMut`], storage reuse follows [`FastqFields::from_entry`].
    #[inline]
    pub fn from_entry<S>(entry: FastqEntry<S>) -> Self
    where
        Self: From<FastqEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<T: AsBytes> From<FastqEntry<T>> for FastqParts<Vec<u8>> {
    #[inline]
    fn from(entry: FastqEntry<T>) -> Self {
        entry.parts().into_byte_vec_parts()
    }
}

impl<'a, T: AsBytes> From<&'a FastqEntry<T>> for FastqParts<&'a [u8]> {
    #[inline]
    fn from(entry: &'a FastqEntry<T>) -> Self {
        entry.parts()
    }
}

impl<'a> From<FastqEntry<&'a [u8]>> for FastqParts<&'a [u8]> {
    /// Borrows the five slices directly from the entry's input buffer with lifetime `'a`.
    #[inline]
    fn from(entry: FastqEntry<&'a [u8]>) -> Self {
        Self::from_fields(FastqFields::<&[u8]>::from(entry))
    }
}

impl From<&FastqEntry<Bytes>> for FastqParts<Bytes> {
    /// Shares the entry's five components, splitting the header at its first ASCII space.
    /// The components can outlive the entry.
    fn from(entry: &FastqEntry<Bytes>) -> Self {
        FastqFields::<Bytes>::from(entry).into_parts()
    }
}

impl<T> From<FastqEntry<T>> for FastqParts<Bytes>
where
    FastqEntry<Bytes>: From<FastqEntry<T>>,
{
    /// Converts the entry into shared [`Bytes`] parts without copying, splitting the header at the first ASCII space.
    fn from(entry: FastqEntry<T>) -> Self {
        Self::from_fields(FastqFields::<Bytes>::from_entry(entry))
    }
}

impl<T> From<FastqEntry<T>> for FastqParts<BytesMut>
where
    FastqEntry<BytesMut>: From<FastqEntry<T>>,
{
    /// Converts the entry into separate [`BytesMut`] parts, splitting the header at the first ASCII space
    /// without copying uniquely owned storage.
    fn from(entry: FastqEntry<T>) -> Self {
        Self::from_fields(FastqFields::<BytesMut>::from_entry(entry))
    }
}

#[cfg(test)]
mod tests {
    use bytes::{Bytes, BytesMut};

    use super::FastqParts;
    use crate::{FastqEntry, FastqReader};

    #[test]
    fn consuming_a_borrowed_entry_preserves_the_sequence_slice() {
        let mut reader = FastqReader::new(b"@r  note\r\nAx\r\n+r\r\n!!\r\n".as_slice());
        let entry = reader.borrowed_entry().unwrap().unwrap();
        let seq = entry.seq().as_ptr();
        let parts = FastqParts::<&[u8]>::from_entry(entry);
        assert_eq!(
            parts,
            FastqParts::new(b"r".as_slice(), b" note", b"Ax", b"r", b"!!")
        );
        assert_eq!(parts.seq.as_ptr(), seq);
    }

    #[test]
    fn shared_parts_reuse_the_sequence_id_and_description_from_shared_bytes() {
        let mut reader = FastqReader::new(b"@r note\nAC\n+\n!!\n@s\nGT\n+\n##\n".as_slice());
        let entry: FastqEntry<Bytes> = reader.bytes_mut_entry().unwrap().unwrap().into();
        let (seqid, desc) = (entry.seqid().as_ptr(), entry.desc().as_ptr());
        let parts: FastqParts<Bytes> = entry.into();
        assert_eq!(parts.seqid.as_ptr(), seqid);
        assert_eq!(parts.description.as_ptr(), desc);
    }

    #[test]
    fn mutable_parts_copy_a_shared_bytes_buffer() {
        let mut reader = FastqReader::new(b"@r note\nAC\n+\n!!\n".as_slice());
        let entry: FastqEntry<Bytes> = reader.bytes_mut_entry().unwrap().unwrap().into();
        let other = entry.clone();
        let mut parts: FastqParts<BytesMut> = entry.into();
        assert_ne!(parts.seq.as_ptr(), other.seq().as_ptr());
        parts.seq[0] = b'G';
        assert_eq!(parts.seq.as_ref(), b"GC");
        assert_eq!(other.seq(), b"AC");
    }

    #[test]
    fn parts_from_a_shared_reference_outlive_the_entry() {
        let entry: FastqEntry<Bytes> =
            FastqReader::new(b"@id  note\r\nAC\r\n+id\r\n!!\r\n".as_slice())
                .bytes_mut_entry()
                .unwrap()
                .unwrap()
                .into();
        let parts = FastqParts::<Bytes>::from(&entry);
        assert_eq!(parts.seqid.as_ptr(), entry.seqid().as_ptr());
        assert_eq!(parts.description.as_ptr(), entry.desc().as_ptr());
        assert_eq!(parts.seq.as_ptr(), entry.seq().as_ptr());
        drop(entry);
        assert_eq!(
            parts.as_deref(),
            FastqParts::new(b"id".as_slice(), b" note", b"AC", b"id", b"!!")
        );
    }

    #[test]
    fn mutable_parts_keep_both_header_components_in_place() {
        let input = b"@id note\nAC\n+id\n!!\n@next\nGT\n+\n##\n";
        let mut reader = FastqReader::new(input.as_slice());
        let entry = reader.bytes_mut_entry().unwrap().unwrap();
        let id = entry.seqid().as_ptr();
        let desc = entry.desc().as_ptr();
        let mut parts = FastqParts::<BytesMut>::from(entry);
        assert_eq!(parts.seqid.as_ptr(), id);
        assert_eq!(parts.description.as_ptr(), desc);
        parts.seqid[0] = b'I';
        parts.description[0] = b'N';
        assert_eq!(
            parts.as_deref(),
            FastqParts::new(b"Id".as_slice(), b"Note", b"AC", b"id", b"!!")
        );
    }
}
