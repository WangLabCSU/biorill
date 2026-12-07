#[cfg(feature = "bytes")]
use bytes::{Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastqParts;
use crate::{FastqEntry, FastqFields};

impl<T> FastqParts<T> {
    /// Consumes an entry and splits its header. Choosing `Vec<u8>` copies each
    /// component into its own vector. Use [`FastqEntry::parts`] to borrow them.
    #[inline]
    pub fn from_entry<S>(entry: FastqEntry<S>) -> Self
    where
        Self: From<FastqEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<T: StringBytes> From<FastqEntry<T>> for FastqParts<Vec<u8>> {
    #[inline]
    fn from(entry: FastqEntry<T>) -> Self {
        entry.parts().into_byte_vec_parts()
    }
}

impl<'a, T: StringBytes> From<&'a FastqEntry<T>> for FastqParts<&'a [u8]> {
    #[inline]
    fn from(entry: &'a FastqEntry<T>) -> Self {
        entry.parts()
    }
}

impl<'a> From<FastqEntry<&'a [u8]>> for FastqParts<&'a [u8]> {
    /// Takes the five slices with the lifetime of the original buffer.
    fn from(entry: FastqEntry<&'a [u8]>) -> Self {
        Self::from_fields(FastqFields::<&[u8]>::from(entry))
    }
}

#[cfg(feature = "bytes")]
impl<T: StringBytes> From<FastqEntry<T>> for FastqParts<Bytes> {
    /// Takes shared field slices, following [`FastqFields::<Bytes>::from_entry`] for storage reuse.
    fn from(entry: FastqEntry<T>) -> Self {
        Self::from_fields(FastqFields::<Bytes>::from_entry(entry))
    }
}

#[cfg(feature = "bytes")]
impl From<FastqEntry<BytesMut>> for FastqParts<BytesMut> {
    /// Splits the entry into five mutable components without copying their bytes.
    fn from(entry: FastqEntry<BytesMut>) -> Self {
        Self::from_fields(entry.split_bytes_mut_fields())
    }
}

#[cfg(test)]
mod tests {
    use super::FastqParts;
    use crate::FastqReader;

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
}
