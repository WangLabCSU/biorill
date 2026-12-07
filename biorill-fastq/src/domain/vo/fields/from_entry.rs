#[cfg(feature = "bytes")]
use bytes::{Buf, Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastqFields;
use crate::FastqEntry;

impl<T> FastqFields<T> {
    /// Consumes an entry and takes its four fields. Choosing `Vec<u8>` copies
    /// each field into its own vector. Use [`FastqEntry::fields`] to borrow them.
    #[inline]
    pub fn from_entry<S>(entry: FastqEntry<S>) -> Self
    where
        Self: From<FastqEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<T: StringBytes> From<FastqEntry<T>> for FastqFields<Vec<u8>> {
    #[inline]
    fn from(entry: FastqEntry<T>) -> Self {
        entry.fields().into_byte_vec_fields()
    }
}

impl<'a, T: StringBytes> From<&'a FastqEntry<T>> for FastqFields<&'a [u8]> {
    #[inline]
    fn from(entry: &'a FastqEntry<T>) -> Self {
        entry.fields()
    }
}

impl<'a> From<FastqEntry<&'a [u8]>> for FastqFields<&'a [u8]> {
    /// Borrows the fields from the original input slice.
    #[inline]
    fn from(entry: FastqEntry<&'a [u8]>) -> Self {
        let (buf, ranges) = entry.into_parts();
        // SAFETY: the record's ranges are in bounds for its buffer.
        // Moving its borrowed buffer preserves both the bytes and their lifetime.
        let slice = |range| unsafe { buf.get_unchecked(range) };
        Self {
            header: slice(ranges.header),
            seq: slice(ranges.seq),
            sep: slice(ranges.sep),
            qual: slice(ranges.qual),
        }
    }
}

#[cfg(feature = "bytes")]
impl<T: StringBytes> From<FastqEntry<T>> for FastqFields<Bytes> {
    /// Takes the four fields as shared slices. Owned vector storage can be reused.
    /// Other storage follows [`StringBytes::into_bytes`], which copies borrowed input.
    /// For an existing shared buffer, [`FastqEntry::slice_bytes_fields`] shares it directly.
    fn from(entry: FastqEntry<T>) -> Self {
        let (storage, ranges) = entry.into_parts();
        let mut buf = storage.into_bytes();
        buf.truncate(ranges.qual.end);
        let mut buf = Bytes::from(buf);

        let header = buf.slice(ranges.header);
        let seq = buf.slice(ranges.seq);
        let sep = buf.slice(ranges.sep);
        // The quality is the remaining suffix. Give it the original handle
        // unless it is empty, so an empty field never keeps the allocation alive.
        let qual = if ranges.qual.is_empty() {
            buf.slice(ranges.qual)
        } else {
            buf.advance(ranges.qual.start);
            buf
        };
        Self {
            header,
            seq,
            sep,
            qual,
        }
    }
}

#[cfg(feature = "bytes")]
impl From<FastqEntry<BytesMut>> for FastqFields<BytesMut> {
    /// Splits the entry into four mutable buffers without copying field bytes.
    fn from(entry: FastqEntry<BytesMut>) -> Self {
        entry.split_bytes_mut_fields()
    }
}

#[cfg(all(test, feature = "bytes"))]
mod tests {
    use bytes::Bytes;

    use super::FastqFields;

    #[test]
    fn from_entry_reuses_the_owned_buffer_for_all_fields() {
        let input = b"@read1 description\r\nAn\r\n+read1\r\n12";
        let record = crate::FastqReader::new(input.as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let pointer = record.as_byte_slice_entry().into_parts().0.as_ptr();
        let fields = FastqFields::<Bytes>::from_entry(record);
        assert_eq!(
            fields.as_byte_slice_fields(),
            FastqFields::new(b"read1 description".as_slice(), b"An", b"read1", b"12")
        );
        for (field, offset) in [
            (fields.seqid(), 1),
            (fields.desc(), 7),
            (fields.seq.as_ref(), 20),
            (fields.sep.as_ref(), 25),
            (fields.qual.as_ref(), 32),
        ] {
            assert_eq!(field.as_ptr(), pointer.wrapping_add(offset));
        }
    }

    #[test]
    fn from_entry_copies_borrowed_storage_and_outlives_the_reader() {
        let fields = {
            let mut reader = crate::FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
            let record = reader.borrowed_entry().unwrap().unwrap();
            let pointer = record.seq().as_ptr();
            let fields = FastqFields::<Bytes>::from_entry(record);
            assert_ne!(fields.seq.as_ptr(), pointer);
            fields
        };
        assert_eq!(
            fields.as_byte_slice_fields(),
            FastqFields::new(b"r".as_slice(), b"AC", b"", b"12")
        );
    }

    #[test]
    fn from_entry_preserves_empty_fields() {
        let record = crate::FastqReader::new(b"@\n\n+\n\n".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let fields = FastqFields::<Bytes>::from_entry(record);
        assert_eq!(
            fields.as_byte_slice_fields(),
            FastqFields::new(b"".as_slice(), b"", b"", b"")
        );
    }

    #[test]
    fn empty_quality_does_not_share_the_headers_allocation() {
        let record = crate::FastqReader::new(b"@read\n\n+\n\n".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let pointer = record.as_byte_slice_entry().into_parts().0.as_ptr();
        let fields = FastqFields::<Bytes>::from_entry(record);
        let owned = Vec::from(fields.header);
        assert_eq!(owned.as_ptr(), pointer);
    }
}
