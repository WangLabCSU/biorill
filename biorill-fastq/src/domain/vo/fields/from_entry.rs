use bytes::{Buf, Bytes, BytesMut};
use stringbytes::AsBytes;

use super::FastqFields;
use crate::FastqEntry;

impl<T> FastqFields<T> {
    /// Consumes an entry and takes its four fields. Choosing `Vec<u8>` copies
    /// each field into its own vector. Use [`FastqEntry::fields`] to borrow them.
    /// With [`Bytes`] or [`BytesMut`], the fields can reuse the entry's buffer.
    #[inline]
    pub fn from_entry<S>(entry: FastqEntry<S>) -> Self
    where
        Self: From<FastqEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<'a, T: AsBytes> From<&'a FastqEntry<T>> for FastqFields<&'a [u8]> {
    #[inline]
    fn from(entry: &'a FastqEntry<T>) -> Self {
        entry.fields()
    }
}

impl<'a> From<FastqEntry<&'a [u8]>> for FastqFields<&'a [u8]> {
    /// Borrows the fields from the original input slice.
    #[inline]
    fn from(entry: FastqEntry<&'a [u8]>) -> Self {
        let (buf, layout) = entry.into_parts();
        // SAFETY: `FastqEntry` guarantees every range in `layout` satisfies
        // `range.start <= range.end <= buf.len()`. Moving the `&'a [u8]` slice
        // preserves both its bytes and its `'a` lifetime.
        let slice = |range| unsafe { buf.get_unchecked(range) };
        Self {
            header: slice(layout.header),
            seq: slice(layout.seq),
            sep: slice(layout.sep),
            qual: slice(layout.qual),
        }
    }
}

impl<T: AsBytes> From<FastqEntry<T>> for FastqFields<Vec<u8>> {
    #[inline]
    fn from(entry: FastqEntry<T>) -> Self {
        entry.fields().into_byte_vec_fields()
    }
}

impl From<&FastqEntry<Bytes>> for FastqFields<Bytes> {
    /// Shares the four fields with the entry. The fields can outlive it.
    /// Creating the shared handles may allocate, but the field bytes stay in place.
    ///
    /// ```
    /// use biorill_fastq::{FastqEntry, FastqFields, FastqReader};
    /// use bytes::Bytes;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let entry: FastqEntry<Bytes> = reader.bytes_mut_entry()?.unwrap().into();
    /// let fields = FastqFields::<Bytes>::from(&entry);
    /// drop(entry);
    /// assert_eq!(fields.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    fn from(entry: &FastqEntry<Bytes>) -> Self {
        let (buf, layout) = entry.as_ref().into_parts();
        Self::new(
            buf.slice(layout.header),
            buf.slice(layout.seq),
            buf.slice(layout.sep),
            buf.slice(layout.qual),
        )
    }
}

impl<T> From<FastqEntry<T>> for FastqFields<Bytes>
where
    FastqEntry<Bytes>: From<FastqEntry<T>>,
{
    /// Converts the entry's buffer to [`Bytes`] and shares it among the four fields without copying field bytes.
    /// Both [`Bytes`] and [`BytesMut`] inputs keep their original bytes in place.
    fn from(entry: FastqEntry<T>) -> Self {
        let (mut buf, layout) = FastqEntry::<Bytes>::from(entry).into_parts();
        // Drop the trailing line ending (LF/CRLF) so `qual` ends right at `buf.len()`.
        buf.truncate(layout.qual.end);

        let header = buf.slice(layout.header);
        let seq = buf.slice(layout.seq);
        let sep = buf.slice(layout.sep);
        // `qual` is the last field in the buffer, so reuse `buf` directly via
        // `advance` instead of calling `slice`. Return `Bytes::new()` when
        // `qual` is empty so it never keeps the underlying allocation alive.
        let qual = if layout.qual.is_empty() {
            Bytes::new()
        } else {
            buf.advance(layout.qual.start);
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

impl<T> From<FastqEntry<T>> for FastqFields<BytesMut>
where
    FastqEntry<BytesMut>: From<FastqEntry<T>>,
{
    /// Takes the entry as [`BytesMut`] and splits it into mutable fields.
    /// Mutable entries and owned vectors keep their storage. Shared [`Bytes`]
    /// and static input are copied once.
    fn from(entry: FastqEntry<T>) -> Self {
        let (mut buf, layout) = FastqEntry::<BytesMut>::from(entry).into_parts();
        // Split from back to front so earlier ranges stay valid in the remaining
        // prefix. Truncate each piece to drop the markers and line endings between fields.
        let mut qual = buf.split_off(layout.qual.start);
        qual.truncate(layout.qual.len());
        let mut sep = buf.split_off(layout.sep.start);
        sep.truncate(layout.sep.len());
        let mut seq = buf.split_off(layout.seq.start);
        seq.truncate(layout.seq.len());
        buf.advance(layout.header.start);
        buf.truncate(layout.header.len());

        Self::new(buf, seq, sep, qual)
    }
}

#[cfg(test)]
mod tests {
    use bytes::{Bytes, BytesMut};

    use super::FastqFields;
    use crate::{FastqEntry, FastqReader};

    #[test]
    fn from_entry_reuses_the_owned_buffer_for_all_fields() {
        let input = b"@read1 description\r\nAn\r\n+read1\r\n12";
        let record = FastqReader::new(input.as_slice())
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
    fn mutable_fields_reuse_the_owned_vector() {
        let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
        let entry = reader.owned_entry().unwrap().unwrap();
        let seq = entry.seq().as_ptr();
        let fields: FastqFields<BytesMut> = entry.into();
        assert_eq!(fields.seq.as_ptr(), seq);
        assert_eq!(
            fields.as_byte_slice_fields(),
            FastqFields::new(b"r".as_slice(), b"AC", b"", b"12")
        );
    }

    #[test]
    fn shared_fields_keep_the_address_of_a_readers_mutable_buffer() {
        let mut reader = FastqReader::new(b"@r\nAC\n+\n!!\n@s\nGT\n+\n##\n".as_slice());
        let entry = reader.bytes_mut_entry().unwrap().unwrap();
        let seq = entry.seq().as_ptr();
        let fields: FastqFields<Bytes> = entry.into();
        assert_eq!(fields.seq.as_ptr(), seq);
        assert_eq!(reader.borrowed_entry().unwrap().unwrap().seq(), b"GT");
        assert_eq!(fields.seq.as_ref(), b"AC");
    }

    #[test]
    fn from_entry_preserves_empty_fields() {
        let record = FastqReader::new(b"@\n\n+\n\n".as_slice())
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
        let record = FastqReader::new(b"@read\n\n+\n\n".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        let pointer = record.as_byte_slice_entry().into_parts().0.as_ptr();
        let fields = FastqFields::<Bytes>::from_entry(record);
        let owned = Vec::from(fields.header);
        assert_eq!(owned.as_ptr(), pointer);
    }

    #[test]
    fn fields_from_a_shared_reference_outlive_the_entry() {
        let record: FastqEntry<Bytes> =
            FastqReader::new(b"@read1 note\r\nAC\r\n+read1\r\n12\r\n".as_slice())
                .bytes_mut_entry()
                .unwrap()
                .unwrap()
                .into();
        let fields = FastqFields::<Bytes>::from(&record);
        let (seqid, desc) = record.header_components();
        let (field_seqid, field_desc) = fields.header_components();
        assert_eq!(field_seqid.as_ptr(), seqid.as_ptr());
        assert_eq!(field_desc.as_ptr(), desc.as_ptr());
        assert_eq!(fields.seq.as_ptr(), record.seq().as_ptr());
        assert_eq!(fields.sep.as_ptr(), record.sep().as_ptr());
        assert_eq!(fields.qual.as_ptr(), record.qual().as_ptr());
        drop(record);
        assert_eq!(
            fields.as_byte_slice_fields(),
            FastqFields::new(b"read1 note".as_slice(), b"AC", b"read1", b"12")
        );
    }

    #[test]
    fn mutable_fields_keep_the_original_field_addresses() {
        let input = b"@read1 note\r\nA\xff\r\n+read1\r\n12";
        let record = FastqReader::new(input.as_slice())
            .bytes_mut_entry()
            .unwrap()
            .unwrap();
        let pointer = record.as_ref().into_parts().0.as_ptr();
        let fields = FastqFields::<BytesMut>::from(record);
        for (bytes, offset) in [
            (fields.seqid(), 1),
            (fields.desc(), 7),
            (fields.seq.as_ref(), 13),
            (fields.sep.as_ref(), 18),
            (fields.qual.as_ref(), 25),
        ] {
            assert_eq!(bytes.as_ptr(), pointer.wrapping_add(offset));
        }
        assert_eq!(
            fields.as_byte_slice_fields(),
            FastqFields::new(b"read1 note".as_slice(), b"A\xff", b"read1", b"12")
        );
    }

    #[test]
    fn mutable_fields_own_disjoint_regions() {
        let record = FastqReader::new(b"@read1\tnote\r\nAC\r\n+read1\r\n12\r\n".as_slice())
            .bytes_mut_entry()
            .unwrap()
            .unwrap();
        let mut fields = FastqFields::<BytesMut>::from(record);
        for (previous, next) in [
            (&fields.header, &fields.seq),
            (&fields.seq, &fields.sep),
            (&fields.sep, &fields.qual),
        ] {
            assert!(previous.as_ptr().wrapping_add(previous.capacity()) <= next.as_ptr());
        }
        fields.seq.resize(fields.seq.capacity(), b'x');
        fields.sep.resize(fields.sep.capacity(), b'x');
        assert_eq!(
            fields.as_deref(),
            FastqFields::new(b"read1\tnote".as_slice(), b"ACxxx", b"read1xx", b"12")
        );
    }

    #[test]
    fn mutable_fields_preserve_empty_fields() {
        let record = FastqReader::new(b"@\n\n+\n\n".as_slice())
            .bytes_mut_entry()
            .unwrap()
            .unwrap();
        assert_eq!(
            FastqFields::<BytesMut>::from(record).as_deref(),
            FastqFields::new(b"".as_slice(), b"", b"", b"")
        );
    }
}
