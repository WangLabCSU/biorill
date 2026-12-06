use std::ops::Range;

#[cfg(feature = "bytes")]
use bytes::{Buf, Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastqFields;
use crate::FastqRecord;

impl FastqFields<Vec<u8>> {
    /// Copies the header, sequence, separator, and quality into independent byte
    /// vectors. The copies exclude the FASTQ markers and line endings.
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r note\r\nAC\r\n+r\r\n12\r\n".as_slice());
    /// let record = reader.borrowed_record()?.unwrap();
    /// let fields = FastqFields::<Vec<u8>>::from_record(record);
    /// drop(reader);
    /// assert_eq!(fields.seqid(), b"r");
    /// assert_eq!(fields.seq, b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn from_record<T: StringBytes>(record: FastqRecord<T>) -> Self {
        // Each range becomes one owned field, including all bytes in the header.
        let (buffer, layout) = record.into_parts();
        let bytes = buffer.as_bytes();
        let to_vec = |range: Range<usize>| {
            // SAFETY: each range comes from the record backed by these bytes.
            unsafe { bytes.get_unchecked(range) }.to_vec()
        };
        // Allocate the sequence and quality buffers back to back.
        // This order was faster when retaining batches of fields from owned records.
        let seq = to_vec(layout.seq);
        let qual = to_vec(layout.qual);
        let header = to_vec(layout.header);
        let sep = to_vec(layout.sep);
        Self::new(header, seq, sep, qual)
    }
}

impl<T: StringBytes> From<FastqRecord<T>> for FastqFields<Vec<u8>> {
    /// Copies the fields into independent vectors, as in [`Self::from_record`].
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let fields: FastqFields<Vec<u8>> = reader.owned_record()?.unwrap().into();
    /// assert_eq!(fields.seqid(), b"r");
    /// assert_eq!(fields.seq, b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    fn from(record: FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> FastqFields<&'a [u8]> {
    /// Borrows each field from the record. Replacing a field in the result
    /// leaves the record untouched.
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.owned_record()?.unwrap();
    /// let fields = FastqFields::<&[u8]>::from_record(&record);
    /// assert_eq!(fields.seq, b"AC");
    /// assert_eq!(fields.seq.as_ptr(), record.seq().as_ptr());
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    pub fn from_record<T: StringBytes>(record: &'a FastqRecord<T>) -> Self {
        record.fields()
    }
}

impl<'a, T: StringBytes> From<&'a FastqRecord<T>> for FastqFields<&'a [u8]> {
    /// Borrows the record's fields as byte slices.
    /// Replacing fields in the result does not change the source record.
    fn from(record: &'a FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> From<FastqRecord<&'a [u8]>> for FastqFields<&'a [u8]> {
    /// Takes the fields from a borrowed record without copying or revalidating them.
    /// The fields retain the lifetime of the original byte slice.
    #[inline]
    fn from(record: FastqRecord<&'a [u8]>) -> Self {
        let (buf, ranges) = record.into_parts();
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
impl FastqFields<Bytes> {
    /// Takes the record's fields as shared byte slices that can outlive the record.
    ///
    /// A `Vec<u8>` or `String` supplies its existing buffer. Borrowed input is
    /// copied. For other storage types, see [`StringBytes::into_bytes`].
    /// Sharing can allocate, and any nonempty field keeps the buffer alive.
    /// Use [`FastqRecord::slice_bytes_fields`] to share a `Bytes` record directly.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqReader};
    /// use bytes::Bytes;
    ///
    /// let fields = {
    ///     let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    ///     FastqFields::<Bytes>::from_record(reader.owned_record()?.unwrap())
    /// };
    /// assert_eq!(fields.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    pub fn from_record<T: StringBytes>(record: FastqRecord<T>) -> Self {
        let (storage, ranges) = record.into_parts();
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
impl<T: StringBytes> From<FastqRecord<T>> for FastqFields<Bytes> {
    /// Consumes the record and returns fields that share owned byte storage.
    /// Reuse and copying follow [`Self::from_record`].
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqReader};
    /// use bytes::Bytes;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let fields: FastqFields<Bytes> = reader.owned_record()?.unwrap().into();
    /// assert_eq!(fields.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    fn from(record: FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(feature = "bytes")]
impl FastqFields<BytesMut> {
    /// Consumes a record and splits its storage into mutable fields.
    /// Does not copy field bytes or revalidate them. Splitting may allocate.
    /// See [`FastqRecord::split_bytes_mut_fields`].
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqReader};
    /// use bytes::BytesMut;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let fields = FastqFields::<BytesMut>::from_record(reader.bytes_mut_record()?.unwrap());
    /// drop(reader);
    /// assert_eq!(fields.seqid(), b"r");
    /// assert_eq!(fields.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    pub fn from_record(record: FastqRecord<BytesMut>) -> Self {
        record.split_bytes_mut_fields()
    }
}

#[cfg(feature = "bytes")]
impl From<FastqRecord<BytesMut>> for FastqFields<BytesMut> {
    /// Consumes a record and splits its storage into mutable fields.
    /// Does not copy field bytes. Splitting may allocate.
    /// See [`Self::from_record`].
    fn from(record: FastqRecord<BytesMut>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(all(test, feature = "bytes"))]
mod tests {
    use bytes::Bytes;

    use super::FastqFields;
    use crate::FastqParts;

    #[test]
    fn from_record_reuses_the_owned_buffer_for_all_fields() {
        let input = b"@read1 description\r\nA\xff\r\n+read1\r\n12";
        let record = crate::FastqReader::new(input.as_slice())
            .owned_record()
            .unwrap()
            .unwrap();
        let pointer = record.as_byte_slice_record().into_parts().0.as_ptr();
        let fields = FastqFields::<Bytes>::from_record(record);
        assert_eq!(
            fields.as_byte_slice_fields().into_parts(),
            FastqParts::new(
                b"read1".as_slice(),
                b"description".as_slice(),
                b"A\xff",
                b"read1",
                b"12",
            )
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
        let qual = fields.into_parts().qual;
        assert_eq!(qual.as_ref(), b"12");
    }

    #[test]
    fn from_record_copies_borrowed_storage_and_outlives_the_reader() {
        let fields = {
            let mut reader = crate::FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
            let record = reader.borrowed_record().unwrap().unwrap();
            let pointer = record.seq().as_ptr();
            let fields = FastqFields::<Bytes>::from_record(record);
            assert_ne!(fields.seq.as_ptr(), pointer);
            fields
        };
        assert_eq!(
            fields.as_byte_slice_fields().into_parts(),
            FastqParts::new(b"r".as_slice(), b"".as_slice(), b"AC", b"", b"12")
        );
    }

    #[test]
    fn from_record_preserves_empty_fields() {
        let record = crate::FastqReader::new(b"@\n\n+\n\n".as_slice())
            .owned_record()
            .unwrap()
            .unwrap();
        let fields = FastqFields::<Bytes>::from_record(record);
        assert_eq!(
            fields.as_byte_slice_fields().into_parts(),
            FastqParts::new(b"".as_slice(), b"".as_slice(), b"", b"", b"")
        );
    }

    #[test]
    fn empty_quality_does_not_share_the_headers_allocation() {
        let record = crate::FastqReader::new(b"@read\n\n+\n\n".as_slice())
            .owned_record()
            .unwrap()
            .unwrap();
        let pointer = record.as_byte_slice_record().into_parts().0.as_ptr();
        let parts = FastqFields::<Bytes>::from_record(record).into_parts();
        let owned = Vec::from(parts.seqid);
        assert_eq!(owned.as_ptr(), pointer);
    }
}
