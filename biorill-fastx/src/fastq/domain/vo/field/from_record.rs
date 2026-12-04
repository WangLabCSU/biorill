use std::ops::Range;

#[cfg(feature = "bytes")]
use bytes::{Buf, Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastqField;
use crate::fastq::{FastqParts, FastqRecord};
use crate::HeaderParts;

impl FastqField<Vec<u8>> {
    /// Copies the header, sequence, separator, and quality into independent byte
    /// vectors. The copies exclude the FASTQ markers and line endings.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqField, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r note\r\nAC\r\n+r\r\n12\r\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// let field = FastqField::<Vec<u8>>::from_record(record);
    /// drop(reader);
    /// assert_eq!(field.id(), b"r");
    /// assert_eq!(field.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn from_record<T: StringBytes>(record: FastqRecord<T>) -> Self {
        // A record stores the full header in one range. In benchmarks,
        // `record.field().into_vec_field()` still called the generic conversion
        // for full or split headers. Copy the four ranges directly to avoid that call.
        let (buffer, ranges) = record.into_parts();
        let bytes = buffer.as_bytes();
        let copy = |range: Range<usize>| {
            // SAFETY: each range comes from the record backed by these bytes.
            unsafe { bytes.get_unchecked(range) }.to_vec()
        };
        // Allocate the equal-sized sequence and quality buffers back to back.
        // This order was faster when retaining batches of fields from owned records.
        let sequence = copy(ranges.sequence);
        let quality = copy(ranges.quality);
        let header = HeaderParts::Full(copy(ranges.header));
        let separator = copy(ranges.separator);
        let parts = FastqParts::new(header, sequence, separator, quality);
        // SAFETY: copying each range preserves the validated field contents.
        unsafe { Self::from_parts(parts) }
    }
}

impl<T: StringBytes> From<FastqRecord<T>> for FastqField<Vec<u8>> {
    /// Copies the fields into independent vectors, as in [`Self::from_record`].
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqField, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let field: FastqField<Vec<u8>> = reader.vec_record()?.unwrap().into();
    /// assert_eq!(field.id(), b"r");
    /// assert_eq!(field.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::fastq::error::FastqReadError>(())
    /// ```
    fn from(record: FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> FastqField<&'a [u8]> {
    /// Borrows each field from the record. Replacing a field in the result
    /// leaves the record untouched.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqField, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.vec_record()?.unwrap();
    /// let field = FastqField::<&[u8]>::from_record(&record);
    /// assert_eq!(*field.sequence(), b"AC");
    /// assert_eq!(field.sequence().as_ptr(), record.sequence().as_ptr());
    /// # Ok::<(), biorill_fastx::fastq::error::FastqReadError>(())
    /// ```
    pub fn from_record<T: StringBytes>(record: &'a FastqRecord<T>) -> Self {
        record.field()
    }
}

impl<'a, T: StringBytes> From<&'a FastqRecord<T>> for FastqField<&'a [u8]> {
    /// Borrows the record's fields as byte slices.
    /// Replacing fields in the result does not change the source record.
    fn from(record: &'a FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> From<FastqRecord<&'a [u8]>> for FastqField<&'a [u8]> {
    /// Takes the fields from a borrowed record without copying or revalidating them.
    /// The fields retain the lifetime of the original byte slice.
    fn from(record: FastqRecord<&'a [u8]>) -> Self {
        let (buf, ranges) = record.into_parts();
        // SAFETY: the record's ranges are in bounds and select validated fields.
        // Moving its borrowed buffer preserves both the bytes and their lifetime.
        let slice = |range| unsafe { buf.get_unchecked(range) };
        let parts = FastqParts {
            header: HeaderParts::Full(slice(ranges.header)),
            sequence: slice(ranges.sequence),
            separator: slice(ranges.separator),
            quality: slice(ranges.quality),
        };
        // SAFETY: slicing the record's original buffer retains the validated contents.
        unsafe { Self::from_parts(parts) }
    }
}

#[cfg(feature = "bytes")]
impl FastqField<Bytes> {
    /// Takes the record's fields as shared byte slices that can outlive the record.
    ///
    /// A `Vec<u8>` or `String` supplies its existing buffer. Borrowed input is
    /// copied. For other storage types, see [`StringBytes::into_bytes`].
    /// Sharing can allocate, and any nonempty field keeps the buffer alive.
    /// Use [`FastqRecord::slice_bytes_field`] to share a `Bytes` record directly.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqField, FastqReader};
    /// use bytes::Bytes;
    ///
    /// let field = {
    ///     let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    ///     FastqField::<Bytes>::from_record(reader.vec_record()?.unwrap())
    /// };
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::fastq::error::FastqReadError>(())
    /// ```
    pub fn from_record<T: StringBytes>(record: FastqRecord<T>) -> Self {
        let (storage, ranges) = record.into_parts();
        let mut buf = storage.into_bytes();
        buf.truncate(ranges.quality.end);
        let mut buf = Bytes::from(buf);

        let header = HeaderParts::Full(buf.slice(ranges.header));
        let sequence = buf.slice(ranges.sequence);
        let separator = buf.slice(ranges.separator);
        // The quality is the remaining suffix. Give it the original handle
        // unless it is empty, so an empty field never keeps the allocation alive.
        let quality = if ranges.quality.is_empty() {
            buf.slice(ranges.quality)
        } else {
            buf.advance(ranges.quality.start);
            buf
        };
        // SAFETY: each field contains exactly the bytes selected by the record's
        // validated ranges. Only the final line ending was discarded.
        unsafe {
            Self::from_parts(FastqParts {
                header,
                sequence,
                separator,
                quality,
            })
        }
    }
}

#[cfg(feature = "bytes")]
impl<T: StringBytes> From<FastqRecord<T>> for FastqField<Bytes> {
    /// Consumes the record and returns fields that share owned byte storage.
    /// Reuse and copying follow [`Self::from_record`].
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqField, FastqReader};
    /// use bytes::Bytes;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let field: FastqField<Bytes> = reader.vec_record()?.unwrap().into();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::fastq::error::FastqReadError>(())
    /// ```
    fn from(record: FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(feature = "bytes")]
impl FastqField<BytesMut> {
    /// Consumes a record and splits its storage into mutable fields.
    /// Does not copy field bytes or revalidate them. Splitting may allocate.
    /// See [`FastqRecord::split_bytes_mut_field`].
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqField, FastqReader};
    /// use bytes::BytesMut;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let field = FastqField::<BytesMut>::from_record(reader.bytes_mut_record()?.unwrap());
    /// drop(reader);
    /// assert_eq!(field.id(), b"r");
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::fastq::error::FastqReadError>(())
    /// ```
    pub fn from_record(record: FastqRecord<BytesMut>) -> Self {
        record.split_bytes_mut_field()
    }
}

#[cfg(feature = "bytes")]
impl From<FastqRecord<BytesMut>> for FastqField<BytesMut> {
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

    use super::FastqField;
    use crate::fastq::FastqParts;
    use crate::HeaderParts;

    #[test]
    fn from_record_reuses_the_owned_buffer_for_all_fields() {
        let input = b"@read1 description\r\nA\xff\r\n+read1\r\n12";
        let record = crate::fastq::FastqReader::new(input.as_slice())
            .vec_record()
            .unwrap()
            .unwrap();
        let pointer = record.as_slice_record().into_parts().0.as_ptr();
        let field = FastqField::<Bytes>::from_record(record);
        assert_eq!(
            field.as_slice_field().into_parts(),
            FastqParts::new(
                HeaderParts::Full(b"read1 description".as_slice()),
                b"A\xff",
                b"read1",
                b"12",
            )
        );
        for (field, offset) in [
            (field.id(), 1),
            (field.desc(), 7),
            (field.sequence(), 20),
            (field.separator(), 25),
            (field.quality(), 32),
        ] {
            assert_eq!(field.as_ptr(), pointer.wrapping_add(offset));
        }
        let quality = field.into_parts().quality;
        assert_eq!(quality.as_ref(), b"12");
    }

    #[test]
    fn from_record_copies_borrowed_storage_and_outlives_the_reader() {
        let field = {
            let mut reader = crate::fastq::FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
            let record = reader.slice_record().unwrap().unwrap();
            let pointer = record.sequence().as_ptr();
            let field = FastqField::<Bytes>::from_record(record);
            assert_ne!(field.sequence().as_ptr(), pointer);
            field
        };
        assert_eq!(
            field.as_slice_field().into_parts(),
            FastqParts::new(HeaderParts::Full(b"r".as_slice()), b"AC", b"", b"12")
        );
    }

    #[test]
    fn from_record_preserves_empty_fields() {
        let record = crate::fastq::FastqReader::new(b"@\n\n+\n\n".as_slice())
            .vec_record()
            .unwrap()
            .unwrap();
        let field = FastqField::<Bytes>::from_record(record);
        assert_eq!(
            field.as_slice_field().into_parts(),
            FastqParts::new(HeaderParts::Full(b"".as_slice()), b"", b"", b"")
        );
    }

    #[test]
    fn empty_quality_does_not_share_the_headers_allocation() {
        let record = crate::fastq::FastqReader::new(b"@read\n\n+\n\n".as_slice())
            .vec_record()
            .unwrap()
            .unwrap();
        let parts = FastqField::<Bytes>::from_record(record).into_parts();
        let HeaderParts::Full(header) = parts.header else {
            panic!("expected a full header");
        };
        assert!(header.is_unique());
    }
}
