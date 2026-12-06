#[cfg(feature = "bytes")]
use bytes::{Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastqParts;
use crate::fastq::{FastqField, FastqRecord};

impl FastqParts<Vec<u8>> {
    /// Splits the header at the first ASCII space and copies the five fields
    /// into independent vectors.
    pub fn from_record<T: StringBytes>(record: FastqRecord<T>) -> Self {
        record.parts().into_vec_parts()
    }
}

impl<T: StringBytes> From<FastqRecord<T>> for FastqParts<Vec<u8>> {
    /// Copies the parts into independent vectors as in [`Self::from_record`].
    fn from(record: FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> FastqParts<&'a [u8]> {
    /// Borrows all five fields from the record without copying.
    pub fn from_record<T: StringBytes>(record: &'a FastqRecord<T>) -> Self {
        record.parts()
    }
}

impl<'a, T: StringBytes> From<&'a FastqRecord<T>> for FastqParts<&'a [u8]> {
    fn from(record: &'a FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> From<FastqRecord<&'a [u8]>> for FastqParts<&'a [u8]> {
    /// Consumes the record and borrows from its original input slice.
    #[inline]
    fn from(record: FastqRecord<&'a [u8]>) -> Self {
        FastqField::<&[u8]>::from(record).into_parts()
    }
}

#[cfg(feature = "bytes")]
impl FastqParts<Bytes> {
    /// Shares the five fields in a single owned buffer. Borrowed storage is copied;
    /// for other inputs, storage reuse follows [`StringBytes::into_bytes`].
    pub fn from_record<T: StringBytes>(record: FastqRecord<T>) -> Self {
        FastqField::<Bytes>::from_record(record).into_parts()
    }
}

#[cfg(feature = "bytes")]
impl<T: StringBytes> From<FastqRecord<T>> for FastqParts<Bytes> {
    /// Shares the parts in an owned buffer as in [`Self::from_record`].
    fn from(record: FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(feature = "bytes")]
impl FastqParts<BytesMut> {
    /// Splits the record into five mutable buffers without copying field bytes.
    /// Splitting may allocate.
    pub fn from_record(record: FastqRecord<BytesMut>) -> Self {
        record.split_bytes_mut_field().into_parts()
    }
}

#[cfg(feature = "bytes")]
impl From<FastqRecord<BytesMut>> for FastqParts<BytesMut> {
    fn from(record: FastqRecord<BytesMut>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(test)]
mod tests {
    use super::FastqParts;
    use crate::fastq::FastqReader;

    #[test]
    fn consuming_a_borrowed_record_preserves_the_input_lifetime() {
        let mut reader = FastqReader::new(b"@r  note\r\nAC\r\n+r\r\n!!\r\n".as_slice());
        let record = reader.slice_record().unwrap().unwrap();
        let seqid = record.seqid().as_ptr();
        let parts = FastqParts::<&[u8]>::from(record);
        assert_eq!(
            parts,
            FastqParts::new(b"r".as_slice(), b" note", b"AC", b"r", b"!!")
        );
        assert_eq!(parts.seqid.as_ptr(), seqid);
    }
}
