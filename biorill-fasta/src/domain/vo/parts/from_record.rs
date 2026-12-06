#[cfg(feature = "bytes")]
use bytes::{Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastaParts;
use crate::{FastaFields, FastaRecord};

impl FastaParts<Vec<u8>> {
    /// Splits the header at the first ASCII space and copies the three fields
    /// into independent vectors.
    pub fn from_record<T: StringBytes>(record: FastaRecord<T>) -> Self {
        record.parts().into_byte_vec_parts()
    }
}

impl<T: StringBytes> From<FastaRecord<T>> for FastaParts<Vec<u8>> {
    /// Copies the parts into independent vectors as in [`Self::from_record`].
    fn from(record: FastaRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> FastaParts<&'a [u8]> {
    /// Borrows all three fields from the record without copying.
    pub fn from_record<T: StringBytes>(record: &'a FastaRecord<T>) -> Self {
        record.parts()
    }
}

impl<'a, T: StringBytes> From<&'a FastaRecord<T>> for FastaParts<&'a [u8]> {
    fn from(record: &'a FastaRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> From<FastaRecord<&'a [u8]>> for FastaParts<&'a [u8]> {
    /// Consumes the record and borrows from its original input slice.
    #[inline]
    fn from(record: FastaRecord<&'a [u8]>) -> Self {
        FastaFields::<&[u8]>::from(record).into_parts()
    }
}

#[cfg(feature = "bytes")]
impl FastaParts<Bytes> {
    /// Shares the three fields in a single owned buffer. Borrowed storage is copied.
    /// For other inputs, storage reuse follows [`StringBytes::into_bytes`].
    pub fn from_record<T: StringBytes>(record: FastaRecord<T>) -> Self {
        FastaFields::<Bytes>::from_record(record).into_parts()
    }
}

#[cfg(feature = "bytes")]
impl<T: StringBytes> From<FastaRecord<T>> for FastaParts<Bytes> {
    /// Shares the parts in an owned buffer as in [`Self::from_record`].
    fn from(record: FastaRecord<T>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(feature = "bytes")]
impl FastaParts<BytesMut> {
    /// Splits the record into three mutable buffers without copying field bytes.
    /// Splitting may allocate.
    pub fn from_record(record: FastaRecord<BytesMut>) -> Self {
        record.split_bytes_mut_fields().into_parts()
    }
}

#[cfg(feature = "bytes")]
impl From<FastaRecord<BytesMut>> for FastaParts<BytesMut> {
    fn from(record: FastaRecord<BytesMut>) -> Self {
        Self::from_record(record)
    }
}
