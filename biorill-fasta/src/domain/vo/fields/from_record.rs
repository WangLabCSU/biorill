#[cfg(feature = "bytes")]
use bytes::{Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastaFields;
use crate::FastaRecord;

impl FastaFields<Vec<u8>> {
    /// Copies the header and the complete sequence body into independent vectors.
    /// The sequence keeps its original wrapping and line endings.
    #[inline]
    pub fn from_record<T: StringBytes>(record: FastaRecord<T>) -> Self {
        record.fields().into_byte_vec_fields()
    }
}

impl<T: StringBytes> From<FastaRecord<T>> for FastaFields<Vec<u8>> {
    /// Copies both fields as in [`Self::from_record`].
    fn from(record: FastaRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> FastaFields<&'a [u8]> {
    /// Borrows the complete header and wrapped sequence from the record.
    pub fn from_record<T: StringBytes>(record: &'a FastaRecord<T>) -> Self {
        record.fields()
    }
}

impl<'a, T: StringBytes> From<&'a FastaRecord<T>> for FastaFields<&'a [u8]> {
    fn from(record: &'a FastaRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> From<FastaRecord<&'a [u8]>> for FastaFields<&'a [u8]> {
    /// Consumes the record, borrowing from its original input slice.
    #[inline]
    fn from(record: FastaRecord<&'a [u8]>) -> Self {
        let (buf, layout) = record.into_parts();
        // SAFETY: the header starts after '>', and both offsets came from this record.
        let (header, seq) = unsafe {
            (
                buf.get_unchecked(1..layout.header_end),
                buf.get_unchecked(layout.sequence_start..),
            )
        };
        Self::new(header, seq)
    }
}

#[cfg(feature = "bytes")]
impl FastaFields<Bytes> {
    /// Shares the header and wrapped sequence in an owned buffer. Borrowed input is copied.
    /// For an already shared record use [`FastaRecord::slice_bytes_fields`].
    pub fn from_record<T: StringBytes>(record: FastaRecord<T>) -> Self {
        record.into_bytes_record().slice_bytes_fields()
    }
}

#[cfg(feature = "bytes")]
impl<T: StringBytes> From<FastaRecord<T>> for FastaFields<Bytes> {
    /// Shares the fields in an owned buffer as in [`Self::from_record`].
    fn from(record: FastaRecord<T>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(feature = "bytes")]
impl FastaFields<BytesMut> {
    /// Takes the header and wrapped sequence without copying field bytes.
    pub fn from_record(record: FastaRecord<BytesMut>) -> Self {
        record.split_bytes_mut_fields()
    }
}

#[cfg(feature = "bytes")]
impl From<FastaRecord<BytesMut>> for FastaFields<BytesMut> {
    fn from(record: FastaRecord<BytesMut>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(test)]
mod tests {
    use super::FastaFields;
    use crate::FastaReader;

    #[test]
    fn converting_a_record_to_owned_fields_preserves_folding() {
        let record = FastaReader::new(b">r\nAC\r\nGU\n".as_slice())
            .owned_record()
            .unwrap()
            .unwrap();
        let fields = FastaFields::<Vec<u8>>::from_record(record.as_ref());
        assert_eq!(fields.seq, b"AC\r\nGU\n");
        let fields: FastaFields<Vec<u8>> = record.into();
        assert_eq!(fields.seq, b"AC\r\nGU\n");
    }
}
