use std::borrow::Borrow;

#[cfg(feature = "bytes")]
use bytes::{Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastaField;
use crate::fasta::FastaRecord;

impl FastaField<Vec<u8>> {
    /// Copies the header and joins the sequence lines into an independent vector.
    /// Use `record.field().into_vec_field()` to copy the original wrapping.
    pub fn from_record<T: StringBytes>(record: impl Borrow<FastaRecord<T>>) -> Self {
        let record = record.borrow();
        let mut sequence = Vec::with_capacity(record.raw_sequence().len());
        for line in record.sequence() {
            sequence.extend_from_slice(line);
        }
        Self::new(record.header().to_vec(), sequence)
    }
}

impl<T: StringBytes> From<FastaRecord<T>> for FastaField<Vec<u8>> {
    /// Copies the header and sequence body into independent vectors, retaining
    /// the original wrapping. Use [`Self::from_record`] for an unwrapped sequence.
    fn from(record: FastaRecord<T>) -> Self {
        record.field().into_vec_field()
    }
}

impl<'a> FastaField<&'a [u8]> {
    /// Borrows the complete header and wrapped sequence from the record.
    pub fn from_record<T: StringBytes>(record: &'a FastaRecord<T>) -> Self {
        record.field()
    }
}

impl<'a, T: StringBytes> From<&'a FastaRecord<T>> for FastaField<&'a [u8]> {
    fn from(record: &'a FastaRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> From<FastaRecord<&'a [u8]>> for FastaField<&'a [u8]> {
    /// Consumes the record, borrowing from its original input slice.
    fn from(record: FastaRecord<&'a [u8]>) -> Self {
        let header_end = 1 + record.header().len();
        let (buf, sequence_start) = record.into_parts();
        // SAFETY: the header starts after '>', and both offsets came from this record.
        let (header, sequence) = unsafe {
            (
                buf.get_unchecked(1..header_end),
                buf.get_unchecked(sequence_start..),
            )
        };
        Self::new(header, sequence)
    }
}

#[cfg(feature = "bytes")]
impl FastaField<Bytes> {
    /// Shares the header and wrapped sequence in an owned buffer. Borrowed input is copied.
    /// For an already shared record use [`FastaRecord::slice_bytes_field`].
    pub fn from_record<T: StringBytes>(record: FastaRecord<T>) -> Self {
        record.into_bytes_record().slice_bytes_field()
    }
}

#[cfg(feature = "bytes")]
impl<T: StringBytes> From<FastaRecord<T>> for FastaField<Bytes> {
    /// Shares the fields in an owned buffer as in [`Self::from_record`].
    fn from(record: FastaRecord<T>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(feature = "bytes")]
impl FastaField<BytesMut> {
    /// Takes the header and wrapped sequence without copying field bytes.
    pub fn from_record(record: FastaRecord<BytesMut>) -> Self {
        record.split_bytes_mut_field()
    }
}

#[cfg(feature = "bytes")]
impl From<FastaRecord<BytesMut>> for FastaField<BytesMut> {
    fn from(record: FastaRecord<BytesMut>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(test)]
mod tests {
    use super::FastaField;
    use crate::fasta::FastaReader;

    #[test]
    fn converting_a_record_to_owned_fields_preserves_folding() {
        let record = FastaReader::new(b">r\nAC\r\nGU\n".as_slice())
            .vec_record()
            .unwrap()
            .unwrap();
        let field: FastaField<Vec<u8>> = record.into();
        assert_eq!(field.raw_sequence(), b"AC\r\nGU\n");
    }
}
