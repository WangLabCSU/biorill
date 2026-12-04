use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{Buf, BufMut, Bytes, BytesMut};
use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};

use super::{
    line_contents, lines, write_header, write_line, write_lines, FastaField, FastaParts,
    FastaSequence,
};
use crate::fasta::error::FastaError;
use crate::header;

/// A complete FASTA record, including the original header, wrapping, and line endings.
///
/// Iterate over [`Self::sequence_lines`] to borrow sequence bytes. For an editable
/// contiguous sequence, use [`crate::fasta::FastaField::from_record`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastaRecord<T> {
    buf: T,
    offset: usize,
}

impl<T> FastaRecord<T> {
    /// Returns the complete original buffer, consuming the record.
    pub fn into_inner(self) -> T {
        self.buf
    }

    /// Borrows the buffer and retains the record's field boundaries.
    pub fn as_ref(&self) -> FastaRecord<&T> {
        FastaRecord {
            buf: &self.buf,
            offset: self.offset,
        }
    }

    /// Returns the complete buffer and the byte offset where the sequence body starts.
    pub fn into_parts(self) -> (T, usize) {
        (self.buf, self.offset)
    }

    /// Assembles the record from a parsed buffer.
    ///
    /// # Safety
    /// The buffer must contain the complete parsed FASTA record. `offset`
    /// must follow its header line, or equal the buffer length for a header at EOF.
    pub(crate) unsafe fn from_parsed(buf: T, offset: usize) -> Self {
        Self { buf, offset }
    }
}

impl FastaRecord<Vec<u8>> {
    /// Copies and encodes the supplied fields, preserving sequence wrapping.
    /// Use [`FastaField::check_format`] first to check for embedded record boundaries.
    pub fn from_field<T: StringBytes>(field: FastaField<T>) -> Self {
        Self::encode(field.header().as_bytes(), &[], field.sequence().as_bytes())
    }

    fn encode(maybe_seqid: &[u8], maybe_desc: &[u8], sequence: &[u8]) -> Self {
        let mut buf = Vec::new();
        write_header(&mut buf, maybe_seqid, maybe_desc).expect("writing to a Vec cannot fail");
        let offset = buf.len();
        write_lines(&mut buf, sequence).expect("writing to a Vec cannot fail");
        Self { buf, offset }
    }
}

impl<T: StringBytes> From<FastaField<T>> for FastaRecord<Vec<u8>> {
    /// Encodes the fields into a new record buffer with [`Self::from_field`].
    fn from(field: FastaField<T>) -> Self {
        Self::from_field(field)
    }
}

impl<T: StringBytes> TryFrom<FastaParts<T>> for FastaRecord<Vec<u8>> {
    type Error = FastaError;

    /// Checks the header components and sequence structure, then encodes an owned record.
    fn try_from(parts: FastaParts<T>) -> Result<Self, Self::Error> {
        parts.check_format()?;
        Ok(Self::encode(
            parts.seqid.as_bytes(),
            parts.description.as_bytes(),
            parts.sequence.as_bytes(),
        ))
    }
}

impl<T: StringBytes> FastaRecord<T> {
    /// Borrows the complete original record.
    pub fn as_bytes(&self) -> &[u8] {
        self.buf.as_bytes()
    }

    /// Borrows the header without the leading `>` or line ending.
    pub fn header(&self) -> &[u8] {
        line_contents(&self.buf.as_bytes()[1..self.offset])
    }

    /// Checks that the complete header fits on one line.
    pub fn check_header(&self) -> Result<(), FastaError> {
        Ok(header::check_header(self.header())?)
    }

    /// Splits the title at the first ASCII space, borrowing both components.
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header())
    }

    /// Borrows the sequence ID up to the first ASCII space.
    pub fn seqid(&self) -> &[u8] {
        self.header_components().0
    }

    /// Borrows the description, or an empty slice if absent.
    pub fn desc(&self) -> &[u8] {
        self.header_components().1
    }

    /// Borrows the sequence directly from the record, preserving its original wrapping.
    pub fn sequence(&self) -> FastaSequence<&[u8]> {
        FastaSequence::new(self.raw_sequence())
    }

    /// Borrows the sequence body, including all of its original line endings.
    pub fn raw_sequence(&self) -> &[u8] {
        &self.buf.as_bytes()[self.offset..]
    }

    /// Borrows each sequence line without its line ending. Empty lines yield empty slices.
    pub fn sequence_lines(&self) -> impl Iterator<Item = &[u8]> {
        lines(self.raw_sequence())
    }

    /// Checks each sequence line for IUPAC nucleotides, ignoring ASCII case.
    /// [`FastaError::InvalidSequence`] gives the byte offset across lines, excluding line endings.
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        self.sequence().check()
    }

    /// Borrows the buffer through one level of dereference.
    pub fn as_deref(&self) -> FastaRecord<&T::Target>
    where
        T: Deref,
    {
        FastaRecord {
            buf: self.buf.deref(),
            offset: self.offset,
        }
    }

    /// Borrows the complete record as a slice-backed record.
    pub fn as_slice_record(&self) -> FastaRecord<&[u8]> {
        FastaRecord {
            buf: self.as_bytes(),
            offset: self.offset,
        }
    }

    /// Converts the complete buffer to a vector, reusing storage where possible.
    pub fn into_vec_record(self) -> FastaRecord<Vec<u8>> {
        FastaRecord {
            buf: self.buf.into_bytes(),
            offset: self.offset,
        }
    }

    /// Converts the record buffer to a boxed slice. The buffer may be copied or shrunk to fit.
    pub fn into_boxed_record(self) -> FastaRecord<Box<[u8]>> {
        FastaRecord {
            buf: self.buf.into_bytes().into_boxed_slice(),
            offset: self.offset,
        }
    }

    /// Converts the complete buffer to shared bytes. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    pub fn into_bytes_record(self) -> FastaRecord<Bytes> {
        FastaRecord {
            buf: Bytes::from(self.buf.into_bytes()),
            offset: self.offset,
        }
    }

    /// Converts the complete buffer to mutable bytes. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    pub fn into_bytes_mut_record(self) -> FastaRecord<BytesMut> {
        FastaRecord {
            buf: BytesMut::from(Bytes::from(self.buf.into_bytes())),
            offset: self.offset,
        }
    }

    /// Borrows the complete record as UTF-8 after checking the buffer where needed.
    pub fn try_str_record(&self) -> Result<FastaRecord<&str>, Utf8Error> {
        Ok(FastaRecord {
            buf: self.buf.try_borrow_str()?,
            offset: self.offset,
        })
    }

    /// Converts the complete buffer to a string, returning the original storage on a UTF-8 error.
    pub fn try_into_string_record(self) -> Result<FastaRecord<String>, FromUtf8Error<T>> {
        Ok(FastaRecord {
            buf: self.buf.try_into_string()?,
            offset: self.offset,
        })
    }

    /// Borrows the header and the sequence body, including its original line endings.
    pub fn field(&self) -> FastaField<&[u8]> {
        FastaField::new(self.header(), self.raw_sequence())
    }

    /// Borrows the sequence ID, description and original sequence body.
    pub fn parts(&self) -> FastaParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastaParts::new(seqid, description, self.raw_sequence())
    }

    /// Writes the record with LF endings, preserving header spacing and sequence wrapping.
    /// The last line receives a terminator even when the input omitted it.
    pub fn write(&self, mut writer: impl Write) -> io::Result<()> {
        let (header, sequence) = self.as_bytes().split_at(self.offset);
        write_line(&mut writer, line_contents(header))?;
        if !sequence.is_empty() {
            write_lines(&mut writer, sequence)?;
        }
        Ok(())
    }

    /// Appends the FASTA output of [`Self::write`] to `buf`.
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        buf.reserve(self.as_bytes().len());
        self.write(buf).expect("writing to a Vec cannot fail");
    }

    /// Appends the encoded record to `buf`.
    ///
    /// # Panics
    /// Panics if the buffer runs out of space. A prefix may have been written.
    #[cfg(feature = "bytes")]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        self.write(buf.writer())
            .expect("insufficient FASTA output capacity");
    }
}

impl<'a, T: StringBytes> From<&'a FastaRecord<T>> for FastaRecord<&'a [u8]> {
    fn from(record: &'a FastaRecord<T>) -> Self {
        record.as_slice_record()
    }
}

impl<'a, T: StringBytes> TryFrom<&'a FastaRecord<T>> for FastaRecord<&'a str> {
    type Error = Utf8Error;
    fn try_from(record: &'a FastaRecord<T>) -> Result<Self, Self::Error> {
        record.try_str_record()
    }
}

#[cfg(feature = "bytes")]
impl FastaRecord<Bytes> {
    /// Shares the header and wrapped sequence without copying their bytes.
    pub fn slice_bytes_field(&self) -> FastaField<Bytes> {
        FastaField::new(
            self.buf.slice_ref(self.header()),
            self.buf.slice_ref(self.raw_sequence()),
        )
    }
}

#[cfg(feature = "bytes")]
impl FastaRecord<BytesMut> {
    /// Splits off the header and wrapped sequence without copying the field bytes.
    /// Splitting may allocate.
    pub fn split_bytes_mut_field(self) -> FastaField<BytesMut> {
        let header_len = self.header().len();
        let (mut header, sequence_start) = self.into_parts();
        let sequence = header.split_off(sequence_start);
        header.advance(1);
        header.truncate(header_len);
        FastaField::new(header, sequence)
    }

    /// Freezes the complete record into shared byte storage without copying it.
    pub fn freeze(self) -> FastaRecord<Bytes> {
        FastaRecord {
            buf: self.buf.freeze(),
            offset: self.offset,
        }
    }
}

#[cfg(feature = "bytes")]
impl From<FastaRecord<BytesMut>> for FastaRecord<Bytes> {
    fn from(record: FastaRecord<BytesMut>) -> Self {
        record.freeze()
    }
}

#[cfg(test)]
mod tests {
    use crate::fasta::error::FastaError;
    use crate::fasta::{FastaParts, FastaReader, FastaRecord};

    #[cfg(feature = "bytes")]
    #[test]
    fn splitting_a_mutable_record_shares_its_wrapped_body() {
        for (input, title, body) in [
            (
                b">r note\r\nAC\r\nGU\n".as_slice(),
                b"r note".as_slice(),
                b"AC\r\nGU\n".as_slice(),
            ),
            (b">", b"", b""),
        ] {
            let record = FastaReader::new(input).bytes_mut_record().unwrap().unwrap();
            let body_ptr = record.raw_sequence().as_ptr();
            let field = record.split_bytes_mut_field().freeze();
            assert_eq!(field.header().as_ref(), title);
            assert_eq!(field.sequence().as_bytes(), body);
            if !body.is_empty() {
                assert_eq!(field.sequence().as_bytes().as_ptr(), body_ptr);
            }
        }
    }

    #[test]
    fn try_from_parts_checks_the_split_header_before_the_sequence() {
        let parts = FastaParts::new("r other", "", ">next");
        assert!(matches!(
            FastaRecord::try_from(parts),
            Err(FastaError::InvalidHeader(
                crate::error::HeaderError::InvalidSeqid
            ))
        ));
    }

    #[test]
    fn writing_normalizes_line_endings_and_preserves_wrapping() {
        let mut reader = FastaReader::new(b">r  note\r\nAC\r\n\nGU".as_slice());
        let record = reader.slice_record().unwrap().unwrap();
        let mut output = b"prefix\n".to_vec();
        record.encode_into_vec(&mut output);
        assert_eq!(output, b"prefix\n>r  note\nAC\n\nGU\n");
    }

    #[test]
    fn nucleotide_error_offsets_exclude_line_endings() {
        let mut reader = FastaReader::new(b">r\nacU\r\n\nN*\n".as_slice());
        let record = reader.slice_record().unwrap().unwrap();
        assert!(matches!(
            record.check_sequence(),
            Err(FastaError::InvalidSequence {
                index: 4,
                byte: b'*'
            })
        ));
    }

    #[test]
    fn a_record_built_from_wrapped_parts_keeps_each_sequence_line() {
        let parts = FastaParts::new("r", "note", "AC\r\n\nGU");
        let record = FastaRecord::try_from(parts).unwrap();
        assert_eq!(record.desc(), b"note");
        assert_eq!(record.raw_sequence(), b"AC\n\nGU\n");
        assert!(record.sequence_lines().eq([b"AC".as_slice(), b"", b"GU"]));
    }

    #[test]
    fn embedded_header_newlines_remain_in_the_header_when_encoded() {
        let field = crate::fasta::FastaField::new("r\r\n>continued", "AC");
        let record = FastaRecord::from_field(field);
        assert_eq!(record.seqid(), b"r\r\n>continued");
        assert!(record.check_header().is_err());
        assert_eq!(record.raw_sequence(), b"AC\n");
        let mut output = Vec::new();
        record.write(&mut output).unwrap();
        assert_eq!(output, b">r\r\n>continued\nAC\n");
    }

    #[test]
    fn a_literal_trailing_carriage_return_survives_writing_and_reading() {
        let parts = FastaParts::new("r\r", "", "AC\r");
        let record = FastaRecord::try_from(parts).unwrap();
        assert_eq!(record.as_bytes(), b">r\r\r\nAC\r\r\n");
        let mut encoded = Vec::new();
        record.write(&mut encoded).unwrap();
        let mut reader = FastaReader::new(&encoded[..]);
        let record = reader.slice_record().unwrap().unwrap();
        assert_eq!(record.seqid(), b"r\r");
        assert!(record.sequence_lines().eq([b"AC\r"]));
    }
}
