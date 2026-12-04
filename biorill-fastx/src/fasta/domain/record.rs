use std::io::{self, Write};

#[cfg(feature = "bytes")]
use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::StringBytes;

use super::{line_contents, lines, write_line, write_lines, FastaField, FastaParts, FastaSequence};
use crate::fasta::error::FastaError;
use crate::{Header, HeaderBytesView, HeaderParts};

/// A complete FASTA record, including the original header, wrapping, and line endings.
///
/// Iterate over [`Self::sequence_lines`] to borrow sequence bytes. For an editable
/// contiguous sequence, use [`crate::fasta::FastaField::from_record`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastaRecord<T> {
    buf: T,
    sequence_start: usize,
}

impl<T> FastaRecord<T> {
    /// Returns the complete original buffer, consuming the record.
    pub fn into_inner(self) -> T {
        self.buf
    }

    /// Assembles the record from a parsed buffer.
    ///
    /// # Safety
    /// The buffer must contain the complete parsed FASTA record. `sequence_start`
    /// must follow its header line, or equal the buffer length for a header at EOF.
    pub(crate) unsafe fn from_parsed(buf: T, sequence_start: usize) -> Self {
        Self {
            buf,
            sequence_start,
        }
    }
}

impl FastaRecord<Vec<u8>> {
    /// Copies and encodes the fields into a complete record, preserving sequence wrapping.
    pub fn from_field<T: StringBytes>(field: FastaField<T>) -> Self {
        let mut buf = Vec::new();
        field
            .write_header(&mut buf)
            .expect("writing to a Vec cannot fail");
        let sequence_start = buf.len();
        write_lines(&mut buf, field.sequence().as_bytes()).expect("writing to a Vec cannot fail");
        Self {
            buf,
            sequence_start,
        }
    }
}

impl<T: StringBytes> TryFrom<FastaParts<T>> for FastaRecord<Vec<u8>> {
    type Error = FastaError;

    /// Checks the header and sequence line structure and encodes the fields into an owned record.
    fn try_from(parts: FastaParts<T>) -> Result<Self, Self::Error> {
        Ok(Self::from_field(FastaField::try_from(parts)?))
    }
}

impl<T: StringBytes> FastaRecord<T> {
    /// Borrows the complete original record.
    pub fn as_bytes(&self) -> &[u8] {
        self.buf.as_bytes()
    }

    /// Borrows the header without the leading `>` or line ending.
    pub fn header(&self) -> Header<&[u8]> {
        let header = line_contents(&self.buf.as_bytes()[1..self.sequence_start]);
        // SAFETY: the parser takes one header line, and field construction checks for line feeds.
        unsafe { Header::from_parts(HeaderParts::Full(header)) }
    }

    /// Borrows the ID up to the first ASCII space.
    pub fn id(&self) -> &[u8] {
        HeaderBytesView::from(self.header()).id()
    }

    /// Borrows the description, or an empty slice if absent.
    pub fn desc(&self) -> &[u8] {
        HeaderBytesView::from(self.header()).desc()
    }

    /// Borrows the sequence directly from the record, preserving its original wrapping.
    pub fn sequence(&self) -> FastaSequence<&[u8]> {
        FastaSequence::from_validated(self.raw_sequence())
    }

    /// Borrows the sequence body, including all of its original line endings.
    pub fn raw_sequence(&self) -> &[u8] {
        &self.buf.as_bytes()[self.sequence_start..]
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

    /// Borrows the complete record as a slice-backed record.
    pub fn as_slice_record(&self) -> FastaRecord<&[u8]> {
        FastaRecord {
            buf: self.as_bytes(),
            sequence_start: self.sequence_start,
        }
    }

    /// Converts the complete record to a byte vector, reusing storage where possible.
    pub fn into_vec_record(self) -> FastaRecord<Vec<u8>> {
        FastaRecord {
            buf: self.buf.into_bytes(),
            sequence_start: self.sequence_start,
        }
    }

    /// Writes the record with LF endings, preserving header spacing and sequence wrapping.
    /// The last line receives a terminator even when the input omitted it.
    pub fn write(&self, mut writer: impl Write) -> io::Result<()> {
        let (header, sequence) = self.as_bytes().split_at(self.sequence_start);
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
    pub fn encode_into_buf(&self, buf: &mut impl BufMut) {
        self.write(buf.writer())
            .expect("insufficient FASTA output capacity");
    }
}

#[cfg(feature = "bytes")]
impl FastaRecord<BytesMut> {
    /// Freezes the complete record into shared byte storage without copying it.
    pub fn freeze(self) -> FastaRecord<Bytes> {
        FastaRecord {
            buf: self.buf.freeze(),
            sequence_start: self.sequence_start,
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::fasta::error::FastaError;
    use crate::fasta::{FastaParts, FastaReader, FastaRecord};
    use crate::HeaderParts;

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
        let parts = FastaParts::new(HeaderParts::from_components("r", "note"), "AC\r\n\nGU");
        let record = FastaRecord::try_from(parts).unwrap();
        assert_eq!(record.desc(), b"note");
        assert_eq!(record.raw_sequence(), b"AC\n\nGU\n");
        assert!(record.sequence_lines().eq([b"AC".as_slice(), b"", b"GU"]));
    }

    #[test]
    fn a_literal_trailing_carriage_return_survives_writing_and_reading() {
        let parts = FastaParts::new(HeaderParts::new("r\r"), "AC\r");
        let record = FastaRecord::try_from(parts).unwrap();
        assert_eq!(record.as_bytes(), b">r\r\r\nAC\r\r\n");
        let mut encoded = Vec::new();
        record.write(&mut encoded).unwrap();
        let mut reader = FastaReader::new(&encoded[..]);
        let record = reader.slice_record().unwrap().unwrap();
        assert_eq!(record.id(), b"r\r");
        assert!(record.sequence_lines().eq([b"AC\r"]));
    }
}
