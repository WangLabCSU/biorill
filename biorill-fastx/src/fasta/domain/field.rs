use std::io::{self, Write};

#[cfg(feature = "bytes")]
use bytes::BufMut;
use stringbytes::StringBytes;

use super::{write_line, write_lines, FastaSequence};
use crate::fasta::error::FastaError;
use crate::fasta::FastaRecord;
use crate::{Header, HeaderParts};

/// A FASTA header and sequence, ready to validate or edit.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FastaParts<T> {
    /// The full header or its separate ID and description, excluding `>`.
    pub header: HeaderParts<T>,
    /// Sequence contents, optionally wrapped with LF or CRLF.
    pub sequence: T,
}

impl<T> FastaParts<T> {
    /// Takes the header and sequence without scanning or copying either.
    pub fn new(header: HeaderParts<T>, sequence: T) -> Self {
        Self { header, sequence }
    }
}

/// An editable FASTA header and a contiguous sequence.
///
/// Construct one with [`Self::try_from`] or read one with [`crate::fasta::FastaReader::vec_field`].
/// A supplied sequence keeps its wrapping. Protein and nucleotide sequences are
/// both accepted. Use [`Self::check_sequence`] to require IUPAC nucleotides.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FastaField<T> {
    header: Header<T>,
    sequence: FastaSequence<T>,
}

impl<T> FastaField<T> {
    /// Borrows the header.
    pub fn header(&self) -> &Header<T> {
        &self.header
    }

    /// Borrows the header for editing its ID or description.
    pub fn header_mut(&mut self) -> &mut Header<T> {
        &mut self.header
    }

    /// Replaces the entire header.
    pub fn set_header(&mut self, header: Header<T>) {
        self.header = header;
    }

    /// Borrows the stored sequence, including any supplied line endings.
    pub fn sequence(&self) -> &FastaSequence<T> {
        &self.sequence
    }

    /// Returns the header and sequence, consuming the field.
    pub fn into_parts(self) -> FastaParts<T> {
        FastaParts::new(self.header.into_parts(), self.sequence.into_inner())
    }
}

impl<T: StringBytes> TryFrom<FastaParts<T>> for FastaField<T> {
    type Error = FastaError;

    /// Checks the header and the sequence's line structure and takes both values.
    fn try_from(parts: FastaParts<T>) -> Result<Self, Self::Error> {
        Ok(Self {
            header: Header::try_from(parts.header)?,
            sequence: FastaSequence::new(parts.sequence)?,
        })
    }
}

impl<T: StringBytes> FastaField<T> {
    /// Borrows the ID up to the first ASCII space.
    pub fn id(&self) -> &[u8] {
        self.header.id()
    }

    /// Borrows the description, or an empty slice if absent.
    pub fn desc(&self) -> &[u8] {
        self.header.desc()
    }

    /// Borrows the ID and description together.
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        self.header.components()
    }

    /// Replaces the sequence, preserving any LF or CRLF line endings.
    /// If a line starts with `>`, returns [`FastaError::InvalidSequence`]
    /// and leaves the previous sequence in place.
    pub fn set_sequence(&mut self, sequence: T) -> Result<(), FastaError> {
        self.sequence = FastaSequence::new(sequence)?;
        Ok(())
    }

    /// Checks for IUPAC nucleotide symbols, ignoring ASCII case.
    /// [`FastaError::InvalidSequence`] identifies the first invalid byte, excluding
    /// line endings from the offset.
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        self.sequence.check()
    }

    /// Borrows the header and sequence as slices without copying.
    pub fn as_slice_field(&self) -> FastaField<&[u8]> {
        FastaField {
            header: self.header.as_slice_header(),
            sequence: FastaSequence::from_validated(self.sequence.as_bytes()),
        }
    }

    /// Converts each component to a byte vector, reusing its storage where possible.
    pub fn into_vec_field(self) -> FastaField<Vec<u8>> {
        FastaField {
            header: self.header.into_vec_header(),
            sequence: FastaSequence::from_validated(self.sequence.into_inner().into_bytes()),
        }
    }

    /// Writes the header and sequence with LF endings, preserving sequence wrapping.
    pub fn write(&self, mut writer: impl Write) -> io::Result<()> {
        self.write_header(&mut writer)?;
        write_lines(&mut writer, self.sequence.as_bytes())
    }

    pub(super) fn write_header(&self, writer: &mut impl Write) -> io::Result<()> {
        writer.write_all(b">")?;
        match self.header.as_slice_header().into_parts() {
            HeaderParts::Full(header)
            | HeaderParts::Split {
                id: header,
                description: [],
            } => write_line(writer, header),
            HeaderParts::Split { id, description } => {
                writer.write_all(id)?;
                writer.write_all(b" ")?;
                write_line(writer, description)
            }
        }
    }

    /// Appends the FASTA output of [`Self::write`] to `buf`.
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        self.write(buf).expect("writing to a Vec cannot fail");
    }

    /// Appends the encoded field to `buf`.
    ///
    /// # Panics
    /// Panics if the buffer runs out of space. A prefix may have been written.
    #[cfg(feature = "bytes")]
    pub fn encode_into_buf(&self, buf: &mut impl BufMut) {
        self.write(buf.writer())
            .expect("insufficient FASTA output capacity");
    }
}

impl FastaField<Vec<u8>> {
    /// Copies the header and joins the sequence lines into an independent byte vector.
    pub fn from_record<T: StringBytes>(record: &FastaRecord<T>) -> Self {
        let mut sequence = Vec::with_capacity(record.raw_sequence().len());
        for line in record.sequence_lines() {
            sequence.extend_from_slice(line);
        }
        Self {
            header: record.header().into_vec_header(),
            sequence: FastaSequence::from_validated(sequence),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{FastaField, FastaParts};
    use crate::fasta::error::FastaError;
    use crate::fasta::FastaReader;
    use crate::HeaderParts;

    #[test]
    fn wrapped_protein_becomes_an_independently_editable_field() {
        let mut reader = FastaReader::new(b">r note\nME\r\nLK*".as_slice());
        let mut field = reader.vec_field().unwrap().unwrap();
        drop(reader);
        assert_eq!(field.sequence().as_bytes(), b"MELK*");
        field.header_mut().set_desc(b"edited".to_vec()).unwrap();
        let mut encoded = Vec::new();
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b">r edited\nMELK*\n");
    }

    #[test]
    fn manually_supplied_sequences_keep_their_wrapping() {
        let parts = FastaParts::new(HeaderParts::new("r"), "AC\nGT");
        let mut field = FastaField::try_from(parts).unwrap();
        assert_eq!(field.sequence().as_bytes(), b"AC\nGT");
        field.set_sequence("aC\r\n\nGu\n").unwrap();
        assert_eq!(field.sequence().as_bytes(), b"aC\r\n\nGu\n");
        assert!(field.check_sequence().is_ok());
        let mut output = Vec::new();
        field.encode_into_vec(&mut output);
        assert_eq!(output, b">r\naC\n\nGu\n");
    }

    #[test]
    fn rejected_sequence_edits_preserve_the_old_value() {
        let mut field =
            FastaField::try_from(FastaParts::new(HeaderParts::new("r"), "acU")).unwrap();
        assert!(field.check_sequence().is_ok());
        assert!(matches!(
            field.set_sequence(">r"),
            Err(FastaError::InvalidSequence {
                index: 0,
                byte: b'>'
            })
        ));
        assert!(matches!(
            field.set_sequence("A\r\n>next"),
            Err(FastaError::InvalidSequence {
                index: 1,
                byte: b'>'
            })
        ));
        assert_eq!(field.sequence().as_bytes(), b"acU");
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn buf_encoders_append_the_record_or_unwrapped_field() {
        let mut reader = FastaReader::new(b">r\nAC\nGT".as_slice());
        let record = reader.slice_record().unwrap().unwrap();
        let mut buf = bytes::BytesMut::new();
        record.encode_into_buf(&mut buf);
        FastaField::from_record(&record).encode_into_buf(&mut buf);
        assert_eq!(&buf[..], b">r\nAC\nGT\n>r\nACGT\n");
    }
}
