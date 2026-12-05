use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{Buf, BufMut, Bytes, BytesMut};
use stringbytes::StringBytes;

mod from_record;

use super::{display_sequence, write_header, write_lines, FastaParts, FastaSequence};
use crate::error::{FastaError, FieldFromUtf8Error, FieldUtf8Error, FormatError};
use crate::utils::{header, validation};

/// An editable FASTA header and a sequence with optional line breaks.
///
/// Construct one with [`Self::new`] or read one with [`crate::fasta::FastaReader::vec_field`].
/// A supplied sequence keeps its wrapping. Protein and nucleotide sequences are
/// both accepted. Use [`Self::check_sequence`] to require IUPAC nucleotides.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FastaField<T> {
    header: T,
    sequence: T,
}

impl<T> FastaField<T> {
    /// Takes the complete header and sequence as supplied. Use [`Self::check_format`]
    /// to check record boundaries before writing.
    pub fn new(header: T, sequence: T) -> Self {
        Self { header, sequence }
    }

    /// Borrows the header.
    pub fn header(&self) -> &T {
        &self.header
    }

    /// Replaces the entire header.
    pub fn set_header(&mut self, header: T) {
        self.header = header;
    }

    /// Replaces the sequence, retaining its original line endings.
    pub fn set_sequence(&mut self, sequence: T) {
        self.sequence = sequence;
    }

    /// Borrows the stored header and sequence.
    pub fn as_ref(&self) -> FastaField<&T> {
        FastaField::new(&self.header, &self.sequence)
    }

    /// Borrows each field through one level of dereference.
    pub fn as_deref(&self) -> FastaField<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    #[inline]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastaField<U> {
        FastaField::new(map(self.header), map(self.sequence))
    }
}

impl<T: StringBytes> FastaField<T> {
    /// Returns an iterator over the sequence lines.
    pub fn sequence(&self) -> FastaSequence<'_> {
        FastaSequence::new(self.raw_sequence())
    }

    /// Splits the header at the first ASCII space and borrows the sequence with its original wrapping.
    pub fn as_parts(&self) -> FastaParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastaParts::new(seqid, description, self.raw_sequence())
    }

    /// Borrows the sequence ID up to the first ASCII space.
    pub fn seqid(&self) -> &[u8] {
        self.header_components().0
    }

    /// Borrows the description, or an empty slice if absent.
    pub fn desc(&self) -> &[u8] {
        self.header_components().1
    }

    /// Borrows the sequence ID and description together.
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header.as_bytes())
    }

    /// Rejects a line feed or trailing carriage return in the complete header.
    pub fn check_header(&self) -> Result<(), FormatError> {
        validation::check_single_line("header", self.header.as_bytes())
    }

    /// Checks the header and sequence for embedded record boundaries and trailing carriage returns.
    pub fn check_format(&self) -> Result<(), FastaError> {
        self.check_header()?;
        self.check_sequence_format().map_err(FastaError::from)
    }

    /// Rejects a line starting with `>` or a sequence field ending in `\r`.
    /// LF and CRLF line endings are accepted.
    ///
    /// ```
    /// use biorill_fastx::error::{FastaError, FormatError};
    /// use biorill_fastx::fasta::FastaField;
    ///
    /// assert!(FastaField::new("r", "AC>G").check_sequence_format().is_ok());
    /// let field = FastaField::new("r", "AC\n>G");
    /// assert_eq!(field.check_sequence_format(), Err(FormatError::UnexpectedGt { field: "sequence", index: 3 }));
    /// let error = field.check_sequence().unwrap_err();
    /// assert_eq!(error, FastaError::Sequence { index: 3, byte: b'>' });
    /// ```
    pub fn check_sequence_format(&self) -> Result<(), FormatError> {
        validation::check_fasta_sequence_format(self.raw_sequence())
    }

    /// Checks for IUPAC nucleotide symbols, ignoring ASCII case.
    /// Reports the first invalid byte and its offset in the stored sequence, including line endings.
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        validation::check_fasta_sequence(self.raw_sequence())
    }

    /// Borrows both fields as byte slices without copying.
    #[inline]
    pub fn as_slice_field(&self) -> FastaField<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts each field to a vector, reusing storage where
    /// [`StringBytes::into_bytes`] allows it.
    #[inline]
    pub fn into_vec_field(self) -> FastaField<Vec<u8>> {
        self.map_fields(StringBytes::into_bytes)
    }

    /// Converts each field to a boxed byte slice. Fields may be copied or
    /// shrunk to fit their length.
    #[inline]
    pub fn into_boxed_field(self) -> FastaField<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts each field to [`Bytes`]. Storage reuse follows [`StringBytes::into_bytes`].
    /// For [`BytesMut`] fields, [`FastaField::freeze`] avoids copying.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_field(self) -> FastaField<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts each field to [`BytesMut`]. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_mut_field(self) -> FastaField<BytesMut> {
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows the fields as UTF-8 text, checking UTF-8 where needed without copying.
    /// Returns the name and byte offset of the first invalid field in record order.
    pub fn try_str_field(&self) -> Result<FastaField<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Converts each field to a string, reusing storage where
    /// [`StringBytes::try_into_string`] allows it. On failure, the error retains
    /// the first invalid field's name and original storage.
    pub fn try_into_string_field(self) -> Result<FastaField<String>, FieldFromUtf8Error<T>> {
        self.try_map_fields(|field, value| {
            value
                .try_into_string()
                .map_err(|source| FieldFromUtf8Error { field, source })
        })
    }

    fn try_map_fields<U, E>(
        self,
        map: impl Fn(&'static str, T) -> Result<U, E>,
    ) -> Result<FastaField<U>, E> {
        Ok(FastaField::new(
            map("header", self.header)?,
            map("sequence", self.sequence)?,
        ))
    }

    /// Writes the header and sequence with LF endings, preserving sequence wrapping.
    pub fn write(&self, mut writer: impl Write) -> io::Result<()> {
        write_header(&mut writer, self.header.as_bytes(), &[])?;
        write_lines(&mut writer, self.raw_sequence())
    }

    pub(super) fn raw_sequence(&self) -> &[u8] {
        self.sequence.as_bytes()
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
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        self.write(buf.writer())
            .expect("insufficient FASTA output capacity");
    }
}

impl FastaField<Vec<u8>> {
    /// Splits the header into owned fields. Only the description needs its own allocation.
    pub fn into_parts(self) -> FastaParts<Vec<u8>> {
        let (seqid, description) = header::into_components(self.header);
        FastaParts::new(seqid, description, self.sequence)
    }

    /// Joins the sequence ID and description into a header and takes the sequence.
    /// An empty description allows the ID to reuse its buffer. Otherwise both
    /// header components are copied. Sequence storage reuse follows [`StringBytes::into_bytes`].
    pub fn from_parts<T: StringBytes>(parts: FastaParts<T>) -> Self {
        Self::new(
            header::join_vec(parts.seqid, parts.description.as_bytes()),
            parts.sequence.into_bytes(),
        )
    }
}

impl<T: StringBytes> TryFrom<FastaParts<T>> for FastaField<Vec<u8>> {
    type Error = FastaError;

    /// Checks the parts before joining them into a field.
    fn try_from(parts: FastaParts<T>) -> Result<Self, Self::Error> {
        parts.check_format()?;
        Ok(Self::from_parts(parts))
    }
}

impl<'a, T: StringBytes> From<&'a FastaField<T>> for FastaField<&'a [u8]> {
    fn from(field: &'a FastaField<T>) -> Self {
        field.as_slice_field()
    }
}

#[cfg(feature = "bytes")]
impl FastaField<BytesMut> {
    /// Freezes both buffers without copying their contents.
    #[inline]
    pub fn freeze(self) -> FastaField<Bytes> {
        self.map_fields(BytesMut::freeze)
    }
}

#[cfg(feature = "bytes")]
impl From<FastaField<BytesMut>> for FastaField<Bytes> {
    fn from(field: FastaField<BytesMut>) -> Self {
        field.freeze()
    }
}

impl<T: StringBytes + fmt::Display> fmt::Display for FastaField<T> {
    /// Formats the fields as FASTA, retaining the supplied sequence line endings.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, ">{}", self.header)?;
        display_sequence(f, self.header.as_bytes(), &self.sequence)
    }
}

#[cfg(feature = "bytes")]
impl FastaField<BytesMut> {
    /// Splits the header at the first ASCII space without copying field bytes.
    pub fn into_parts(self) -> FastaParts<BytesMut> {
        let mut seqid = self.header;
        let description = match memchr::memchr(b' ', &seqid) {
            Some(space) => {
                let mut description = seqid.split_off(space);
                description.advance(1);
                description
            }
            None => BytesMut::new(),
        };
        FastaParts::new(seqid, description, self.sequence)
    }
}

#[cfg(feature = "bytes")]
impl FastaField<Bytes> {
    /// Splits the header at the first ASCII space without copying field bytes.
    pub fn into_parts(self) -> FastaParts<Bytes> {
        let mut seqid = self.header;
        let description = match memchr::memchr(b' ', &seqid) {
            Some(space) => {
                let mut description = seqid.split_off(space);
                description.advance(1);
                description
            }
            None => Bytes::new(),
        };
        FastaParts::new(seqid, description, self.sequence)
    }
}

impl<'a> FastaField<&'a [u8]> {
    /// Splits the header without copying. The parts borrow the original slices.
    pub fn into_parts(self) -> FastaParts<&'a [u8]> {
        let (seqid, description) = header::components(self.header);
        FastaParts::new(seqid, description, self.sequence)
    }
}

#[cfg(test)]
mod tests {
    use super::FastaField;
    use crate::error::{FastaError, FormatError};
    use crate::fasta::FastaReader;

    #[test]
    fn wrapped_protein_becomes_an_independently_editable_field() {
        let mut reader = FastaReader::new(b">r note\nME\r\nLK*".as_slice());
        let field = reader.vec_field().unwrap().unwrap();
        drop(reader);
        assert!(field.sequence().eq([b"MELK*"]));
        let mut field = field.into_parts();
        field.set_desc(b"edited".to_vec());
        let mut encoded = Vec::new();
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b">r edited\nMELK*\n");
    }

    #[test]
    fn into_parts_reuses_the_header_allocation_for_the_sequence_id() {
        let field = FastaReader::new(b">original note\nAC\n".as_slice())
            .vec_field()
            .unwrap()
            .unwrap();
        let pointer = field.seqid().as_ptr();
        let mut parts = field.into_parts();
        parts.set_desc(b"new".to_vec());
        assert_eq!(parts.seqid, b"original");
        assert_eq!(parts.seqid.as_ptr(), pointer);
        assert_eq!(parts.description, b"new");
    }

    #[test]
    fn manually_supplied_sequences_keep_their_wrapping() {
        let mut field = FastaField::new("r", "AC\nGT");
        assert_eq!(field.raw_sequence(), b"AC\nGT");
        field.set_sequence("aC\r\n\nGu\n");
        assert_eq!(field.raw_sequence(), b"aC\r\n\nGu\n");
        assert!(field.check_sequence().is_ok());
        let mut output = Vec::new();
        field.encode_into_vec(&mut output);
        assert_eq!(output, b">r\naC\n\nGu\n");
    }

    #[test]
    fn check_format_checks_the_end_of_the_whole_sequence_field() {
        let mut field = FastaField::new("r", "AC\r\r\nGU");
        field.check_format().unwrap();
        field.set_sequence("AC\r\nGU\r\n");
        field.check_format().unwrap();
        field.set_sequence("AC\r\nGU\r");
        assert!(matches!(
            field.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "sequence",
                index: 6
            }))
        ));
    }

    #[test]
    fn check_format_reports_a_trailing_carriage_return_in_the_header() {
        let field = FastaField::new("r\r", "AC");
        assert!(matches!(
            field.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "header",
                index: 1
            }))
        ));
    }

    #[test]
    fn edited_sequences_are_checked_on_request() {
        let mut field = FastaField::new("r", ">first");
        assert!(matches!(
            field.check_format(),
            Err(FastaError::Format(FormatError::UnexpectedGt {
                field: "sequence",
                index: 0
            }))
        ));
        field.set_sequence("A\r\n>next");
        assert_eq!(field.raw_sequence(), b"A\r\n>next");
        assert!(matches!(
            field.check_sequence_format(),
            Err(FormatError::UnexpectedGt {
                field: "sequence",
                index: 3
            })
        ));
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn buf_encoders_append_the_record_or_unwrapped_field() {
        let mut reader = FastaReader::new(b">r\nAC\nGT".as_slice());
        let record = reader.slice_record().unwrap().unwrap();
        let mut buf = bytes::BytesMut::new();
        record.encode_into_buf(&mut buf);
        FastaField::<Vec<u8>>::from_record(&record).encode_into_buf(&mut buf);
        assert_eq!(&buf[..], b">r\nAC\nGT\n>r\nACGT\n");
    }
}
