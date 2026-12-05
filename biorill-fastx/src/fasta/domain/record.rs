use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{Buf, BufMut, Bytes, BytesMut};
use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};

use super::{write_line, write_lines, FastaField, FastaParts, FastaSequence};
use crate::error::FastaError;
use crate::utils::{check, header};

/// A complete FASTA record, including the original header, wrapping, and line endings.
///
/// Use [`Self::seq_lines`] to iterate over the sequence lines. For an editable
/// contiguous sequence, use [`crate::fasta::FastaField::from_record`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastaRecord<T> {
    buf: T,
    // 1 <= header_end <= sequence_start <= buf.len(). The intervening bytes
    // are the header's line ending. StringBytes conversions preserve these offsets.
    header_end: usize,
    sequence_start: usize,
}

impl<T> FastaRecord<T> {
    /// Borrows the buffer and retains the record's field boundaries.
    pub fn as_ref(&self) -> FastaRecord<&T> {
        FastaRecord {
            buf: &self.buf,
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        }
    }

    /// Returns the complete buffer and the byte offset where the sequence body starts.
    pub fn into_parts(self) -> (T, usize) {
        (self.buf, self.sequence_start)
    }

    /// Assembles the record from a parsed buffer.
    ///
    /// # Safety
    /// The buffer must contain the complete parsed FASTA record, beginning with `>`.
    /// `header_end` must be the exclusive end of the header contents, and
    /// `sequence_start` must follow the header's line ending. For an unterminated
    /// header at EOF, both offsets must equal the buffer length.
    pub(crate) unsafe fn from_parsed(buf: T, header_end: usize, sequence_start: usize) -> Self {
        Self {
            buf,
            header_end,
            sequence_start,
        }
    }
}

impl<T: StringBytes> FastaRecord<T> {
    /// Borrows the buffer through one level of dereference.
    pub fn as_deref(&self) -> FastaRecord<&T::Target>
    where
        T: Deref,
    {
        FastaRecord {
            buf: self.buf.deref(),
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        }
    }

    /// Borrows the header without the leading `>` or line ending.
    pub fn header(&self) -> &[u8] {
        // SAFETY: the record starts with '>' and header_end is within its buffer.
        unsafe { self.buf.as_bytes().get_unchecked(1..self.header_end) }
    }

    /// Splits the title at the first ASCII space, borrowing both components.
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header())
    }

    /// Borrows the sequence ID up to the first ASCII space.
    pub fn seqid(&self) -> &[u8] {
        header::components(self.header()).0
    }

    /// Borrows the description, or an empty slice if absent.
    pub fn desc(&self) -> &[u8] {
        header::components(self.header()).1
    }

    /// Borrows the sequence body, including all of its original line endings.
    pub fn raw_seq(&self) -> &[u8] {
        // SAFETY: sequence_start is at or before the end of this record's buffer.
        unsafe { self.buf.as_bytes().get_unchecked(self.sequence_start..) }
    }

    /// Returns an iterator over the sequence lines.
    pub fn seq_lines(&self) -> FastaSequence<'_> {
        FastaSequence::new(self.raw_seq())
    }

    /// Checks the header and sequence body for a trailing carriage return.
    /// LF and CRLF line endings are accepted. Use [`Self::check_sequence`]
    /// to check the nucleotide alphabet.
    pub fn check_format(&self) -> Result<(), FastaError> {
        self.check_header()?;
        self.check_seq()
    }

    /// Rejects a carriage return at the end of the header contents.
    pub fn check_header(&self) -> Result<(), FastaError> {
        check::check_trailing_cr("header", self.header()).map_err(FastaError::from)
    }

    /// Rejects a carriage return at the end of the stored sequence body.
    pub fn check_seq(&self) -> Result<(), FastaError> {
        check::check_trailing_cr("seq", self.raw_seq()).map_err(FastaError::from)
    }

    /// Checks each sequence line for IUPAC nucleotides, ignoring ASCII case.
    /// Reports the first invalid byte and its offset in [`Self::raw_seq`].
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        check::check_fasta_sequence(self.raw_seq())
    }

    /// Borrows the complete record as a slice-backed record.
    pub fn as_slice_record(&self) -> FastaRecord<&[u8]> {
        FastaRecord {
            buf: self.buf.as_bytes(),
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        }
    }

    /// Converts the complete buffer to a vector, reusing storage where possible.
    pub fn into_vec_record(self) -> FastaRecord<Vec<u8>> {
        FastaRecord {
            buf: self.buf.into_bytes(),
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        }
    }

    /// Converts the record buffer to a boxed slice. The buffer may be copied or shrunk to fit.
    pub fn into_boxed_record(self) -> FastaRecord<Box<[u8]>> {
        FastaRecord {
            buf: self.buf.into_bytes().into_boxed_slice(),
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        }
    }

    /// Converts the complete buffer to shared bytes. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    pub fn into_bytes_record(self) -> FastaRecord<Bytes> {
        FastaRecord {
            buf: Bytes::from(self.buf.into_bytes()),
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        }
    }

    /// Converts the complete buffer to mutable bytes. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    pub fn into_bytes_mut_record(self) -> FastaRecord<BytesMut> {
        FastaRecord {
            buf: BytesMut::from(Bytes::from(self.buf.into_bytes())),
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        }
    }

    /// Borrows the complete record as UTF-8 after checking the buffer where needed.
    pub fn try_str_record(&self) -> Result<FastaRecord<&str>, Utf8Error> {
        Ok(FastaRecord {
            buf: self.buf.try_borrow_str()?,
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        })
    }

    /// Converts the complete buffer to a string, returning the original storage on a UTF-8 error.
    pub fn try_into_string_record(self) -> Result<FastaRecord<String>, FromUtf8Error<T>> {
        Ok(FastaRecord {
            buf: self.buf.try_into_string()?,
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        })
    }

    /// Borrows the header and the sequence body, including its original line endings.
    pub fn field(&self) -> FastaField<&[u8]> {
        FastaField::new(self.header(), self.raw_seq())
    }

    /// Borrows the sequence ID, description and original sequence body.
    pub fn parts(&self) -> FastaParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastaParts::new(seqid, description, self.raw_seq())
    }

    /// Writes the record with LF endings, preserving header spacing and sequence wrapping.
    /// The last line receives a terminator even when the input omitted it.
    pub fn write(&self, mut writer: impl Write) -> io::Result<()> {
        // SAFETY: header_end is within the buffer. This prefix includes the '>' marker.
        let header = unsafe { self.buf.as_bytes().get_unchecked(..self.header_end) };
        write_line(&mut writer, header)?;
        let seq = self.raw_seq();
        if !seq.is_empty() {
            write_lines(&mut writer, seq)?;
        }
        Ok(())
    }

    /// Appends the FASTA output of [`Self::write`] to `buf`.
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        buf.reserve(self.buf.as_bytes().len());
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
            self.buf.slice_ref(self.raw_seq()),
        )
    }
}

#[cfg(feature = "bytes")]
impl FastaRecord<BytesMut> {
    /// Splits off the header and wrapped sequence without copying the field bytes.
    /// Splitting may allocate.
    pub fn split_bytes_mut_field(self) -> FastaField<BytesMut> {
        let mut header = self.buf;
        let seq = header.split_off(self.sequence_start);
        header.truncate(self.header_end);
        header.advance(1);
        FastaField::new(header, seq)
    }

    /// Freezes the complete record into shared byte storage without copying it.
    pub fn freeze(self) -> FastaRecord<Bytes> {
        FastaRecord {
            buf: self.buf.freeze(),
            header_end: self.header_end,
            sequence_start: self.sequence_start,
        }
    }
}

#[cfg(feature = "bytes")]
impl From<FastaRecord<BytesMut>> for FastaRecord<Bytes> {
    fn from(record: FastaRecord<BytesMut>) -> Self {
        record.freeze()
    }
}

impl FastaRecord<Vec<u8>> {
    /// Checks and copies the full header and wrapped sequence into one FASTA record.
    ///
    /// # Errors
    /// Returns the first error from [`FastaField::check_format`].
    ///
    /// ```
    /// use biorill_fastx::fasta::{FastaField, FastaRecord};
    ///
    /// let record = FastaRecord::try_from_field(FastaField::new("r protein", "ME\r\nLK*"))?;
    /// assert_eq!(record.header(), b"r protein");
    /// assert!(record.seq_lines().eq([b"ME".as_slice(), b"LK*"]));
    /// # Ok::<(), biorill_fastx::error::FastaError>(())
    /// ```
    pub fn try_from_field<T: StringBytes>(field: FastaField<T>) -> Result<Self, FastaError> {
        field.check_format()?;
        let field = field.as_slice_field();
        let mut buf = Vec::new();
        field.encode_into_vec(&mut buf);
        Ok(Self::from_encoded(buf, field.header.len()))
    }

    /// Checks and copies the parts into one FASTA record. A nonempty description
    /// follows the sequence ID with one separating space.
    ///
    /// # Errors
    /// Returns the first error from [`FastaParts::check_format`].
    pub fn try_from_parts<T: StringBytes>(parts: FastaParts<T>) -> Result<Self, FastaError> {
        parts.check_format()?;
        let parts = parts.as_slice_parts();
        let mut buf = Vec::new();
        parts.encode_into_vec(&mut buf);
        let header_len = if parts.description.is_empty() {
            parts.seqid.len()
        } else {
            parts.seqid.len() + 1 + parts.description.len()
        };
        Ok(Self::from_encoded(buf, header_len))
    }

    fn from_encoded(buf: Vec<u8>, header_len: usize) -> Self {
        // The encoder surrounds the checked header with a leading '>' and one LF.
        let header_end = 1 + header_len;
        Self {
            buf,
            header_end,
            sequence_start: header_end + 1,
        }
    }
}

impl<T: StringBytes> TryFrom<FastaField<T>> for FastaRecord<Vec<u8>> {
    type Error = FastaError;

    /// Checks and encodes the fields with [`Self::try_from_field`].
    fn try_from(field: FastaField<T>) -> Result<Self, Self::Error> {
        Self::try_from_field(field)
    }
}

impl<T: StringBytes> TryFrom<FastaParts<T>> for FastaRecord<Vec<u8>> {
    type Error = FastaError;

    /// Checks and encodes the parts with [`Self::try_from_parts`].
    fn try_from(parts: FastaParts<T>) -> Result<Self, Self::Error> {
        Self::try_from_parts(parts)
    }
}

#[cfg(test)]
mod tests {
    use crate::error::{FastaError, FormatError};
    use crate::fasta::{FastaField, FastaParts, FastaReader, FastaRecord};

    #[test]
    fn header_end_and_sequence_start_bracket_the_header_terminator() {
        for (input, expected) in [
            (b">r\nAC".as_slice(), (2, 3)),
            (b">r\r\nAC", (2, 4)),
            (b">\r\n", (1, 3)),
            (b">r\r", (3, 3)),
            (b">", (1, 1)),
        ] {
            let mut reader = FastaReader::with_capacity(1, input);
            let record = reader.slice_record().unwrap().unwrap();
            assert_eq!((record.header_end, record.sequence_start), expected);
        }
    }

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
            let body_ptr = record.raw_seq().as_ptr();
            let field = record.split_bytes_mut_field().freeze();
            assert_eq!(field.header.as_ref(), title);
            assert_eq!(field.seq.as_ref(), body);
            if !body.is_empty() {
                assert_eq!(field.seq.as_ptr(), body_ptr);
            }
        }
    }

    #[test]
    fn try_from_parts_checks_the_split_header_before_the_sequence() {
        let parts = FastaParts::new("r other", "", ">next");
        assert!(matches!(
            FastaRecord::try_from(parts),
            Err(FastaError::Format(FormatError::UnexpectedSpace {
                field: "seqid",
                index: 1
            }))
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
    fn nucleotide_error_indexes_the_raw_sequence_after_crlf_and_a_blank_line() {
        let mut reader = FastaReader::new(b">r\nAC\r\n\nG*\n".as_slice());
        let record = reader.slice_record().unwrap().unwrap();
        let Err(FastaError::Sequence { index, byte }) = record.check_sequence() else {
            panic!("expected an invalid nucleotide");
        };
        assert_eq!((index, byte), (6, b'*'));
        assert_eq!(record.raw_seq()[index], byte);
    }

    #[test]
    fn a_record_built_from_wrapped_parts_keeps_each_sequence_line() {
        let parts = FastaParts::new("r", "note", "AC\r\n\nGU");
        let record = FastaRecord::try_from(parts).unwrap();
        assert_eq!(record.desc(), b"note");
        assert_eq!(record.raw_seq(), b"AC\n\nGU\n");
        assert!(record.seq_lines().eq([b"AC".as_slice(), b"", b"GU"]));
    }

    #[test]
    fn an_empty_description_places_the_header_terminator_immediately_after_the_id() {
        let record = FastaRecord::try_from_parts(FastaParts::new("r", "", "AC")).unwrap();
        assert_eq!(record.header(), b"r");
        assert_eq!(record.raw_seq(), b"AC\n");
    }

    #[test]
    fn try_from_parts_rejects_a_sequence_ending_in_a_carriage_return() {
        let parts = FastaParts::new("r", "", "AC\r\nGU\r");
        assert!(matches!(
            FastaRecord::try_from(parts),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "seq",
                index: 6
            }))
        ));
    }

    #[test]
    fn try_from_field_rejects_an_embedded_header_line_feed() {
        let field = FastaField::new("r\r\n>continued", "AC");
        assert_eq!(
            FastaRecord::try_from(field),
            Err(FastaError::Format(FormatError::UnexpectedLineFeed {
                field: "header",
                index: 2
            }))
        );
    }

    #[test]
    fn try_from_field_rejects_a_second_record_in_the_sequence() {
        let field = FastaField::new("r", "AC\n>next\nGU");
        assert_eq!(
            FastaRecord::try_from_field(field),
            Err(FastaError::Format(FormatError::UnexpectedGt {
                field: "seq",
                index: 3
            }))
        );
    }

    #[test]
    fn check_format_reports_a_bare_carriage_return_at_sequence_eof() {
        let mut reader = FastaReader::new(b">r\nAC\r".as_slice());
        let record = reader.slice_record().unwrap().unwrap();
        assert_eq!(
            record.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "seq",
                index: 2,
            }))
        );
    }

    #[test]
    fn a_literal_trailing_carriage_return_survives_writing_and_reading() {
        let mut source = FastaReader::new(b">r\r\r\nAC\r\r\n".as_slice());
        let record = source.slice_record().unwrap().unwrap();
        assert_eq!(
            record.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "header",
                index: 1
            }))
        );
        let mut encoded = Vec::new();
        record.write(&mut encoded).unwrap();
        let mut reader = FastaReader::new(&encoded[..]);
        let record = reader.slice_record().unwrap().unwrap();
        assert_eq!(record.seqid(), b"r\r");
        assert!(record.seq_lines().eq([b"AC\r"]));
    }
}
