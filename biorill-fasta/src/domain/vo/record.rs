use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{Buf, BufMut, Bytes, BytesMut};
use memchr::memchr;
use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};

use super::{encode, FastaFields, FastaParts, FastaSequence};
use crate::error::FastaError;
use crate::utils::{check, header};

/// A complete FASTA record in one buffer.
///
/// Records from a [`FastaReader`](crate::FastaReader) keep the input bytes, including
/// line endings. Records built from fields or parts keep the sequence wrapping
/// and end the header and each sequence line with LF.
///
/// Use [`Self::seq_lines`] to borrow individual lines or [`Self::fields`] to borrow
/// the header and the complete sequence body.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastaRecord<T> {
    buf: T,
    layout: RecordLayout,
}

/// Byte offsets into the complete FASTA record, including its leading `>`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordLayout {
    /// Exclusive end of the header text, before its line ending.
    pub header_end: usize,
    /// Start of the sequence body. For a header ending at EOF, this equals `header_end`.
    pub sequence_start: usize,
}

impl<T> FastaRecord<T> {
    /// Borrows the buffer and retains the record's field boundaries.
    #[inline]
    pub fn as_ref(&self) -> FastaRecord<&T> {
        FastaRecord {
            buf: &self.buf,
            layout: self.layout.clone(),
        }
    }

    /// Returns the original buffer and its field boundaries, consuming the record.
    ///
    /// ```
    /// use biorill_fasta::{FastaReader, RecordLayout};
    ///
    /// let mut reader = FastaReader::new(b">read\r\nAC\n".as_slice());
    /// let (bytes, layout) = reader.borrowed_record()?.unwrap().into_parts();
    /// assert_eq!(layout, RecordLayout { header_end: 5, sequence_start: 7 });
    /// assert_eq!(&bytes[1..layout.header_end], b"read");
    /// assert_eq!(&bytes[layout.sequence_start..], b"AC\n");
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    #[inline]
    pub fn into_parts(self) -> (T, RecordLayout) {
        (self.buf, self.layout)
    }

    /// Assembles the record from a parsed buffer.
    ///
    /// # Safety
    /// The buffer must contain the complete parsed FASTA record, beginning with `>`.
    /// `header_end` must be the exclusive end of the header contents, and
    /// `sequence_start` must follow the header's line ending. For an unterminated
    /// header at EOF, both offsets must equal the buffer length.
    #[inline]
    pub(crate) unsafe fn from_parsed(buf: T, layout: RecordLayout) -> Self {
        Self { buf, layout }
    }
}

impl<T: StringBytes> FastaRecord<T> {
    /// Borrows the buffer through one level of dereference.
    #[inline]
    pub fn as_deref(&self) -> FastaRecord<&T::Target>
    where
        T: Deref,
    {
        FastaRecord {
            buf: self.buf.deref(),
            layout: self.layout.clone(),
        }
    }

    /// Borrows the header without the leading `>` or line ending.
    #[inline]
    pub fn header(&self) -> &[u8] {
        // SAFETY: the record starts with '>' and header_end is within its buffer.
        unsafe { self.buf.as_bytes().get_unchecked(1..self.layout.header_end) }
    }

    /// Splits the title at the first ASCII space, borrowing both components.
    #[inline]
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header())
    }

    /// Borrows the sequence ID up to the first ASCII space.
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        header::components(self.header()).0
    }

    /// Borrows the description, or an empty slice if absent.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        header::components(self.header()).1
    }

    /// Borrows the sequence body, including its line endings.
    #[inline]
    pub fn raw_seq(&self) -> &[u8] {
        // SAFETY: sequence_start is at or before the end of this record's buffer.
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.layout.sequence_start..)
        }
    }

    /// Returns an iterator over the sequence lines.
    #[inline]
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
    #[inline]
    pub fn check_header(&self) -> Result<(), FastaError> {
        check::check_trailing_cr("header", self.header()).map_err(FastaError::from)
    }

    /// Rejects a carriage return at the end of the stored sequence body.
    #[inline]
    pub fn check_seq(&self) -> Result<(), FastaError> {
        check::check_trailing_cr("seq", self.raw_seq()).map_err(FastaError::from)
    }

    /// Checks each sequence line for IUPAC nucleotides, ignoring ASCII case.
    /// Reports the first invalid byte and its offset in [`Self::raw_seq`].
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        check::check_fasta_sequence(self.raw_seq())
    }

    /// Borrows the complete record as a slice-backed record.
    #[inline]
    pub fn as_byte_slice_record(&self) -> FastaRecord<&[u8]> {
        FastaRecord {
            buf: self.buf.as_bytes(),
            layout: self.layout.clone(),
        }
    }

    /// Converts the complete buffer to a vector, reusing storage where possible.
    pub fn into_byte_vec_record(self) -> FastaRecord<Vec<u8>> {
        FastaRecord {
            buf: self.buf.into_bytes(),
            layout: self.layout,
        }
    }

    /// Converts the record buffer to a boxed slice. The buffer may be copied or shrunk to fit.
    pub fn into_boxed_slice_record(self) -> FastaRecord<Box<[u8]>> {
        FastaRecord {
            buf: self.buf.into_bytes().into_boxed_slice(),
            layout: self.layout,
        }
    }

    /// Converts the complete buffer to shared bytes. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    pub fn into_bytes_record(self) -> FastaRecord<Bytes> {
        FastaRecord {
            buf: Bytes::from(self.buf.into_bytes()),
            layout: self.layout,
        }
    }

    /// Converts the complete buffer to mutable bytes. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    pub fn into_bytes_mut_record(self) -> FastaRecord<BytesMut> {
        FastaRecord {
            buf: BytesMut::from(Bytes::from(self.buf.into_bytes())),
            layout: self.layout,
        }
    }

    /// Borrows the complete record as UTF-8 after checking the buffer where needed.
    pub fn try_str_record(&self) -> Result<FastaRecord<&str>, Utf8Error> {
        Ok(FastaRecord {
            buf: self.buf.try_borrow_str()?,
            layout: self.layout.clone(),
        })
    }

    /// Converts the complete buffer to a string, returning the original storage on a UTF-8 error.
    pub fn try_into_string_record(self) -> Result<FastaRecord<String>, FromUtf8Error<T>> {
        Ok(FastaRecord {
            buf: self.buf.try_into_string()?,
            layout: self.layout,
        })
    }

    /// Writes the header and each sequence line followed by LF, preserving empty lines.
    ///
    /// # Errors
    /// Returns the writer's error if writing fails. A prefix may already have been written.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        if let Some(record) = self.lf_terminated_bytes() {
            return writer.write_all(record);
        }
        encode::write(self.header(), b"", self.seq_lines(), writer)
    }

    /// Appends the encoded record to `buf`.
    ///
    /// # Panics
    /// Panics if the buffer runs out of space. A prefix may have been written.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        if let Some(record) = self.lf_terminated_bytes() {
            // A short fixed buffer can still accept a prefix one field at a time.
            if buf.remaining_mut() >= record.len() {
                buf.put_slice(record);
                return;
            }
        }
        encode::encode_into_buf(self.header(), b"", self.seq_lines(), buf)
    }

    /// Appends the FASTA output of [`Self::write`] to `buf`.
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        if let Some(record) = self.lf_terminated_bytes() {
            buf.extend_from_slice(record);
        } else {
            encode::encode_into_vec(self.header(), b"", self.seq_lines(), buf);
        }
    }

    #[inline]
    fn lf_terminated_bytes(&self) -> Option<&[u8]> {
        let bytes = self.buf.as_bytes();
        // The parser records the header ending. In the wrapped body, a CR may
        // belong to CRLF, so let the line encoder handle it. A final LF means
        // there is no unterminated line for the encoder to finish.
        (self.layout.sequence_start - self.layout.header_end == 1
            && bytes.ends_with(b"\n")
            && memchr(b'\r', self.raw_seq()).is_none())
        .then_some(bytes)
    }

    /// Borrows the header and the sequence body as returned by [`Self::raw_seq`].
    /// The fields can fail [`FastaFields::check_format`] even before editing.
    ///
    /// ```
    /// use biorill_fasta::{FastaReader, FastaRecord};
    ///
    /// let mut reader = FastaReader::new(b">r\nAC\r".as_slice());
    /// let record = reader.borrowed_record()?.unwrap();
    /// let fields = record.fields();
    /// assert_eq!(fields.seq, b"AC\r");
    /// assert!(fields.check_format().is_err());
    /// assert!(fields.parts().check_format().is_err());
    /// assert!(FastaRecord::try_from_fields(fields).is_err());
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    #[inline]
    pub fn fields(&self) -> FastaFields<&[u8]> {
        FastaFields::new(self.header(), self.raw_seq())
    }

    /// Borrows the sequence ID, description and original sequence body.
    /// Use [`FastaParts::check_format`] to validate the split header and sequence.
    #[inline]
    pub fn parts(&self) -> FastaParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastaParts::new(seqid, description, self.raw_seq())
    }
}

impl<'a, T: StringBytes> From<&'a FastaRecord<T>> for FastaRecord<&'a [u8]> {
    fn from(record: &'a FastaRecord<T>) -> Self {
        record.as_byte_slice_record()
    }
}

impl<'a, T: StringBytes> TryFrom<&'a FastaRecord<T>> for FastaRecord<&'a str> {
    type Error = Utf8Error;
    fn try_from(record: &'a FastaRecord<T>) -> Result<Self, Self::Error> {
        record.try_str_record()
    }
}

impl FastaRecord<Vec<u8>> {
    /// Checks the fields and copies them into a new record with LF line endings.
    ///
    /// # Errors
    /// Returns the first error from [`FastaFields::check_format`].
    ///
    /// ```
    /// use biorill_fasta::{FastaFields, FastaRecord};
    ///
    /// let record = FastaRecord::try_from_fields(FastaFields::new("r protein", "ME\r\nLK*"))?;
    /// assert_eq!(record.header(), b"r protein");
    /// assert_eq!(record.raw_seq(), b"ME\nLK*\n");
    /// # Ok::<(), biorill_fasta::error::FastaError>(())
    /// ```
    pub fn try_from_fields<T: StringBytes>(fields: FastaFields<T>) -> Result<Self, FastaError> {
        fields.check_format()?;
        let fields = fields.as_byte_slice_fields();
        let mut buf = Vec::new();
        fields.encode_into_vec(&mut buf);
        Ok(Self::from_encoded(buf, fields.header.len()))
    }

    /// Checks the parts and copies them into a new record with LF line endings.
    /// A nonempty description follows the sequence ID with one separating space.
    ///
    /// # Errors
    /// Returns the first error from [`FastaParts::check_format`].
    pub fn try_from_parts<T: StringBytes>(parts: FastaParts<T>) -> Result<Self, FastaError> {
        parts.check_format()?;
        let parts = parts.as_byte_slice_parts();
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
            layout: RecordLayout {
                header_end,
                sequence_start: header_end + 1,
            },
        }
    }
}

impl<T: StringBytes> TryFrom<FastaFields<T>> for FastaRecord<Vec<u8>> {
    type Error = FastaError;

    /// Checks and encodes the fields with [`Self::try_from_fields`].
    fn try_from(fields: FastaFields<T>) -> Result<Self, Self::Error> {
        Self::try_from_fields(fields)
    }
}

impl<T: StringBytes> TryFrom<FastaParts<T>> for FastaRecord<Vec<u8>> {
    type Error = FastaError;

    /// Checks and encodes the parts with [`Self::try_from_parts`].
    fn try_from(parts: FastaParts<T>) -> Result<Self, Self::Error> {
        Self::try_from_parts(parts)
    }
}

#[cfg(feature = "bytes")]
impl FastaRecord<Bytes> {
    /// Shares the header and wrapped sequence without copying their bytes.
    pub fn slice_bytes_fields(&self) -> FastaFields<Bytes> {
        FastaFields::new(
            self.buf.slice_ref(self.header()),
            self.buf.slice_ref(self.raw_seq()),
        )
    }
}

#[cfg(feature = "bytes")]
impl FastaRecord<BytesMut> {
    /// Freezes the complete record into shared byte storage without copying it.
    pub fn freeze(self) -> FastaRecord<Bytes> {
        FastaRecord {
            buf: self.buf.freeze(),
            layout: self.layout,
        }
    }

    /// Splits off the header and wrapped sequence without copying the field bytes.
    /// Splitting may allocate.
    pub fn split_bytes_mut_fields(self) -> FastaFields<BytesMut> {
        let mut header = self.buf;
        let seq = header.split_off(self.layout.sequence_start);
        header.truncate(self.layout.header_end);
        header.advance(1);
        FastaFields::new(header, seq)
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
    use crate::error::{FastaError, FormatError};
    use crate::{FastaFields, FastaParts, FastaReader, FastaRecord};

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
            let (buf, layout) = reader.borrowed_record().unwrap().unwrap().into_parts();
            assert_eq!(buf, input);
            assert_eq!((layout.header_end, layout.sequence_start), expected);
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
            let fields = record.split_bytes_mut_fields().freeze();
            assert_eq!(fields.header.as_ref(), title);
            assert_eq!(fields.seq.as_ref(), body);
            if !body.is_empty() {
                assert_eq!(fields.seq.as_ptr(), body_ptr);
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
        let record = reader.borrowed_record().unwrap().unwrap();
        let mut output = b"prefix\n".to_vec();
        record.encode_into_vec(&mut output);
        assert_eq!(output, b"prefix\n>r  note\nAC\n\nGU\n");
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_keeps_the_header_when_a_fixed_buffer_fills() {
        let mut reader = FastaReader::new(b">r\nAC\n".as_slice());
        let record = reader.borrowed_record().unwrap().unwrap();
        let mut out = [0; 3];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            record.encode_into_buf(&mut out.as_mut_slice());
        }));
        assert!(result.is_err());
        assert_eq!(&out, b">r\n");
    }

    #[test]
    fn nucleotide_error_indexes_the_raw_sequence_after_crlf_and_a_blank_line() {
        let mut reader = FastaReader::new(b">r\nAC\r\n\nG*\n".as_slice());
        let record = reader.borrowed_record().unwrap().unwrap();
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
    fn try_from_fields_rejects_an_embedded_header_line_feed() {
        let fields = FastaFields::new("r\r\n>continued", "AC");
        assert_eq!(
            FastaRecord::try_from(fields),
            Err(FastaError::Format(FormatError::UnexpectedLineFeed {
                field: "header",
                index: 2
            }))
        );
    }

    #[test]
    fn try_from_fields_rejects_a_second_record_in_the_sequence() {
        let fields = FastaFields::new("r", "AC\n>next\nGU");
        assert_eq!(
            FastaRecord::try_from_fields(fields),
            Err(FastaError::Format(FormatError::UnexpectedGt {
                field: "seq",
                index: 3
            }))
        );
    }

    #[test]
    fn check_format_reports_a_bare_carriage_return_at_sequence_eof() {
        let mut reader = FastaReader::new(b">r\nAC\r".as_slice());
        let record = reader.borrowed_record().unwrap().unwrap();
        assert_eq!(
            record.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "seq",
                index: 2,
            }))
        );
    }

    #[test]
    fn writing_preserves_a_literal_cr_and_appends_one_lf_per_line() {
        let mut source = FastaReader::new(b">r\r\r\nAC\r\r\n".as_slice());
        let record = source.borrowed_record().unwrap().unwrap();
        assert_eq!(
            record.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "header",
                index: 1
            }))
        );
        let mut encoded = Vec::new();
        record.write(&mut encoded).unwrap();
        assert_eq!(encoded, b">r\r\nAC\r\n");
    }
}
