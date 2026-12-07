use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{Buf, BufMut, Bytes, BytesMut};
use stringbytes::StringBytes;

mod from_record;

use super::{encode, FastaParts, FastaSequence};
use crate::error::{FastaError, FieldFromUtf8Error, FieldUtf8Error};
use crate::utils::{check, header};

/// An editable FASTA header and a sequence with optional line breaks.
///
/// Construct one with [`Self::new`] or read one with [`crate::FastaReader::owned_fields`].
/// A supplied sequence keeps its wrapping. Protein and nucleotide sequences are
/// both accepted. Use [`Self::check_sequence`] to require IUPAC nucleotides.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FastaFields<T> {
    /// The complete header after the leading `>`.
    pub header: T,
    /// The sequence as stored, including any line endings.
    pub seq: T,
}

impl<T> FastaFields<T> {
    /// Takes the complete header and sequence as supplied. Use [`Self::check_format`]
    /// to check record boundaries before writing.
    #[inline]
    pub fn new(header: T, seq: T) -> Self {
        Self { header, seq }
    }

    /// Borrows the stored header and sequence.
    #[inline]
    pub fn as_ref(&self) -> FastaFields<&T> {
        FastaFields::new(&self.header, &self.seq)
    }

    #[inline]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastaFields<U> {
        FastaFields {
            seq: map(self.seq),
            header: map(self.header),
        }
    }
}

impl<T: StringBytes> FastaFields<T> {
    /// Splits the header at the first ASCII space and borrows the sequence with its original wrapping.
    #[inline]
    pub fn parts(&self) -> FastaParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastaParts::new(seqid, description, self.seq.as_bytes())
    }

    /// Borrows the sequence ID up to the first ASCII space.
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        self.header_components().0
    }

    /// Borrows the description, or an empty slice if absent.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        self.header_components().1
    }

    /// Borrows the sequence ID and description together.
    #[inline]
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header.as_bytes())
    }

    /// Borrows each sequence line without its LF or CRLF ending.
    #[inline]
    pub fn seq_lines(&self) -> FastaSequence<'_> {
        FastaSequence::new(self.seq.as_bytes())
    }

    /// Checks the header and sequence for embedded record boundaries and trailing carriage returns.
    pub fn check_format(&self) -> Result<(), FastaError> {
        self.check_header()?;
        self.check_seq()
    }

    /// Rejects a line feed or trailing carriage return in the complete header.
    pub fn check_header(&self) -> Result<(), FastaError> {
        check::check_single_line("header", self.header.as_bytes()).map_err(FastaError::from)
    }

    /// Rejects a line starting with `>` or a sequence field ending in `\r`.
    /// LF and CRLF line endings are accepted.
    ///
    /// ```
    /// use biorill_fasta::error::{FastaError, FormatError};
    /// use biorill_fasta::FastaFields;
    ///
    /// assert!(FastaFields::new("r", "AC>G").check_seq().is_ok());
    /// let fields = FastaFields::new("r", "AC\n>G");
    /// assert_eq!(fields.check_seq(), Err(FastaError::Format(FormatError::UnexpectedGt { field: "seq", index: 3 })));
    /// let error = fields.check_sequence().unwrap_err();
    /// assert_eq!(error, FastaError::Sequence { index: 3, byte: b'>' });
    /// ```
    pub fn check_seq(&self) -> Result<(), FastaError> {
        check::check_fasta_seq(self.seq.as_bytes()).map_err(FastaError::from)
    }

    /// Checks for IUPAC nucleotide symbols, ignoring ASCII case.
    /// Reports the first invalid byte and its offset in the stored sequence, including line endings.
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        check::check_fasta_sequence(self.seq.as_bytes())
    }

    /// Borrows each field through one level of dereference.
    ///
    /// ```
    /// use biorill_fasta::FastaFields;
    ///
    /// let fields = FastaFields::new(String::from("r"), String::from("AC\r\nGU"));
    /// let text: FastaFields<&str> = fields.as_deref();
    /// assert_eq!(text.seq, "AC\r\nGU");
    /// ```
    #[inline]
    pub fn as_deref(&self) -> FastaFields<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    /// Borrows both fields as byte slices without copying.
    #[inline]
    pub fn as_byte_slice_fields(&self) -> FastaFields<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts each field to a vector, reusing storage where
    /// [`StringBytes::into_bytes`] allows it.
    #[inline]
    pub fn into_byte_vec_fields(self) -> FastaFields<Vec<u8>> {
        self.map_fields(StringBytes::into_bytes)
    }

    /// Converts each field to a boxed byte slice. Fields may be copied or
    /// shrunk to fit their length.
    #[inline]
    pub fn into_boxed_slice_fields(self) -> FastaFields<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts each field to [`Bytes`]. Storage reuse follows [`StringBytes::into_bytes`].
    /// For [`BytesMut`] fields, [`FastaFields::freeze`] avoids copying.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_fields(self) -> FastaFields<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts each field to [`BytesMut`]. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_mut_fields(self) -> FastaFields<BytesMut> {
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows the fields as UTF-8 text, checking UTF-8 where needed without copying.
    ///
    /// # Errors
    /// [`FieldUtf8Error`] identifies the first invalid field in record order
    /// and the byte offset of the invalid UTF-8 within that field.
    pub fn try_str_fields(&self) -> Result<FastaFields<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Converts each field to a string, reusing storage where
    /// [`StringBytes::try_into_string`] allows it. On failure, the error retains
    /// the first invalid field's name and original storage.
    pub fn try_into_string_fields(self) -> Result<FastaFields<String>, FieldFromUtf8Error<T>> {
        self.try_map_fields(|field, value| {
            value
                .try_into_string()
                .map_err(|source| FieldFromUtf8Error { field, source })
        })
    }

    fn try_map_fields<U, E>(
        self,
        map: impl Fn(&'static str, T) -> Result<U, E>,
    ) -> Result<FastaFields<U>, E> {
        Ok(FastaFields::new(
            map("header", self.header)?,
            map("seq", self.seq)?,
        ))
    }

    /// Writes the header and each sequence line followed by LF.
    ///
    /// # Errors
    /// Returns the writer's error if writing fails. A prefix may already have been written.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        encode::write(self.header.as_bytes(), b"", self.seq_lines(), writer)
    }

    /// Appends the FASTA output of [`Self::write`] to `buf`.
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        encode::encode_into_vec(self.header.as_bytes(), b"", self.seq_lines(), buf)
    }

    /// Appends the encoded FASTA record to `buf`.
    ///
    /// # Panics
    /// Panics if the buffer runs out of space. A prefix may have been written.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        encode::encode_into_buf(self.header.as_bytes(), b"", self.seq_lines(), buf)
    }
}

impl<'a, T: StringBytes> From<&'a FastaFields<T>> for FastaFields<&'a [u8]> {
    fn from(fields: &'a FastaFields<T>) -> Self {
        fields.as_byte_slice_fields()
    }
}

#[cfg(feature = "bytes")]
impl FastaFields<BytesMut> {
    /// Freezes both buffers without copying their contents.
    #[inline]
    pub fn freeze(self) -> FastaFields<Bytes> {
        self.map_fields(BytesMut::freeze)
    }
}

#[cfg(feature = "bytes")]
impl From<FastaFields<BytesMut>> for FastaFields<Bytes> {
    fn from(fields: FastaFields<BytesMut>) -> Self {
        fields.freeze()
    }
}

impl<T: StringBytes + fmt::Display> fmt::Display for FastaFields<T> {
    /// Formats the header and sequence as supplied, adding a newline after each.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, ">{}\n{}", self.header, self.seq)
    }
}

impl<'a> FastaFields<&'a [u8]> {
    /// Splits the header without copying. The parts borrow the original slices.
    #[inline]
    pub fn into_parts(self) -> FastaParts<&'a [u8]> {
        let (seqid, description) = header::components(self.header);
        FastaParts::new(seqid, description, self.seq)
    }
}

impl FastaFields<Vec<u8>> {
    /// Joins the sequence ID and description into a header and takes the sequence.
    /// An empty description allows the ID to reuse its buffer. Otherwise both
    /// header components are copied. Sequence storage reuse follows [`StringBytes::into_bytes`].
    pub fn from_parts<T: StringBytes>(parts: FastaParts<T>) -> Self {
        Self::new(
            Self::join_header(parts.seqid, parts.description.as_bytes()),
            parts.seq.into_bytes(),
        )
    }

    #[inline(always)]
    fn join_header(seqid: impl StringBytes, description: &[u8]) -> Vec<u8> {
        if description.is_empty() {
            return seqid.into_bytes();
        }
        let seqid = seqid.as_bytes();
        let mut header = Vec::with_capacity(seqid.len() + 1 + description.len());
        header.extend_from_slice(seqid);
        header.push(b' ');
        header.extend_from_slice(description);
        header
    }

    /// Splits the header into owned fields. Only the description needs its own allocation.
    pub fn into_parts(self) -> FastaParts<Vec<u8>> {
        let mut seqid = self.header;
        let description = match memchr::memchr(b' ', &seqid) {
            Some(space) => {
                let description = seqid.split_off(space + 1);
                seqid.truncate(space);
                description
            }
            None => Vec::new(),
        };
        FastaParts::new(seqid, description, self.seq)
    }
}

impl<T: StringBytes> TryFrom<FastaParts<T>> for FastaFields<Vec<u8>> {
    type Error = FastaError;

    /// Checks the parts before joining the sequence ID and description into a header.
    fn try_from(parts: FastaParts<T>) -> Result<Self, Self::Error> {
        parts.check_format()?;
        Ok(Self::from_parts(parts))
    }
}

#[cfg(feature = "bytes")]
impl FastaFields<BytesMut> {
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
        FastaParts::new(seqid, description, self.seq)
    }
}

#[cfg(feature = "bytes")]
impl FastaFields<Bytes> {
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
        FastaParts::new(seqid, description, self.seq)
    }
}

#[cfg(test)]
mod tests {
    use super::FastaFields;
    use crate::error::{FastaError, FormatError};
    use crate::{FastaParts, FastaReader};

    #[test]
    fn from_parts_reuses_the_sequence_id_buffer_for_an_empty_description() {
        let seqid = b"read1".to_vec();
        let ptr = seqid.as_ptr();
        let parts = FastaParts::new(seqid, Vec::new(), Vec::new());
        let fields = FastaFields::from_parts(parts);
        assert_eq!(fields.header, b"read1");
        assert_eq!(fields.header.as_ptr(), ptr);
    }

    #[test]
    fn display_appends_a_newline_after_each_supplied_field() {
        let fields = FastaFields::new("r\r", "AC\n");
        assert_eq!(fields.to_string(), ">r\r\nAC\n\n");
    }

    #[test]
    fn into_parts_reuses_the_header_allocation_for_the_sequence_id() {
        let fields = FastaReader::new(b">original note\nAC\n".as_slice())
            .owned_fields()
            .unwrap()
            .unwrap();
        let pointer = fields.seqid().as_ptr();
        let mut parts = fields.into_parts();
        parts.description = b"new".to_vec();
        assert_eq!(parts.seqid, b"original");
        assert_eq!(parts.seqid.as_ptr(), pointer);
        assert_eq!(parts.description, b"new");
    }

    #[test]
    fn manually_supplied_sequences_keep_their_wrapping() {
        let mut fields = FastaFields::new("r", "AC\nGT");
        assert_eq!(fields.seq, "AC\nGT");
        fields.seq = "aC\r\n\nGu\n";
        assert_eq!(fields.seq, "aC\r\n\nGu\n");
        assert!(fields.check_sequence().is_ok());
        let mut output = Vec::new();
        fields.encode_into_vec(&mut output);
        assert_eq!(output, b">r\naC\n\nGu\n");
    }

    #[test]
    fn check_format_checks_the_end_of_the_whole_sequence_field() {
        let mut fields = FastaFields::new("r", "AC\r\r\nGU");
        fields.check_format().unwrap();
        fields.seq = "AC\r\nGU\r\n";
        fields.check_format().unwrap();
        fields.seq = "AC\r\nGU\r";
        assert!(matches!(
            fields.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "seq",
                index: 6
            }))
        ));
    }

    #[test]
    fn check_format_reports_a_trailing_carriage_return_in_the_header() {
        let fields = FastaFields::new("r\r", "AC");
        assert!(matches!(
            fields.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "header",
                index: 1
            }))
        ));
    }

    #[test]
    fn edited_sequences_are_checked_on_request() {
        let mut fields = FastaFields::new("r", ">first");
        assert!(matches!(
            fields.check_format(),
            Err(FastaError::Format(FormatError::UnexpectedGt {
                field: "seq",
                index: 0
            }))
        ));
        fields.seq = "A\r\n>next";
        assert_eq!(fields.seq, "A\r\n>next");
        assert!(matches!(
            fields.check_seq(),
            Err(FastaError::Format(FormatError::UnexpectedGt {
                field: "seq",
                index: 3
            }))
        ));
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_appends_wrapped_sequence_lines_with_lf_endings() {
        let fields = FastaFields::new("r", "AC\r\nGT");
        let mut buf = bytes::BytesMut::from(b"prefix\n".as_slice());
        fields.encode_into_buf(&mut buf);
        assert_eq!(&buf[..], b"prefix\n>r\nAC\nGT\n");
    }
}
