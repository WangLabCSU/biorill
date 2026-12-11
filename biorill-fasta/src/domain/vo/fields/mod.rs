use std::borrow::Cow;
use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::{AsBytes, AsStr, IntoCow};

mod from;
mod from_entry;

use super::{encode, FastaSequence};
use crate::error::{FastaError, FieldFromUtf8Error, FieldUtf8Error};
use crate::utils::{check, header};

/// An editable FASTA header and sequence.
///
/// Construct one with [`Self::new`] or read one with [`crate::FastaReader::owned_fields`].
/// Sequences keep their original line wrapping, and both protein and nucleotide sequences
/// are accepted. Call [`Self::check_format`] to validate record boundaries or
/// [`Self::check_sequence`] to require IUPAC nucleotides.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FastaFields<T> {
    /// Full header text after the leading `>`, without its trailing line ending.
    pub header: T,
    /// Sequence body as stored, including any line endings.
    pub seq: T,
}

impl<T> FastaFields<T> {
    /// Creates a `FastaFields` from a header and sequence without validating them.
    ///
    /// Call [`Self::check_format`] to verify record boundaries before writing.
    #[inline]
    pub fn new(header: T, seq: T) -> Self {
        Self { header, seq }
    }

    /// Borrows the stored header and sequence.
    #[inline]
    pub fn as_ref(&self) -> FastaFields<&T> {
        FastaFields::new(&self.header, &self.seq)
    }

    /// Converts each field to copy-on-write storage. Slices stay borrowed, and
    /// owned vectors and strings keep their allocations.
    ///
    /// ```
    /// use biorill_fasta::FastaFields;
    ///
    /// let fields = FastaFields::new(String::from("r"), String::from("AC"));
    /// let mut edited = fields.as_ref().into_cow_fields();
    /// edited.header.to_mut().push_str("/1");
    /// assert_eq!(edited.header, "r/1");
    /// assert_eq!(edited.seq.as_ptr(), fields.seq.as_ptr());
    /// ```
    #[inline]
    pub fn into_cow_fields<'a>(self) -> FastaFields<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        self.map_fields(IntoCow::into_cow)
    }

    #[inline]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastaFields<U> {
        FastaFields {
            seq: map(self.seq),
            header: map(self.header),
        }
    }
}

impl<T: AsBytes> FastaFields<T> {
    /// Borrows the sequence ID (the header text before the first ASCII space).
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        self.header_components().0
    }

    /// Borrows the description (the header text after the first ASCII space), or an empty slice if absent.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        self.header_components().1
    }

    /// Splits the header at the first ASCII space into `(seqid, description)`.
    #[inline]
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header.as_bytes())
    }

    /// Returns an iterator over the sequence lines without their LF or CRLF endings.
    #[inline]
    pub fn seq_lines(&self) -> FastaSequence<'_> {
        FastaSequence::new(self.seq.as_bytes())
    }

    /// Validates the FASTA format, then checks that the sequence contains only IUPAC nucleotides.
    ///
    /// Use [`Self::check_format`] alone for protein sequences.
    pub fn check(&self) -> Result<(), FastaError> {
        self.check_format()?;
        self.check_sequence()
    }

    /// Checks the header and sequence for embedded record boundaries and trailing carriage returns.
    pub fn check_format(&self) -> Result<(), FastaError> {
        self.check_header()?;
        self.check_seq()
    }

    /// Rejects a line feed (`\n`) or trailing carriage return (`\r`) in the header.
    pub fn check_header(&self) -> Result<(), FastaError> {
        check::check_single_line("header", self.header.as_bytes()).map_err(FastaError::from)
    }

    /// Rejects any sequence line starting with `>` or a sequence ending in a bare `\r`.
    ///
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
        check::check_seq(self.seq.as_bytes()).map_err(FastaError::from)
    }

    /// Checks that every sequence line contains only IUPAC nucleotide bytes, ignoring ASCII case.
    ///
    /// Reports the first invalid byte and its zero-based offset in `self.seq` (including line endings).
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        check::check_sequence(self.seq.as_bytes())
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
    /// [`AsBytes::into_bytes`] allows it.
    #[inline]
    pub fn into_byte_vec_fields(self) -> FastaFields<Vec<u8>> {
        self.map_fields(AsBytes::into_bytes)
    }

    /// Converts each field to a boxed byte slice. Fields may be copied or
    /// shrunk to fit their length.
    #[inline]
    pub fn into_boxed_slice_fields(self) -> FastaFields<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts each field to [`Bytes`]. Storage reuse follows [`AsBytes::into_bytes`].
    /// Use [`From`] to convert `FastaFields<BytesMut>` without copying.
    #[inline]
    pub fn into_bytes_fields(self) -> FastaFields<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts each field to [`BytesMut`]. Storage reuse follows [`AsBytes::into_bytes`].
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

    /// Converts each field into a `String`, reusing storage where possible.
    ///
    /// # Errors
    /// Returns [`FieldFromUtf8Error`] with the name and original storage of the first
    /// invalid field (checking `header`, then `seq`).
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

    /// Writes the record with LF (`\n`) endings after the header and each sequence line,
    /// preserving empty lines.
    ///
    /// # Errors
    /// Returns the writer's error if writing fails. A prefix may already have been written.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        encode::write(self.header.as_bytes(), b"", self.seq.as_bytes(), writer)
    }

    /// Appends the LF-normalized FASTA record (same output as [`Self::write`]) to `buf`.
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        encode::encode_into_vec(self.header.as_bytes(), b"", self.seq.as_bytes(), buf)
    }

    /// Appends the LF-normalized FASTA record to `buf`.
    ///
    /// # Panics
    /// Panics if `buf` runs out of space. A prefix may already have been written.
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        encode::encode_into_buf(self.header.as_bytes(), b"", self.seq.as_bytes(), buf)
    }
}

impl<T: AsStr> FastaFields<T> {
    /// Borrows each field as UTF-8 text without copying or scanning it.
    ///
    /// ```
    /// use std::sync::Arc;
    /// use biorill_fasta::FastaFields;
    ///
    /// let text = |s: &str| Arc::new(String::from(s));
    /// let fields = FastaFields::new(text("r1"), text("AC"));
    /// let view = fields.as_str_fields();
    /// assert_eq!(view, FastaFields::new("r1", "AC"));
    /// assert_eq!(view.seq.as_ptr(), fields.seq.as_ptr());
    /// ```
    #[inline]
    pub fn as_str_fields(&self) -> FastaFields<&str> {
        self.as_ref().map_fields(AsStr::as_str)
    }

    /// Converts each field to a string without checking UTF-8 again.
    /// Borrowed text is copied and owned strings keep their allocations.
    #[inline]
    pub fn into_string_fields(self) -> FastaFields<String> {
        self.map_fields(AsStr::into_string)
    }
}

impl<T: AsBytes + fmt::Display> fmt::Display for FastaFields<T> {
    /// Formats the header and sequence as stored, adding a `\n` after each.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, ">{}\n{}", self.header, self.seq)
    }
}

#[cfg(test)]
mod tests {
    use super::FastaFields;
    use crate::error::{FastaError, FormatError};

    #[test]
    fn display_appends_a_newline_after_each_supplied_field() {
        let fields = FastaFields::new("r\r", "AC\n");
        assert_eq!(fields.to_string(), ">r\r\nAC\n\n");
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

    #[test]
    fn encode_into_buf_appends_wrapped_sequence_lines_with_lf_endings() {
        let fields = FastaFields::new("r", "AC\r\nGT");
        let mut buf = bytes::BytesMut::from(b"prefix\n".as_slice());
        fields.encode_into_buf(&mut buf);
        assert_eq!(&buf[..], b"prefix\n>r\nAC\nGT\n");
    }
}
