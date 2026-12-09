use std::borrow::Cow;
use std::io::{self, Write};
use std::ops::Deref;

use bytes::{BufMut, Bytes, BytesMut};
use memchr::memchr;
use stringbytes::{AsBytes, AsStr, FromUtf8Error, IntoCow, Utf8Error};

mod from;

use super::{encode, FastaFields, FastaParts, FastaSequence};
use crate::error::FastaError;
use crate::utils::{check, header};

/// A complete FASTA record stored in a single buffer.
///
/// Entries produced by [`FastaReader`](crate::FastaReader) preserve the raw input bytes,
/// including the leading `>`, header spacing, sequence line wrapping, and line endings.
///
/// Use [`Self::seq_lines`] to iterate over sequence lines without line endings, or
/// [`Self::fields`] / [`Self::parts`] to view the record as editable fields.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastaEntry<T> {
    buf: T,
    layout: RecordLayout,
}

/// Byte offsets of a record's header and sequence within its raw buffer (including the leading `>`).
///
/// For example, in `b">read\r\nAC\n"`, `header_end` is `5` and `sequence_start` is `7`.
/// In an unterminated header at EOF such as `b">read"`, both offsets equal `5`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordLayout {
    /// Exclusive end offset of the header text, just before its line ending.
    pub header_end: usize,
    /// Start offset of the sequence body. Equals `header_end` when the header ends at EOF.
    pub sequence_start: usize,
}

impl<T> FastaEntry<T> {
    /// Borrows the underlying buffer while keeping the record's layout.
    #[inline]
    pub fn as_ref(&self) -> FastaEntry<&T> {
        FastaEntry {
            buf: &self.buf,
            layout: self.layout.clone(),
        }
    }

    /// Converts the buffer to copy-on-write storage while keeping the record's layout.
    ///
    /// Slices stay borrowed, and owned `Vec<u8>` or `String` buffers keep their allocation.
    ///
    /// ```
    /// use std::borrow::Cow;
    /// use biorill_fasta::FastaReader;
    ///
    /// let mut reader = FastaReader::new(b">r\r\nAC".as_slice());
    /// let entry = reader.owned_entry()?.unwrap();
    /// let original = entry.seq().as_ptr();
    /// let borrowed = entry.as_ref().into_cow_entry();
    /// assert_eq!(borrowed.seq().as_ptr(), original);
    /// assert!(matches!(borrowed.into_parts().0, Cow::Borrowed(_)));
    ///
    /// let entry = entry.into_cow_entry();
    /// assert_eq!(entry.seq().as_ptr(), original);
    /// assert!(matches!(entry.into_parts().0, Cow::Owned(_)));
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    #[inline]
    pub fn into_cow_entry<'a>(self) -> FastaEntry<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        FastaEntry {
            buf: self.buf.into_cow(),
            layout: self.layout,
        }
    }

    /// Consumes the entry and returns its raw buffer and [`RecordLayout`].
    ///
    /// ```
    /// use biorill_fasta::{FastaReader, RecordLayout};
    ///
    /// let mut reader = FastaReader::new(b">read\r\nAC\n".as_slice());
    /// let (bytes, layout) = reader.borrowed_entry()?.unwrap().into_parts();
    /// assert_eq!(layout, RecordLayout { header_end: 5, sequence_start: 7 });
    /// assert_eq!(&bytes[1..layout.header_end], b"read");
    /// assert_eq!(&bytes[layout.sequence_start..], b"AC\n");
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    #[inline]
    pub fn into_parts(self) -> (T, RecordLayout) {
        (self.buf, self.layout)
    }

    /// Wraps a parsed buffer and its layout in a `FastaEntry`.
    ///
    /// # Safety
    /// `buf` must hold a complete parsed FASTA record starting with `b'>'`, with
    /// `1 <= layout.header_end <= layout.sequence_start <= buf.len()`.
    /// `layout.header_end..layout.sequence_start` must be the header's line ending
    /// (empty for an unterminated header at EOF, where both offsets equal `buf.len()`).
    #[inline]
    pub(in crate::domain) unsafe fn from_parsed(buf: T, layout: RecordLayout) -> Self {
        Self { buf, layout }
    }
}

impl<T: AsBytes> FastaEntry<T> {
    /// Borrows the buffer through one level of dereference.
    #[inline]
    pub fn as_deref(&self) -> FastaEntry<&T::Target>
    where
        T: Deref,
    {
        FastaEntry {
            buf: self.buf.deref(),
            layout: self.layout.clone(),
        }
    }

    /// Borrows the header without the leading `>` or line ending.
    #[inline]
    pub fn header(&self) -> &[u8] {
        // SAFETY: `FastaEntry::from_parsed` guarantees `buf` starts with `b'>'`
        // and `1 <= self.layout.header_end <= buf.len()`.
        unsafe { self.buf.as_bytes().get_unchecked(1..self.layout.header_end) }
    }

    /// Splits the header at the first ASCII space into `(seqid, description)`.
    #[inline]
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header())
    }

    /// Borrows the sequence ID (the header text before the first ASCII space).
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        header::components(self.header()).0
    }

    /// Borrows the description (the header text after the first ASCII space), or an empty slice if absent.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        header::components(self.header()).1
    }

    /// Borrows the sequence body, including its line endings.
    #[inline]
    pub fn seq(&self) -> &[u8] {
        // SAFETY: `FastaEntry::from_parsed` guarantees `self.layout.sequence_start <= buf.len()`
        // (equal when the record has no sequence body).
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.layout.sequence_start..)
        }
    }

    /// Returns an iterator over the sequence lines without their LF or CRLF endings.
    #[inline]
    pub fn seq_lines(&self) -> FastaSequence<'_> {
        FastaSequence::new(self.seq())
    }

    /// Validates the FASTA format, then checks that the sequence contains only IUPAC nucleotides.
    ///
    /// Use [`Self::check_format`] alone for protein sequences.
    ///
    /// # Errors
    /// Returns [`FastaError::Format`] on a format violation or [`FastaError::Sequence`]
    /// on an invalid nucleotide byte.
    pub fn check(&self) -> Result<(), FastaError> {
        self.check_format()?;
        self.check_sequence()
    }

    /// Checks the header and sequence body for a stray trailing `\r`.
    ///
    /// LF and CRLF line endings are accepted. Use [`Self::check_sequence`] to
    /// validate the nucleotide alphabet.
    pub fn check_format(&self) -> Result<(), FastaError> {
        self.check_header()?;
        self.check_seq()
    }

    /// Rejects a trailing `\r` in the header text (e.g. `b">r\r\r\n"` or `b">r\r"` at EOF).
    #[inline]
    pub fn check_header(&self) -> Result<(), FastaError> {
        check::check_trailing_cr("header", self.header()).map_err(FastaError::from)
    }

    /// Rejects a bare trailing `\r` at the end of the sequence body (e.g. `b"AC\r"` at EOF).
    #[inline]
    pub fn check_seq(&self) -> Result<(), FastaError> {
        check::check_trailing_cr("seq", self.seq()).map_err(FastaError::from)
    }

    /// Checks that every sequence line contains only IUPAC nucleotide bytes, ignoring ASCII case.
    ///
    /// # Errors
    /// Returns [`FastaError::Sequence`] with the first invalid byte and its zero-based
    /// offset in [`Self::seq`].
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        check::check_sequence(self.seq())
    }

    /// Borrows the complete record as a slice-backed record.
    #[inline]
    pub fn as_byte_slice_entry(&self) -> FastaEntry<&[u8]> {
        FastaEntry {
            buf: self.buf.as_bytes(),
            layout: self.layout.clone(),
        }
    }

    /// Converts the complete buffer to a vector, reusing storage where possible.
    pub fn into_byte_vec_entry(self) -> FastaEntry<Vec<u8>> {
        FastaEntry {
            buf: self.buf.into_bytes(),
            layout: self.layout,
        }
    }

    /// Converts the record buffer to a boxed slice. The buffer may be copied or shrunk to fit.
    pub fn into_boxed_slice_entry(self) -> FastaEntry<Box<[u8]>> {
        FastaEntry {
            buf: self.buf.into_bytes().into_boxed_slice(),
            layout: self.layout,
        }
    }

    /// Converts the complete buffer to shared bytes. Storage reuse follows [`AsBytes::into_bytes`].
    pub fn into_bytes_entry(self) -> FastaEntry<Bytes> {
        FastaEntry {
            buf: Bytes::from(self.buf.into_bytes()),
            layout: self.layout,
        }
    }

    /// Converts the complete buffer to mutable bytes. Storage reuse follows [`AsBytes::into_bytes`].
    pub fn into_bytes_mut_entry(self) -> FastaEntry<BytesMut> {
        FastaEntry {
            buf: BytesMut::from(Bytes::from(self.buf.into_bytes())),
            layout: self.layout,
        }
    }

    /// Borrows the record buffer as UTF-8 text, validating UTF-8 if needed.
    ///
    /// # Errors
    /// Returns [`Utf8Error`] if the record buffer is not valid UTF-8.
    pub fn try_str_entry(&self) -> Result<FastaEntry<&str>, Utf8Error> {
        Ok(FastaEntry {
            buf: self.buf.try_borrow_str()?,
            layout: self.layout.clone(),
        })
    }

    /// Converts the record buffer into a `String`, validating UTF-8 if needed.
    ///
    /// # Errors
    /// Returns [`FromUtf8Error`] containing the original buffer if it is not valid UTF-8.
    pub fn try_into_string_entry(self) -> Result<FastaEntry<String>, FromUtf8Error<T>> {
        Ok(FastaEntry {
            buf: self.buf.try_into_string()?,
            layout: self.layout,
        })
    }

    /// Writes the record with LF (`\n`) endings after the header and each sequence line,
    /// preserving empty lines.
    ///
    /// # Errors
    /// Returns the writer's error if writing fails. A prefix may already have been written.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        // Fast path: write the raw buffer directly if it is already LF-normalized.
        if let Some(record) = self.lf_terminated_bytes() {
            return writer.write_all(record);
        }
        encode::write(self.header(), b"", self.seq_lines(), writer)
    }

    /// Appends the LF-normalized FASTA record to `buf`.
    ///
    /// # Panics
    /// Panics if `buf` runs out of space. A prefix may already have been written.
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        // Fast path: copy the raw buffer directly when it is already LF-normalized and fits.
        if let Some(record) = self.lf_terminated_bytes() {
            // Fall back to field-by-field encoding if a fixed-capacity buffer cannot fit the
            // whole record, so complete lines that fit are written before panicking.
            if buf.remaining_mut() >= record.len() {
                buf.put_slice(record);
                return;
            }
        }
        encode::encode_into_buf(self.header(), b"", self.seq_lines(), buf)
    }

    /// Appends the LF-normalized FASTA record (same output as [`Self::write`]) to `buf`.
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        // Fast path: append the raw buffer directly if it is already LF-normalized.
        if let Some(record) = self.lf_terminated_bytes() {
            buf.extend_from_slice(record);
        } else {
            encode::encode_into_vec(self.header(), b"", self.seq_lines(), buf);
        }
    }

    #[inline]
    fn lf_terminated_bytes(&self) -> Option<&[u8]> {
        let bytes = self.buf.as_bytes();
        // Fast path: the raw buffer can be written verbatim when:
        // 1. the header ended with a single '\n' (`sequence_start - header_end == 1`, not `\r\n` or EOF),
        // 2. the whole record ends with '\n' (so no final line needs a '\n' appended, including `b">r\n"`), and
        // 3. the sequence contains no '\r' (so no `\r\n` normalization is needed).
        (self.layout.sequence_start - self.layout.header_end == 1
            && bytes.ends_with(b"\n")
            && memchr(b'\r', self.seq()).is_none())
        .then_some(bytes)
    }

    /// Borrows the header and raw sequence body as [`FastaFields`].
    ///
    /// No validation is performed, so the returned view can fail [`FastaFields::check_format`]
    /// even before editing (for example if the sequence ends with a bare `\r`).
    ///
    /// ```
    /// use biorill_fasta::FastaReader;
    ///
    /// let mut reader = FastaReader::new(b">r\nAC\r".as_slice());
    /// let record = reader.borrowed_entry()?.unwrap();
    /// let fields = record.fields();
    /// assert_eq!(fields.seq, b"AC\r");
    /// assert!(fields.check_format().is_err());
    /// assert!(record.parts().check_format().is_err());
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    #[inline]
    pub fn fields(&self) -> FastaFields<&[u8]> {
        FastaFields::new(self.header(), self.seq())
    }

    /// Borrows the sequence ID, description, and raw sequence body as [`FastaParts`].
    ///
    /// No validation is performed; call [`FastaParts::check_format`] to validate the
    /// split header and sequence.
    #[inline]
    pub fn parts(&self) -> FastaParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastaParts::new(seqid, description, self.seq())
    }
}

impl<T: AsStr> FastaEntry<T> {
    /// Borrows the complete record as UTF-8 text without copying or scanning it.
    #[inline]
    pub fn as_str_entry(&self) -> FastaEntry<&str> {
        FastaEntry {
            buf: self.buf.as_str(),
            layout: self.layout.clone(),
        }
    }

    /// Converts the buffer to a string without checking UTF-8 again.
    /// Borrowed text is copied and owned strings keep their allocations.
    #[inline]
    pub fn into_string_entry(self) -> FastaEntry<String> {
        FastaEntry {
            buf: self.buf.into_string(),
            layout: self.layout,
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::error::{FastaError, FormatError};
    use crate::FastaReader;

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
            let (buf, layout) = reader.borrowed_entry().unwrap().unwrap().into_parts();
            assert_eq!(buf, input);
            assert_eq!((layout.header_end, layout.sequence_start), expected);
        }
    }

    #[test]
    fn writing_normalizes_line_endings_and_preserves_wrapping() {
        let mut reader = FastaReader::new(b">r  note\r\nAC\r\n\nGU".as_slice());
        let record = reader.borrowed_entry().unwrap().unwrap();
        let mut output = b"prefix\n".to_vec();
        record.encode_into_vec(&mut output);
        assert_eq!(output, b"prefix\n>r  note\nAC\n\nGU\n");
    }

    #[test]
    fn encode_into_buf_keeps_the_header_when_a_fixed_buffer_fills() {
        let mut reader = FastaReader::new(b">r\nAC\n".as_slice());
        let record = reader.borrowed_entry().unwrap().unwrap();
        let mut out = [0; 3];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            record.encode_into_buf(&mut out.as_mut_slice());
        }));
        assert!(result.is_err());
        assert_eq!(&out, b">r\n");
    }

    #[test]
    fn nucleotide_error_offset_includes_crlf_and_blank_lines() {
        let mut reader = FastaReader::new(b">r\nAC\r\n\nG*\n".as_slice());
        let record = reader.borrowed_entry().unwrap().unwrap();
        let Err(FastaError::Sequence { index, byte }) = record.check_sequence() else {
            panic!("expected an invalid nucleotide");
        };
        assert_eq!((index, byte), (6, b'*'));
        assert_eq!(record.seq()[index], byte);
    }

    #[test]
    fn check_format_reports_a_bare_carriage_return_at_sequence_eof() {
        let mut reader = FastaReader::new(b">r\nAC\r".as_slice());
        let record = reader.borrowed_entry().unwrap().unwrap();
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
        let record = source.borrowed_entry().unwrap().unwrap();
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
