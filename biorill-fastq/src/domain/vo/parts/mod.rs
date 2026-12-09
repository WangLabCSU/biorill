use std::borrow::Cow;
use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::{AsBytes, AsStr, IntoCow};

mod from;
mod from_entry;
mod from_fields;

use super::{encode, Quality, QualityEncoding};
use crate::error::{FastqError, FieldFromUtf8Error, FieldUtf8Error};
use crate::utils::check;

/// A FASTQ record whose header is split into a sequence ID and description.
///
/// Use [`Self::from_fields`] to split a full header, or `FastqParts::from(&fields)`
/// to borrow the split components. When writing, a single ASCII space is inserted
/// before a non-empty description; a header like `"read "` splits into ID `"read"`
/// and an empty description, so it writes back as `"read"`. Use [`crate::FastqFields`]
/// instead if you need to preserve exact trailing header spaces.
///
/// Use [`Self::as_byte_slice_parts`] or [`Self::try_str_parts`] to borrow all five fields.
///
/// ```
/// use biorill_fastq::{FastqFields, FastqParts};
///
/// let fields = FastqFields::new("old  note", "AC", "", "!!");
/// let mut parts = FastqParts::from(&fields);
/// parts.seqid = b"new";
/// assert_eq!(parts.description, b" note");
/// let mut output = Vec::new();
/// parts.encode_into_vec(&mut output);
/// assert_eq!(output, b"@new  note\nAC\n+\n!!\n");
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqParts<T> {
    /// Sequence ID, excluding the leading `@`.
    pub seqid: T,
    /// Description, excluding the space after the sequence ID.
    pub description: T,
    /// Sequence.
    pub seq: T,
    /// Content after the separator's leading `+`.
    pub sep: T,
    /// Encoded quality bytes in sequence order.
    pub qual: T,
}

impl<T> FastqParts<T> {
    /// Creates a `FastqParts` from raw field values without validating them.
    #[inline]
    pub fn new(seqid: T, description: T, seq: T, sep: T, qual: T) -> Self {
        Self {
            seqid,
            description,
            seq,
            sep,
            qual,
        }
    }

    /// Borrows all five fields.
    #[inline]
    pub fn as_ref(&self) -> FastqParts<&T> {
        FastqParts::new(
            &self.seqid,
            &self.description,
            &self.seq,
            &self.sep,
            &self.qual,
        )
    }

    /// Borrows each field through one level of dereference.
    #[inline]
    pub fn as_deref(&self) -> FastqParts<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    /// Converts each field to copy-on-write storage. Slices stay borrowed, and
    /// owned vectors and strings keep their allocations.
    #[inline]
    pub fn into_cow_parts<'a>(self) -> FastqParts<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        self.map_fields(IntoCow::into_cow)
    }

    #[inline]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastqParts<U> {
        FastqParts {
            seq: map(self.seq),
            qual: map(self.qual),
            seqid: map(self.seqid),
            description: map(self.description),
            sep: map(self.sep),
        }
    }
}

impl<T: AsBytes> FastqParts<T> {
    /// Checks the quality bytes against `encoding` and borrows them as [`Quality`].
    /// Returns the first invalid byte and its offset in the quality field.
    #[inline]
    pub fn quality(&self, encoding: QualityEncoding) -> Result<Quality<'_>, FastqError> {
        Quality::new(self.qual.as_bytes(), encoding)
    }

    /// Checks the format, IUPAC sequence, and quality field in that order.
    /// Uses `encoding` for the quality check and returns the first error.
    pub fn check(&self, encoding: QualityEncoding) -> Result<(), FastqError> {
        self.check_format()?;
        self.check_sequence()?;
        self.check_quality(encoding)
    }

    /// Checks that the sequence ID contains no spaces and no field contains `\n`.
    /// The header, sequence, separator, and quality must each end without `\r`,
    /// and sequence and quality must have equal byte lengths.
    pub fn check_format(&self) -> Result<(), FastqError> {
        self.check_seqid()?;
        self.check_desc()?;
        self.check_seq()?;
        self.check_sep()?;
        self.check_qual()?;
        self.check_equal_seq_and_qual()
    }

    /// Rejects a space or line feed in the sequence ID. When the description is
    /// empty, also rejects a trailing carriage return because the ID ends the header.
    pub fn check_seqid(&self) -> Result<(), FastqError> {
        check::check_seqid(self.seqid.as_bytes(), self.description.as_bytes())
            .map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the description.
    pub fn check_desc(&self) -> Result<(), FastqError> {
        check::check_single_line("description", self.description.as_bytes())
            .map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the sequence.
    pub fn check_seq(&self) -> Result<(), FastqError> {
        check::check_single_line("seq", self.seq.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return after the separator marker.
    pub fn check_sep(&self) -> Result<(), FastqError> {
        check::check_single_line("sep", self.sep.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the quality scores.
    pub fn check_qual(&self) -> Result<(), FastqError> {
        check::check_single_line("qual", self.qual.as_bytes()).map_err(FastqError::from)
    }

    /// Checks that the sequence and quality have the same byte length.
    /// A mismatch reports both lengths.
    #[inline]
    pub fn check_equal_seq_and_qual(&self) -> Result<(), FastqError> {
        check::check_equal_seq_and_qual(self.seq.as_bytes().len(), self.qual.as_bytes().len())
            .map_err(FastqError::from)
    }

    /// Checks the sequence for IUPAC nucleotide symbols.
    pub fn check_sequence(&self) -> Result<(), FastqError> {
        check::check_sequence(self.seq.as_bytes())
    }

    /// Checks that quality bytes are in the Phred+33 range `!` through `~` (33–126).
    /// Reports the first invalid byte and its zero-based offset in the quality field.
    #[inline]
    pub fn check_quality_phred33(&self) -> Result<(), FastqError> {
        self.check_quality(QualityEncoding::Phred33)
    }

    /// Checks that quality bytes are in the Phred+64 range `@` through `~` (64–126).
    /// Reports the first invalid byte and its zero-based offset in the quality field.
    #[inline]
    pub fn check_quality_phred64(&self) -> Result<(), FastqError> {
        self.check_quality(QualityEncoding::Phred64)
    }

    /// Checks the quality field against the selected encoding.
    /// Reports the first invalid byte and its zero-based offset in the field.
    #[inline]
    pub fn check_quality(&self, encoding: QualityEncoding) -> Result<(), FastqError> {
        check::check_quality(self.qual.as_bytes(), &encoding)
    }

    /// Borrows all five fields as byte slices without copying.
    #[inline]
    pub fn as_byte_slice_parts(&self) -> FastqParts<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts each field to a vector, reusing storage where
    /// [`AsBytes::into_bytes`] allows it.
    #[inline]
    pub fn into_byte_vec_parts(self) -> FastqParts<Vec<u8>> {
        self.map_fields(AsBytes::into_bytes)
    }

    /// Converts each field to a boxed byte slice. Fields may be copied or
    /// shrunk to fit their length.
    #[inline]
    pub fn into_boxed_slice_parts(self) -> FastqParts<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts each field to [`Bytes`]. Storage reuse follows [`AsBytes::into_bytes`].
    /// Use [`From`] to convert `FastqParts<BytesMut>` without copying.
    #[inline]
    pub fn into_bytes_parts(self) -> FastqParts<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts each field to [`BytesMut`]. Storage reuse follows [`AsBytes::into_bytes`].
    #[inline]
    pub fn into_bytes_mut_parts(self) -> FastqParts<BytesMut> {
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows the fields as UTF-8 text, checking UTF-8 where needed without copying.
    ///
    /// # Errors
    /// [`FieldUtf8Error`] identifies the first invalid field in record order
    /// and the byte offset of the invalid UTF-8 within that field.
    pub fn try_str_parts(&self) -> Result<FastqParts<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Converts each field to a string, reusing storage where possible.
    /// On failure, the error retains the first invalid field's name and original storage.
    pub fn try_into_string_parts(self) -> Result<FastqParts<String>, FieldFromUtf8Error<T>> {
        self.try_map_fields(|field, value| {
            value
                .try_into_string()
                .map_err(|source| FieldFromUtf8Error { field, source })
        })
    }

    fn try_map_fields<U, E>(
        self,
        map: impl Fn(&'static str, T) -> Result<U, E>,
    ) -> Result<FastqParts<U>, E> {
        Ok(FastqParts {
            seqid: map("seqid", self.seqid)?,
            description: map("description", self.description)?,
            seq: map("seq", self.seq)?,
            sep: map("sep", self.sep)?,
            qual: map("qual", self.qual)?,
        })
    }

    /// Writes the fields as supplied, with LF endings and one space before a nonempty description.
    /// To validate the parts before writing, call [`Self::check_format`].
    /// A write error can leave a prefix of the record in the writer.
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        encode::write(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.seq.as_bytes(),
            self.sep.as_bytes(),
            self.qual.as_bytes(),
            writer,
        )
    }

    /// Appends the record to the vector in the same FASTQ format as [`Self::write`].
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        encode::encode_into_vec(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.seq.as_bytes(),
            self.sep.as_bytes(),
            self.qual.as_bytes(),
            buf,
        )
    }

    /// Appends the record to the buffer in the same FASTQ format as [`Self::write`].
    ///
    /// # Panics
    /// Panics if the buffer cannot hold the record.
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        encode::encode_into_buf(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.seq.as_bytes(),
            self.sep.as_bytes(),
            self.qual.as_bytes(),
            buf,
        )
    }
}

impl<T: AsStr> FastqParts<T> {
    /// Borrows each field as UTF-8 text without copying or scanning it.
    #[inline]
    pub fn as_str_parts(&self) -> FastqParts<&str> {
        self.as_ref().map_fields(AsStr::as_str)
    }

    /// Converts each field to a string without checking UTF-8 again.
    /// Borrowed text is copied and owned strings keep their allocations.
    #[inline]
    pub fn into_string_parts(self) -> FastqParts<String> {
        self.map_fields(AsStr::into_string)
    }
}

impl<T: AsBytes + fmt::Display> fmt::Display for FastqParts<T> {
    /// Formats the five fields as FASTQ, with one space before a nonempty description.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "@{}", self.seqid)?;
        if !self.description.as_bytes().is_empty() {
            write!(formatter, " {}", self.description)?;
        }
        write!(formatter, "\n{}\n+{}\n{}\n", self.seq, self.sep, self.qual)
    }
}

#[cfg(test)]
mod tests {
    use super::FastqParts;
    use crate::error::{FastqError, FormatError};

    #[test]
    fn encoding_parts_after_replacing_the_seqid_keeps_the_original_description() {
        let fields =
            crate::FastqFields::new("old  original", "AC", "", "!!").into_byte_vec_fields();
        let mut parts = FastqParts::from_fields(fields);
        parts.seqid = b"new".to_vec();
        let expected = b"@new  original\nAC\n+\n!!\n";
        let mut encoded = Vec::new();
        parts.encode_into_vec(&mut encoded);
        assert_eq!(encoded, expected);
        encoded.clear();
        parts.write(&mut encoded).unwrap();
        assert_eq!(encoded, expected);
        encoded.clear();
        parts.encode_into_buf(&mut encoded);
        assert_eq!(encoded, expected);
    }

    #[test]
    fn check_reports_an_invalid_id_before_invalid_sequence() {
        let parts = FastqParts::new("read 1", "", "X", "", "!");
        assert_eq!(
            parts.check(crate::QualityEncoding::Phred64),
            Err(FastqError::Format(FormatError::UnexpectedSpace {
                field: "seqid",
                index: 4,
            }))
        );
    }

    #[test]
    fn check_format_identifies_the_invalid_header_component() {
        let mut parts = FastqParts::new("read 1", "ok", "A", "", "!");
        assert!(matches!(
            parts.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedSpace {
                field: "seqid",
                index: 4
            }))
        ));
        parts.seqid = "read1";
        parts.description = "a\nb";
        assert!(matches!(
            parts.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "description",
                index: 1
            }))
        ));
    }

    #[test]
    fn check_format_checks_the_end_of_the_assembled_header() {
        let mut parts = FastqParts::new("r\r", "note", "A", "", "!");
        parts.check_format().unwrap();
        parts.description = "";
        assert!(matches!(
            parts.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "seqid",
                index: 1
            }))
        ));
        parts.description = "note\r";
        assert!(matches!(
            parts.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "description",
                index: 4
            }))
        ));
    }

    #[test]
    fn try_into_string_parts_retains_the_invalid_description() {
        let description = vec![b'x', 255];
        let ptr = description.as_ptr();
        let parts = FastqParts::new(b"r".to_vec(), description, vec![], vec![], vec![]);
        let error = parts.try_into_string_parts().unwrap_err();
        assert_eq!(error.field, "description");
        assert_eq!(error.source.utf8_error().valid_up_to(), 1);
        let description = error.source.into_inner();
        assert_eq!(description.as_ptr(), ptr);
    }

    #[test]
    fn display_inserts_a_space_only_for_a_nonempty_description() {
        let mut parts = FastqParts::new("r", "", "A", "r", "!");
        assert_eq!(parts.to_string(), "@r\nA\n+r\n!\n");
        parts.description = " note";
        assert_eq!(parts.to_string(), "@r  note\nA\n+r\n!\n");
    }
}
