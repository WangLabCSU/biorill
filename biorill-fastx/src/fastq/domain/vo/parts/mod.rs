use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::StringBytes;

mod from_record;

use super::encode;
use crate::error::{FastqError, FieldFromUtf8Error, FieldUtf8Error};
use crate::utils::check;

/// FASTQ fields with a separate sequence ID and description.
/// Use [`crate::fastq::FastqField::as_parts`] to split a complete header without copying.
/// A title of `"read "` has an empty description and is written as `"read"`.
/// Keep the full field when the original spacing matters. Use
/// [`Self::as_slice_parts`] or [`Self::try_str_parts`] to borrow all five fields.
/// [`crate::fastq::FastqField::from_parts`] joins the ID and description back into a header.
///
/// ```
/// use biorill_fastx::fastq::FastqField;
///
/// let field = FastqField::new("old  note", "AC", "", "!!");
/// let mut parts = field.as_parts();
/// parts.set_seqid(b"new");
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
    pub sequence: T,
    /// Content after the separator's leading `+`.
    pub separator: T,
    /// Quality scores.
    pub quality: T,
}

impl<T> FastqParts<T> {
    /// Takes the five fields as supplied.
    pub fn new(seqid: T, description: T, sequence: T, separator: T, quality: T) -> Self {
        Self {
            seqid,
            description,
            sequence,
            separator,
            quality,
        }
    }

    /// Borrows the sequence.
    #[inline]
    pub fn sequence(&self) -> &T {
        &self.sequence
    }

    /// Borrows the content after the separator marker.
    #[inline]
    pub fn separator(&self) -> &T {
        &self.separator
    }

    /// Borrows the quality scores.
    #[inline]
    pub fn quality(&self) -> &T {
        &self.quality
    }

    /// Replaces the sequence ID.
    pub fn set_seqid(&mut self, seqid: T) {
        self.seqid = seqid;
    }

    /// Replaces the description. An empty description omits the separating space on output.
    pub fn set_desc(&mut self, description: T) {
        self.description = description;
    }

    /// Replaces the sequence.
    #[inline]
    pub fn set_sequence(&mut self, sequence: T) {
        self.sequence = sequence;
    }

    /// Replaces the content after the separator marker.
    #[inline]
    pub fn set_separator(&mut self, separator: T) {
        self.separator = separator;
    }

    /// Replaces the quality scores.
    #[inline]
    pub fn set_quality(&mut self, quality: T) {
        self.quality = quality;
    }

    /// Borrows all five fields.
    pub fn as_ref(&self) -> FastqParts<&T> {
        FastqParts::new(
            &self.seqid,
            &self.description,
            &self.sequence,
            &self.separator,
            &self.quality,
        )
    }

    /// Borrows each field through one level of dereference.
    pub fn as_deref(&self) -> FastqParts<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    #[inline]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastqParts<U> {
        FastqParts {
            sequence: map(self.sequence),
            quality: map(self.quality),
            seqid: map(self.seqid),
            description: map(self.description),
            separator: map(self.separator),
        }
    }
}

impl<T: StringBytes> FastqParts<T> {
    /// Borrows the sequence ID as bytes.
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        self.seqid.as_bytes()
    }

    /// Borrows the description as bytes.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        self.description.as_bytes()
    }

    /// Checks that the sequence ID contains no spaces and no field contains `\n`.
    /// The header, sequence, separator, and quality must each end without `\r`,
    /// and sequence and quality must have equal byte lengths.
    pub fn check_format(&self) -> Result<(), FastqError> {
        self.check_seqid()?;
        self.check_desc()?;
        self.check_sequence_format()?;
        self.check_separator()?;
        self.check_quality_format()?;
        self.check_equal_seq_and_qual()
    }

    /// Rejects a space or line feed in the sequence ID. When the description is
    /// empty, also rejects a trailing carriage return because the ID ends the header.
    pub fn check_seqid(&self) -> Result<(), FastqError> {
        check::check_seqid(self.seqid(), self.desc()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the description.
    pub fn check_desc(&self) -> Result<(), FastqError> {
        check::check_single_line("description", self.desc()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the sequence.
    pub fn check_sequence_format(&self) -> Result<(), FastqError> {
        check::check_single_line("sequence", self.sequence.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return after the separator marker.
    pub fn check_separator(&self) -> Result<(), FastqError> {
        check::check_single_line("separator", self.separator.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the quality scores.
    pub fn check_quality_format(&self) -> Result<(), FastqError> {
        check::check_single_line("quality", self.quality.as_bytes()).map_err(FastqError::from)
    }

    /// Checks that the sequence and quality have the same byte length.
    /// A mismatch reports both lengths.
    pub fn check_equal_seq_and_qual(&self) -> Result<(), FastqError> {
        check::check_equal_seq_and_qual(
            self.sequence.as_bytes().len(),
            self.quality.as_bytes().len(),
        )
        .map_err(FastqError::from)
    }

    /// Checks the sequence for IUPAC nucleotide symbols.
    pub fn check_sequence(&self) -> Result<(), FastqError> {
        check::check_fastq_sequence(self.sequence.as_bytes())
    }

    /// Checks the quality scores for printable Phred+33 bytes.
    pub fn check_quality(&self) -> Result<(), FastqError> {
        check::check_quality(self.quality.as_bytes())
    }

    /// Borrows all five fields as byte slices without copying.
    #[inline]
    pub fn as_slice_parts(&self) -> FastqParts<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts each field to a vector, reusing storage where
    /// [`StringBytes::into_bytes`] allows it.
    #[inline]
    pub fn into_vec_parts(self) -> FastqParts<Vec<u8>> {
        self.map_fields(StringBytes::into_bytes)
    }

    /// Converts each field to a boxed byte slice. Fields may be copied or
    /// shrunk to fit their length.
    #[inline]
    pub fn into_boxed_parts(self) -> FastqParts<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts each field to [`Bytes`]. Storage reuse follows [`StringBytes::into_bytes`].
    /// For [`BytesMut`] fields, [`FastqParts::freeze`] avoids copying.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_parts(self) -> FastqParts<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts each field to [`BytesMut`]. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_mut_parts(self) -> FastqParts<BytesMut> {
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows the fields as UTF-8 text, checking UTF-8 where needed without copying.
    /// Returns the name and byte offset of the first invalid field in record order.
    pub fn try_str_parts(&self) -> Result<FastqParts<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Converts each field to a string, reusing storage where
    /// [`StringBytes::try_into_string`] allows it. On failure, the error retains
    /// the first invalid field's name and original storage.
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
            sequence: map("sequence", self.sequence)?,
            separator: map("separator", self.separator)?,
            quality: map("quality", self.quality)?,
        })
    }

    /// Writes the fields as supplied, with LF endings and one space before a nonempty description.
    /// To validate the parts before writing, call [`Self::check_format`].
    /// A write error can leave a prefix of the record in the writer.
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        encode::write(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.sequence.as_bytes(),
            self.separator.as_bytes(),
            self.quality.as_bytes(),
            writer,
        )
    }

    /// Appends the record to the vector in the same FASTQ format as [`Self::write`].
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        encode::encode_into_vec(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.sequence.as_bytes(),
            self.separator.as_bytes(),
            self.quality.as_bytes(),
            buf,
        )
    }

    /// Appends the record to the buffer in the same FASTQ format as [`Self::write`].
    ///
    /// # Panics
    /// Panics if the buffer cannot hold the record.
    #[cfg(feature = "bytes")]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        encode::encode_into_buf(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.sequence.as_bytes(),
            self.separator.as_bytes(),
            self.quality.as_bytes(),
            buf,
        )
    }
}

impl<'a, T: StringBytes> From<&'a FastqParts<T>> for FastqParts<&'a [u8]> {
    fn from(parts: &'a FastqParts<T>) -> Self {
        parts.as_slice_parts()
    }
}

#[cfg(feature = "bytes")]
impl FastqParts<BytesMut> {
    /// Freezes all five buffers without copying their contents.
    #[inline]
    pub fn freeze(self) -> FastqParts<Bytes> {
        self.map_fields(BytesMut::freeze)
    }
}

#[cfg(feature = "bytes")]
impl From<FastqParts<BytesMut>> for FastqParts<Bytes> {
    fn from(parts: FastqParts<BytesMut>) -> Self {
        parts.freeze()
    }
}

impl<T: StringBytes + fmt::Display> fmt::Display for FastqParts<T> {
    /// Formats the five fields as FASTQ, with one space before a nonempty description.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "@{}", self.seqid)?;
        if !self.desc().is_empty() {
            write!(formatter, " {}", self.description)?;
        }
        write!(
            formatter,
            "\n{}\n+{}\n{}\n",
            self.sequence, self.separator, self.quality
        )
    }
}

#[cfg(test)]
mod tests {
    use super::FastqParts;
    use crate::error::{FastqError, FormatError};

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
        parts.set_seqid("read1");
        parts.set_desc("a\nb");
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
        parts.set_desc("");
        assert!(matches!(
            parts.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "seqid",
                index: 1
            }))
        ));
        parts.set_desc("note\r");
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
        parts.set_desc(" note");
        assert_eq!(parts.to_string(), "@r  note\nA\n+r\n!\n");
    }
}
