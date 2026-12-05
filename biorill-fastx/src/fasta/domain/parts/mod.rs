use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::StringBytes;

mod from_record;

use super::{display_sequence, write_header, write_lines, FastaSequence};
use crate::error::{FastaError, FieldFromUtf8Error, FieldUtf8Error, FormatError};
use crate::utils::validation;

/// An editable FASTA sequence ID, description and sequence.
/// Writing adds one space before a nonempty description. Use
/// [`crate::fasta::FastaField`] to preserve the full title verbatim.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FastaParts<T> {
    /// Sequence ID without the leading marker.
    pub seqid: T,
    /// Description after the first space.
    pub description: T,
    /// Sequence contents, optionally wrapped with LF or CRLF.
    pub sequence: T,
}

impl<T> FastaParts<T> {
    /// Takes the sequence ID, description and sequence as supplied.
    pub fn new(seqid: T, description: T, sequence: T) -> Self {
        Self {
            seqid,
            description,
            sequence,
        }
    }

    /// Replaces the sequence ID.
    pub fn set_seqid(&mut self, seqid: T) {
        self.seqid = seqid;
    }

    /// Replaces the description. An empty value omits the separator on output.
    pub fn set_desc(&mut self, description: T) {
        self.description = description;
    }

    /// Replaces the sequence.
    #[inline]
    pub fn set_sequence(&mut self, sequence: T) {
        self.sequence = sequence;
    }

    /// Borrows all three fields.
    pub fn as_ref(&self) -> FastaParts<&T> {
        FastaParts::new(&self.seqid, &self.description, &self.sequence)
    }

    /// Borrows each field through one level of dereference.
    pub fn as_deref(&self) -> FastaParts<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    #[inline]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastaParts<U> {
        FastaParts {
            sequence: map(self.sequence),
            seqid: map(self.seqid),
            description: map(self.description),
        }
    }
}

impl<T: StringBytes> FastaParts<T> {
    /// Returns an iterator over the sequence lines.
    #[inline]
    pub fn sequence(&self) -> FastaSequence<'_> {
        FastaSequence::new(self.sequence.as_bytes())
    }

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

    /// Checks the ID and description, then the structure and ending of the sequence field.
    pub fn check_format(&self) -> Result<(), FastaError> {
        self.check_seqid()?;
        self.check_desc()?;
        self.check_sequence_format().map_err(FastaError::from)
    }

    /// Rejects a space or line feed in the sequence ID. An ID with no description
    /// also ends the header, so it cannot end in a carriage return.
    pub fn check_seqid(&self) -> Result<(), FormatError> {
        validation::check_seqid(self.seqid(), self.desc())
    }

    /// Rejects a line feed or trailing carriage return in the description.
    pub fn check_desc(&self) -> Result<(), FormatError> {
        validation::check_single_line("description", self.desc())
    }

    /// Rejects a line starting with `>` or a sequence field ending in `\r`.
    /// LF and CRLF line endings are accepted.
    pub fn check_sequence_format(&self) -> Result<(), FormatError> {
        validation::check_fasta_sequence_format(self.sequence.as_bytes())
    }

    /// Checks all sequence lines for IUPAC nucleotide symbols, ignoring ASCII case.
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        validation::check_fasta_sequence(self.sequence.as_bytes())
    }

    /// Borrows all three fields as byte slices without copying.
    #[inline]
    pub fn as_slice_parts(&self) -> FastaParts<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts each field to a vector, reusing storage where
    /// [`StringBytes::into_bytes`] allows it.
    #[inline]
    pub fn into_vec_parts(self) -> FastaParts<Vec<u8>> {
        self.map_fields(StringBytes::into_bytes)
    }

    /// Converts each field to a boxed byte slice. Fields may be copied or
    /// shrunk to fit their length.
    #[inline]
    pub fn into_boxed_parts(self) -> FastaParts<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts each field to [`Bytes`]. Storage reuse follows [`StringBytes::into_bytes`].
    /// For [`BytesMut`] fields, [`FastaParts::freeze`] avoids copying.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_parts(self) -> FastaParts<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts each field to [`BytesMut`]. Storage reuse follows [`StringBytes::into_bytes`].
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_mut_parts(self) -> FastaParts<BytesMut> {
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows the fields as UTF-8 text, checking UTF-8 where needed without copying.
    /// Returns the name and byte offset of the first invalid field in record order.
    pub fn try_str_parts(&self) -> Result<FastaParts<&str>, FieldUtf8Error> {
        self.as_ref().try_map_fields(|field, value| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        })
    }

    /// Converts each field to a string, reusing storage where
    /// [`StringBytes::try_into_string`] allows it. On failure, the error retains
    /// the first invalid field's name and original storage.
    pub fn try_into_string_parts(self) -> Result<FastaParts<String>, FieldFromUtf8Error<T>> {
        self.try_map_fields(|field, value| {
            value
                .try_into_string()
                .map_err(|source| FieldFromUtf8Error { field, source })
        })
    }

    fn try_map_fields<U, E>(
        self,
        map: impl Fn(&'static str, T) -> Result<U, E>,
    ) -> Result<FastaParts<U>, E> {
        Ok(FastaParts {
            seqid: map("seqid", self.seqid)?,
            description: map("description", self.description)?,
            sequence: map("sequence", self.sequence)?,
        })
    }

    /// Writes the supplied fields with one space before a nonempty description.
    /// Preserves sequence wrapping and normalizes line endings. Use
    /// [`Self::check_format`] to validate the supplied fields before writing.
    pub fn write(&self, mut writer: impl Write) -> io::Result<()> {
        write_header(
            &mut writer,
            self.seqid.as_bytes(),
            self.description.as_bytes(),
        )?;
        write_lines(&mut writer, self.sequence.as_bytes())
    }

    /// Appends the FASTA output of [`Self::write`] to the vector.
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        self.write(buf).expect("writing to a Vec cannot fail");
    }
    /// Appends the same FASTA output as [`Self::write`] to a byte buffer.
    ///
    /// # Panics
    /// Panics if the buffer cannot hold the output. A prefix may already be written.
    #[cfg(feature = "bytes")]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        self.write(buf.writer())
            .expect("insufficient FASTA output capacity");
    }
}

impl<'a, T: StringBytes> From<&'a FastaParts<T>> for FastaParts<&'a [u8]> {
    fn from(parts: &'a FastaParts<T>) -> Self {
        parts.as_slice_parts()
    }
}

#[cfg(feature = "bytes")]
impl FastaParts<BytesMut> {
    /// Freezes all three buffers without copying their contents.
    #[inline]
    pub fn freeze(self) -> FastaParts<Bytes> {
        self.map_fields(BytesMut::freeze)
    }
}

#[cfg(feature = "bytes")]
impl From<FastaParts<BytesMut>> for FastaParts<Bytes> {
    fn from(parts: FastaParts<BytesMut>) -> Self {
        parts.freeze()
    }
}

impl<T: StringBytes + fmt::Display> fmt::Display for FastaParts<T> {
    /// Formats the fields as FASTA, retaining the supplied sequence line endings.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, ">{}", self.seqid)?;
        let last = if self.desc().is_empty() {
            self.seqid()
        } else {
            write!(f, " {}", self.description)?;
            self.desc()
        };
        display_sequence(f, last, &self.sequence)
    }
}

#[cfg(test)]
mod tests {
    use super::FastaParts;
    use crate::error::{FastaError, FormatError};

    #[test]
    fn check_format_reports_the_component_that_ends_the_header() {
        let mut parts = FastaParts::new("r\r", "", "AC");
        assert!(matches!(
            parts.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "seqid",
                index: 1
            }))
        ));
        parts.set_desc("note");
        parts.check_format().unwrap();
        parts.set_desc("note\r");
        assert!(matches!(
            parts.check_format(),
            Err(FastaError::Format(FormatError::TrailingCarriageReturn {
                field: "description",
                index: 4
            }))
        ));
    }

    #[test]
    fn string_conversion_returns_the_original_invalid_description() {
        let description = vec![b'd', 255];
        let pointer = description.as_ptr();
        let parts = FastaParts::new(b"r".to_vec(), description, b"AC\nGU".to_vec());
        let error = parts.try_into_string_parts().unwrap_err();
        assert_eq!(error.field, "description");
        assert_eq!(error.source.utf8_error().valid_up_to(), 1);
        let description = error.source.into_inner();
        assert_eq!(description.as_ptr(), pointer);
    }
}
