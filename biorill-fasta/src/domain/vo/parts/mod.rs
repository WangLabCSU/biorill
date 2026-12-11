use std::borrow::Cow;
use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::{AsBytes, AsStr, IntoCow};

mod from;
mod from_entry;
mod from_fields;

use super::{encode, FastaSequence};
use crate::error::{FastaError, FieldFromUtf8Error, FieldUtf8Error};
use crate::utils::check;

/// An editable FASTA record split into sequence ID, description, and sequence.
///
/// Writing inserts a single ASCII space before a nonempty description.
/// Use [`crate::FastaFields`] instead if you need to preserve the exact header spacing.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FastaParts<T> {
    /// Sequence ID (without the leading `>`).
    pub seqid: T,
    /// Description after the first ASCII space, or empty if absent.
    pub description: T,
    /// Sequence body as stored, optionally wrapped with LF or CRLF.
    pub seq: T,
}

impl<T> FastaParts<T> {
    /// Creates a `FastaParts` from a sequence ID, description, and sequence without validating them.
    #[inline]
    pub fn new(seqid: T, description: T, seq: T) -> Self {
        Self {
            seqid,
            description,
            seq,
        }
    }

    /// Borrows all three fields.
    #[inline]
    pub fn as_ref(&self) -> FastaParts<&T> {
        FastaParts::new(&self.seqid, &self.description, &self.seq)
    }

    /// Borrows each field through one level of dereference.
    #[inline]
    pub fn as_deref(&self) -> FastaParts<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    /// Converts each field to copy-on-write storage. Slices stay borrowed, and
    /// owned vectors and strings keep their allocations.
    #[inline]
    pub fn into_cow_parts<'a>(self) -> FastaParts<Cow<'a, T::Borrowed>>
    where
        T: IntoCow + 'a,
    {
        self.map_fields(IntoCow::into_cow)
    }

    #[inline]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastaParts<U> {
        FastaParts {
            seq: map(self.seq),
            seqid: map(self.seqid),
            description: map(self.description),
        }
    }
}

impl<T: AsBytes> FastaParts<T> {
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

    /// Checks `seqid`, `description`, and `seq` for structural FASTA format errors.
    pub fn check_format(&self) -> Result<(), FastaError> {
        self.check_seqid()?;
        self.check_desc()?;
        self.check_seq()
    }

    /// Rejects an ASCII space or line feed (`\n`) in `seqid`.
    ///
    /// When `description` is empty, `seqid` ends the header line, so a trailing `\r` is also rejected.
    pub fn check_seqid(&self) -> Result<(), FastaError> {
        check::check_seqid(self.seqid.as_bytes(), self.description.as_bytes())
            .map_err(FastaError::from)
    }

    /// Rejects a line feed (`\n`) or trailing carriage return (`\r`) in `description`.
    pub fn check_desc(&self) -> Result<(), FastaError> {
        check::check_single_line("description", self.description.as_bytes())
            .map_err(FastaError::from)
    }

    /// Rejects any sequence line starting with `>` or a sequence ending in a bare `\r`.
    ///
    /// LF and CRLF line endings are accepted.
    pub fn check_seq(&self) -> Result<(), FastaError> {
        check::check_seq(self.seq.as_bytes()).map_err(FastaError::from)
    }

    /// Checks that every sequence line contains only IUPAC nucleotide bytes, ignoring ASCII case.
    pub fn check_sequence(&self) -> Result<(), FastaError> {
        check::check_sequence(self.seq.as_bytes())
    }

    /// Borrows all three fields as byte slices without copying.
    #[inline]
    pub fn as_byte_slice_parts(&self) -> FastaParts<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts each field to a vector, reusing storage where
    /// [`AsBytes::into_bytes`] allows it.
    #[inline]
    pub fn into_byte_vec_parts(self) -> FastaParts<Vec<u8>> {
        self.map_fields(AsBytes::into_bytes)
    }

    /// Converts each field to a boxed byte slice. Fields may be copied or
    /// shrunk to fit their length.
    #[inline]
    pub fn into_boxed_slice_parts(self) -> FastaParts<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts each field to [`Bytes`]. Storage reuse follows [`AsBytes::into_bytes`].
    /// Use [`From`] to convert `FastaParts<BytesMut>` without copying.
    #[inline]
    pub fn into_bytes_parts(self) -> FastaParts<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts each field to [`BytesMut`]. Storage reuse follows [`AsBytes::into_bytes`].
    #[inline]
    pub fn into_bytes_mut_parts(self) -> FastaParts<BytesMut> {
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows the fields as UTF-8 text, checking UTF-8 where needed without copying.
    ///
    /// # Errors
    /// [`FieldUtf8Error`] identifies the first invalid field in record order
    /// and the byte offset of the invalid UTF-8 within that field.
    pub fn try_str_parts(&self) -> Result<FastaParts<&str>, FieldUtf8Error> {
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
    /// invalid field (checking `seqid`, `description`, then `seq`).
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
            seq: map("seq", self.seq)?,
        })
    }

    /// Writes the record with one space before a nonempty description and LF (`\n`)
    /// after the header and each sequence line.
    ///
    /// Call [`Self::check_format`] first if the fields may contain invalid bytes.
    ///
    /// # Errors
    /// Returns the writer's error if writing fails. A prefix may already have been written.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        encode::write(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.seq.as_bytes(),
            writer,
        )
    }

    /// Appends the LF-normalized FASTA record (same output as [`Self::write`]) to `buf`.
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        encode::encode_into_vec(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.seq.as_bytes(),
            buf,
        )
    }

    /// Appends the LF-normalized FASTA record (same output as [`Self::write`]) to `buf`.
    ///
    /// # Panics
    /// Panics if `buf` runs out of space. A prefix may already have been written.
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        encode::encode_into_buf(
            self.seqid.as_bytes(),
            self.description.as_bytes(),
            self.seq.as_bytes(),
            buf,
        )
    }
}

impl<T: AsStr> FastaParts<T> {
    /// Borrows each field as UTF-8 text without copying or scanning it.
    #[inline]
    pub fn as_str_parts(&self) -> FastaParts<&str> {
        self.as_ref().map_fields(AsStr::as_str)
    }

    /// Converts each field to a string without checking UTF-8 again.
    /// Borrowed text is copied and owned strings keep their allocations.
    #[inline]
    pub fn into_string_parts(self) -> FastaParts<String> {
        self.map_fields(AsStr::into_string)
    }
}

impl<T: AsBytes + fmt::Display> fmt::Display for FastaParts<T> {
    /// Formats the header and sequence on separate lines, inserting a space before a nonempty description and adding a trailing `\n`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, ">{}", self.seqid)?;
        if !self.description.as_bytes().is_empty() {
            write!(f, " {}", self.description)?;
        }
        writeln!(f, "\n{}", self.seq)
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
        parts.description = "note";
        parts.check_format().unwrap();
        parts.description = "note\r";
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
