use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::StringBytes;

mod from_record;

use super::header::{Header, HeaderParts};
use super::parts::FastqParts;
use crate::domain::error::{FastqError, FieldFromUtf8Error, FieldUtf8Error};
use crate::domain::validation::{
    check_quality, check_quality_line, check_separator, check_sequence, check_sequence_line,
    validate_lengths,
};

/// A FASTQ record with individually editable fields.
///
/// Create a record from [`FastqParts`] with [`Self::try_from`], then use the
/// setters to replace fields. The sequence and quality must have equal byte lengths.
/// Use [`Self::check_sequence`] and [`Self::check_quality`] for optional
/// nucleotide and quality-character checks.
///
/// Readers keep the entire header. Use [`Self::set_header`] to replace it as a whole.
///
/// # Examples
///
/// ```
/// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
///
/// let parts = FastqParts::new(HeaderParts::new("read1"), "AC", "", "12");
/// let mut field = FastqField::try_from(parts)?;
/// field.header_mut().set_desc("UMI:AC")?;
/// field.set_sequence_and_quality("C", "2")?;
/// assert_eq!(field.to_string(), "@read1 UMI:AC\nC\n+\n2\n");
/// # Ok::<(), biorill_fastx::FastqError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqField<T> {
    header: Header<T>,
    sequence: T,
    separator: T,
    quality: T,
}

impl<T> FastqField<T> {
    /// Borrows the header as it is stored, including the original spacing of a full header.
    #[inline]
    pub fn header(&self) -> &Header<T> {
        &self.header
    }

    /// Borrows the header for editing its ID or description in place.
    #[inline]
    pub fn header_mut(&mut self) -> &mut Header<T> {
        &mut self.header
    }

    /// Replaces the entire header, taking ownership without copying or revalidating it.
    #[inline]
    pub fn set_header(&mut self, header: Header<T>) {
        self.header = header;
    }

    /// Returns the sequence.
    #[inline]
    pub fn sequence(&self) -> &T {
        &self.sequence
    }

    /// Returns the content after the separator line's `+`. A bare `+` line has empty content.
    #[inline]
    pub fn separator(&self) -> &T {
        &self.separator
    }

    /// Returns the quality scores, one byte per sequence byte.
    #[inline]
    pub fn quality(&self) -> &T {
        &self.quality
    }

    /// Borrows each field, returning `FastqField<&T>`.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     HeaderParts::from_components(String::from("read1"), String::from("note")),
    ///     String::from("AC"),
    ///     String::from(""),
    ///     String::from("12"),
    /// ))?;
    /// let borrowed: FastqField<&String> = field.as_ref();
    /// assert_eq!(borrowed.id(), b"read1");
    /// # Ok::<(), biorill_fastx::FastqError>(())
    /// ```
    #[inline]
    pub fn as_ref(&self) -> FastqField<&T> {
        FastqField {
            header: self.header.as_ref(),
            sequence: &self.sequence,
            separator: &self.separator,
            quality: &self.quality,
        }
    }

    /// Returns the fields as editable [`FastqParts`], consuming `self`.
    #[inline]
    pub fn into_parts(self) -> FastqParts<T> {
        FastqParts {
            header: self.header.into_parts(),
            sequence: self.sequence,
            separator: self.separator,
            quality: self.quality,
        }
    }

    /// Map the components without validating the result.
    ///
    /// # Safety
    /// `map` must preserve the validated bytes of the sequence, separator and quality.
    #[inline(always)]
    unsafe fn map_fields<U>(
        self,
        map_header: impl FnOnce(Header<T>) -> Header<U>,
        map: impl Fn(T) -> U,
    ) -> FastqField<U> {
        FastqField {
            // Converting borrowed fields to Vec allocates equal-sized buffers
            // for sequence and quality. Keep those two allocations consecutive.
            sequence: map(self.sequence),
            quality: map(self.quality),
            header: map_header(self.header),
            separator: map(self.separator),
        }
    }
}

impl<T: StringBytes> FastqField<T> {
    /// Assembles validated field contents without scanning or copying them.
    ///
    /// # Safety
    /// No component may contain LF. A separately supplied ID must also be free of spaces.
    /// Sequence and quality must have equal byte lengths.
    #[inline(always)]
    pub(super) unsafe fn from_parts(parts: FastqParts<T>) -> Self {
        Self {
            // SAFETY: the caller guarantees the header meets the format constraints above.
            header: unsafe { Header::from_parts(parts.header) },
            sequence: parts.sequence,
            separator: parts.separator,
            quality: parts.quality,
        }
    }

    /// Borrows the ID.
    /// Use [`Self::header_components`] when you need both fields.
    #[inline]
    pub fn id(&self) -> &[u8] {
        self.header.id()
    }

    /// Borrows the description, or an empty slice if the header has none.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        self.header.desc()
    }

    /// Borrows the ID and description as a pair.
    #[inline]
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        self.header.components()
    }

    /// Checks the sequence against the IUPAC nucleotide alphabet `ACGTURYSWKMBDHVN`.
    /// Scans the sequence without allocating.
    /// Accepts uppercase and lowercase letters. Empty sequences are accepted.
    ///
    /// # Errors
    /// Returns [`FastqError::InvalidSequence`] with the first invalid byte and its
    /// zero-based position in the sequence.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let parts = FastqParts::new(HeaderParts::new("r1"), "AcUn", "", "!I~I");
    /// let field = FastqField::try_from(parts)?;
    /// field.check_sequence()?;
    /// # Ok::<(), biorill_fastx::FastqError>(())
    /// ```
    #[inline]
    pub fn check_sequence(&self) -> Result<(), FastqError> {
        check_sequence(self.sequence.as_bytes())
    }

    /// Checks that quality bytes are in the Phred+33 range `!` through `~` (33–126).
    /// Scans the quality scores without allocating. Empty quality scores are accepted.
    ///
    /// # Errors
    /// Returns [`FastqError::InvalidQuality`] with the first invalid byte and its
    /// zero-based position in the quality scores.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqError, FastqParts, HeaderParts};
    ///
    /// let parts = FastqParts::new(HeaderParts::new("r1"), "ACU", "", "!I~");
    /// let mut field = FastqField::try_from(parts)?;
    /// field.check_quality()?;
    ///
    /// field.set_quality("! ~")?;
    /// assert!(matches!(
    ///     field.check_quality(),
    ///     Err(FastqError::InvalidQuality { index: 1, byte: b' ' })
    /// ));
    /// # Ok::<(), FastqError>(())
    /// ```
    #[inline]
    pub fn check_quality(&self) -> Result<(), FastqError> {
        check_quality(self.quality.as_bytes())
    }

    /// Borrows each field through [`Deref`].
    /// For example, `FastqField<Vec<u8>>` becomes `FastqField<&[u8]>`.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     HeaderParts::new(b"read1".to_vec()), b"AC".to_vec(), Vec::new(), b"12".to_vec(),
    /// ))?;
    /// let slices: FastqField<&[u8]> = field.as_deref();
    /// assert_eq!(*slices.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::FastqError>(())
    /// ```
    #[inline]
    pub fn as_deref(&self) -> FastqField<&T::Target>
    where
        T: Deref,
    {
        FastqField {
            header: self.header.as_deref(),
            sequence: self.sequence.deref(),
            separator: self.separator.deref(),
            quality: self.quality.deref(),
        }
    }

    /// Borrows every field as a byte slice without copying its contents.
    ///
    /// # Examples
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     HeaderParts::new("read1"), "AC", "", "12",
    /// ))?;
    /// let view = field.as_slice_field();
    /// assert_eq!(*view.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::FastqError>(())
    /// ```
    #[inline]
    pub fn as_slice_field(&self) -> FastqField<&[u8]> {
        FastqField {
            header: self.header.as_slice_header(),
            sequence: self.sequence.as_bytes(),
            separator: self.separator.as_bytes(),
            quality: self.quality.as_bytes(),
        }
    }

    /// Converts all fields to owned byte vectors, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let parts = FastqParts::new(HeaderParts::new("r1"), "AC", "", "12");
    /// let field = FastqField::try_from(parts)?;
    /// let bytes: FastqField<Vec<u8>> = field.into_vec_field();
    /// assert_eq!(bytes.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::FastqError>(())
    /// ```
    #[inline]
    pub fn into_vec_field(self) -> FastqField<Vec<u8>> {
        // SAFETY: StringBytes::into_bytes preserves each component's bytes.
        unsafe { self.map_fields(Header::into_vec_header, StringBytes::into_bytes) }
    }

    /// Converts the fields to boxed byte slices, consuming `self`.
    /// Reuses storage where possible and copies otherwise. Allocations with
    /// spare capacity may be shrunk to fit the fields.
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// let field = record.field().into_boxed_field();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    #[inline]
    pub fn into_boxed_field(self) -> FastqField<Box<[u8]>> {
        // SAFETY: StringBytes::into_bytes and Vec::into_boxed_slice preserve
        // each component's bytes while transferring ownership.
        unsafe {
            self.map_fields(Header::into_boxed_header, |value| {
                value.into_bytes().into_boxed_slice()
            })
        }
    }

    /// Converts all fields to [`Bytes`], consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    /// Use [`FastqField::freeze`] to convert `BytesMut` fields without copying.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let parts = FastqParts::new(HeaderParts::new("r"), "AC", "", "12");
    /// let field = FastqField::try_from(parts)?;
    /// let field = field.into_bytes_field();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::FastqError>(())
    /// ```
    #[inline]
    #[cfg(feature = "bytes")]
    pub fn into_bytes_field(self) -> FastqField<Bytes> {
        // SAFETY: StringBytes::into_bytes preserves each component's validated
        // bytes, and Bytes::from takes the vector without changing its contents.
        unsafe {
            self.map_fields(Header::into_bytes_header, |value| {
                Bytes::from(value.into_bytes())
            })
        }
    }

    /// Converts the fields to owned mutable byte buffers, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// let field = record.field().into_bytes_mut_field();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    #[inline]
    #[cfg(feature = "bytes")]
    pub fn into_bytes_mut_field(self) -> FastqField<BytesMut> {
        // Bytes takes ownership of the vector; converting that unique Bytes
        // into BytesMut transfers the allocation without copying its data.
        // SAFETY: StringBytes::into_bytes and both bytes conversions preserve
        // each component's validated byte sequence.
        unsafe {
            self.map_fields(Header::into_bytes_mut_header, |value| {
                BytesMut::from(Bytes::from(value.into_bytes()))
            })
        }
    }

    /// Borrows all fields as UTF-8 text.
    /// Scans fields for UTF-8 validity where needed, without allocating or copying.
    ///
    /// # Errors
    /// Returns [`FieldUtf8Error`] for the first invalid field.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     HeaderParts::new(b"r1".to_vec()), b"AC".to_vec(), Vec::new(), b"12".to_vec(),
    /// ))?;
    /// let text = field.try_str_field()?;
    /// assert_eq!(*text.sequence(), "AC");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub fn try_str_field(&self) -> Result<FastqField<&str>, FieldUtf8Error> {
        fn try_borrow_str<'a, T: StringBytes>(
            field: &'static str,
            value: &'a T,
        ) -> Result<&'a str, FieldUtf8Error> {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        }
        Ok(FastqField {
            header: self.header.try_str_header()?,
            sequence: try_borrow_str("sequence", &self.sequence)?,
            separator: try_borrow_str("separator", &self.separator)?,
            quality: try_borrow_str("quality", &self.quality)?,
        })
    }

    /// Converts all fields to owned strings, consuming `self` and checking UTF-8 where needed.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::try_into_string`] for the costs of each storage type.
    ///
    /// # Errors
    /// Returns [`FieldFromUtf8Error`] for the first invalid field,
    /// retaining its name and original storage without copying or converting it.
    /// Recover that storage with [`stringbytes::FromUtf8Error::into_inner`]. The other fields
    /// are dropped.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     HeaderParts::new(b"r1".as_slice()), b"AC", b"", b"12",
    /// ))?;
    /// let text: FastqField<String> = field.try_into_string_field()?;
    /// assert_eq!(text.sequence(), "AC");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub fn try_into_string_field(self) -> Result<FastqField<String>, FieldFromUtf8Error<T>> {
        let text = |field, value: T| {
            value
                .try_into_string()
                .map_err(|source| FieldFromUtf8Error { field, source })
        };
        Ok(FastqField {
            header: self.header.try_into_string_header()?,
            sequence: text("sequence", self.sequence)?,
            separator: text("separator", self.separator)?,
            quality: text("quality", self.quality)?,
        })
    }

    /// Replaces the content after the separator line's `+`.
    /// Use an empty value for a bare `+` line. The supplied content is kept as-is.
    ///
    /// # Errors
    /// Returns [`FastqError::InvalidSeparator`] without changing the fields if the
    /// separator content contains LF.
    #[inline]
    pub fn set_separator(&mut self, separator: T) -> Result<(), FastqError> {
        check_separator(separator.as_bytes())?;
        self.separator = separator;
        Ok(())
    }

    /// Replaces the sequence, keeping its current byte length.
    /// To change both lengths, use [`Self::set_sequence_and_quality`].
    ///
    /// # Errors
    /// Returns [`FastqError`] without changing the fields if the sequence
    /// contains LF or its byte length differs from the current quality length.
    #[inline]
    pub fn set_sequence(&mut self, sequence: T) -> Result<(), FastqError> {
        check_sequence_line(sequence.as_bytes())?;
        validate_lengths(sequence.as_bytes(), self.quality.as_bytes())?;
        self.sequence = sequence;
        Ok(())
    }

    /// Replaces the quality scores, keeping their current byte length.
    /// To change both lengths, use [`Self::set_sequence_and_quality`].
    ///
    /// # Errors
    /// Returns [`FastqError`] without changing the fields if the quality
    /// contains LF or its byte length differs from the current sequence length.
    #[inline]
    pub fn set_quality(&mut self, quality: T) -> Result<(), FastqError> {
        check_quality_line(quality.as_bytes())?;
        validate_lengths(self.sequence.as_bytes(), quality.as_bytes())?;
        self.quality = quality;
        Ok(())
    }

    /// Replaces both the sequence and quality scores, allowing their length to change.
    /// The new values must have equal byte lengths; both may be empty.
    ///
    /// # Errors
    /// Returns [`FastqError`] without changing either field if a replacement
    /// contains LF or the replacement lengths differ.
    #[inline]
    pub fn set_sequence_and_quality(&mut self, sequence: T, quality: T) -> Result<(), FastqError> {
        check_sequence_line(sequence.as_bytes())?;
        check_quality_line(quality.as_bytes())?;
        validate_lengths(sequence.as_bytes(), quality.as_bytes())?;
        self.sequence = sequence;
        self.quality = quality;
        Ok(())
    }

    /// Writes the record as four LF-terminated FASTQ lines.
    /// Writes a full header verbatim. A nonempty separate description follows one space.
    /// Field contents are written as-is, including non-UTF-8 bytes.
    /// If a line's contents end in a carriage return, [`crate::FastqReader`]
    /// reads that byte and the following LF as a single line ending.
    ///
    /// When writing many records to a file, reuse one [`io::BufWriter`] and
    /// flush it after the last record.
    ///
    /// # Errors
    /// Returns the writer's error if the fields cannot be written in full.
    /// A prefix may already have been written.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        writer.write_all(b"@")?;
        match self.header.as_slice_header().into_parts() {
            HeaderParts::Full(header) => writer.write_all(header)?,
            HeaderParts::Split { id, description } => {
                writer.write_all(id)?;
                if !description.is_empty() {
                    writer.write_all(b" ")?;
                    writer.write_all(description)?;
                }
            }
        }
        writer.write_all(b"\n")?;
        writer.write_all(self.sequence.as_bytes())?;
        writer.write_all(b"\n+")?;
        writer.write_all(self.separator.as_bytes())?;
        writer.write_all(b"\n")?;
        writer.write_all(self.quality.as_bytes())?;
        writer.write_all(b"\n")
    }

    /// Appends the record to `buf` in the same FASTQ format as [`Self::write`].
    /// Copies the field contents and grows the vector if needed.
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        let (maybe_id, maybe_desc): (&[u8], &[u8]) =
            match self.header.as_slice_header().into_parts() {
                HeaderParts::Full(header) => (header, &[]),
                HeaderParts::Split { id, description } => (id, description),
            };
        let sequence = self.sequence.as_bytes();
        let separator = self.separator.as_bytes();
        let quality = self.quality.as_bytes();
        // '@', '+', and the four line endings take six bytes.
        let record_len = 6
            + maybe_id.len()
            + if maybe_desc.is_empty() { 0 } else { 1 }
            + maybe_desc.len()
            + sequence.len()
            + separator.len()
            + quality.len();
        buf.reserve(record_len);
        buf.push(b'@');
        buf.extend_from_slice(maybe_id);
        if !maybe_desc.is_empty() {
            buf.push(b' ');
            buf.extend_from_slice(maybe_desc);
        }
        buf.push(b'\n');
        buf.extend_from_slice(sequence);
        buf.extend_from_slice(b"\n+");
        buf.extend_from_slice(separator);
        buf.push(b'\n');
        buf.extend_from_slice(quality);
        buf.push(b'\n');
    }

    /// Appends the record to `buf` in the same FASTQ format as [`Self::write`].
    /// Copies the field contents into the buffer.
    ///
    /// Available with the `bytes` feature.
    ///
    /// # Panics
    /// Panics if `buf` cannot accept the fields. A prefix may already have been appended.
    #[inline]
    #[cfg(feature = "bytes")]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        buf.put_slice(b"@");
        match self.header.as_slice_header().into_parts() {
            HeaderParts::Full(header) => buf.put_slice(header),
            HeaderParts::Split { id, description } => {
                buf.put_slice(id);
                if !description.is_empty() {
                    buf.put_u8(b' ');
                    buf.put_slice(description);
                }
            }
        }
        buf.put_slice(b"\n");
        buf.put_slice(self.sequence.as_bytes());
        buf.put_slice(b"\n+");
        buf.put_slice(self.separator.as_bytes());
        buf.put_slice(b"\n");
        buf.put_slice(self.quality.as_bytes());
        buf.put_slice(b"\n");
    }
}

impl<'a, T: StringBytes> From<&'a FastqField<T>> for FastqField<&'a [u8]> {
    /// Borrows the fields as byte slices without allocating or copying.
    /// Replacing fields in the result does not change `field`.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, HeaderParts};
    ///
    /// let parts = FastqParts::new(HeaderParts::new("r"), "AC", "", "12");
    /// let field = FastqField::try_from(parts)?;
    /// let view: FastqField<&[u8]> = (&field).into();
    /// assert_eq!(*view.sequence(), b"AC");
    /// assert_eq!(view.sequence().as_ptr(), field.sequence().as_ptr());
    /// # Ok::<(), biorill_fastx::FastqError>(())
    /// ```
    fn from(field: &'a FastqField<T>) -> Self {
        field.as_slice_field()
    }
}

#[cfg(feature = "bytes")]
impl FastqField<BytesMut> {
    /// Converts each field to [`Bytes`], consuming `self` without copying field
    /// bytes or revalidating them.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqReader};
    /// use bytes::BytesMut;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let field: FastqField<BytesMut> = reader.bytes_mut_record()?.unwrap().into();
    /// let field = field.freeze();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    #[inline]
    pub fn freeze(self) -> FastqField<Bytes> {
        // SAFETY: BytesMut::freeze preserves each field's validated bytes.
        unsafe { self.map_fields(Header::freeze, BytesMut::freeze) }
    }
}

#[cfg(feature = "bytes")]
impl From<FastqField<BytesMut>> for FastqField<Bytes> {
    /// Converts each field to `Bytes` without copying its bytes.
    /// Equivalent to [`FastqField::freeze`].
    fn from(field: FastqField<BytesMut>) -> Self {
        field.freeze()
    }
}

impl<T: StringBytes + fmt::Display> fmt::Display for FastqField<T> {
    /// Formats the fields as four LF-terminated FASTQ lines.
    /// Formats a full header verbatim or places a space before a nonempty separate description.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "@{}", self.header)?;
        write!(
            formatter,
            "\n{}\n+{}\n{}\n",
            self.sequence, self.separator, self.quality,
        )
    }
}

impl<T: StringBytes> TryFrom<FastqParts<T>> for FastqField<T> {
    type Error = FastqError;

    /// Creates a record by checking the supplied fields.
    /// Scans their contents and takes ownership without copying them.
    ///
    /// Supply `separator` without the line's leading `+`; an empty value gives
    /// a bare `+` line. Values are kept as-is, including any additional `+`.
    /// Empty identifiers and empty sequence/quality pairs are accepted.
    /// To also check nucleotide and quality characters, call [`Self::check_sequence`]
    /// and [`Self::check_quality`] on the result.
    ///
    /// # Errors
    /// Returns [`FastqError`] for a line feed in any field, a space
    /// in a separately supplied ID, or unequal sequence and quality byte lengths.
    fn try_from(parts: FastqParts<T>) -> Result<Self, Self::Error> {
        let header = Header::try_from(parts.header)?;
        check_sequence_line(parts.sequence.as_bytes())?;
        check_separator(parts.separator.as_bytes())?;
        check_quality_line(parts.quality.as_bytes())?;
        validate_lengths(parts.sequence.as_bytes(), parts.quality.as_bytes())?;
        Ok(Self {
            header,
            sequence: parts.sequence,
            separator: parts.separator,
            quality: parts.quality,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error;
    use std::fmt::{self, Write};
    use std::io::{self, Write as _};
    use std::rc::Rc;
    use std::sync::Arc;

    #[cfg(feature = "bytes")]
    use bytes::{BufMut, Bytes, BytesMut};
    use stringbytes::{StringBytes, Utf8Error};

    use super::{FastqError, FastqField, FieldFromUtf8Error};
    use crate::{FastqParts, Header, HeaderError, HeaderParts};

    #[test]
    fn into_boxed_field_reuses_exact_capacity_vectors() {
        let field = vectors(0);
        let pointers = field_pointers(&field);
        let boxed = field.into_boxed_field();
        assert_eq!(field_pointers(&boxed), pointers);
        assert_eq!(boxed.as_slice_field().into_parts(), parts());
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn into_bytes_field_reuses_vectors_with_or_without_spare_capacity() {
        for spare in [0, 32] {
            let field = vectors(spare);
            let pointers = field_pointers(&field);
            let shared = field.into_bytes_field();
            assert_eq!(field_pointers(&shared), pointers);
            assert_eq!(
                shared.as_slice_field().into_parts(),
                FastqParts::new(
                    HeaderParts::from_components(b"read1".as_slice(), b"note".as_slice()),
                    b"A\xff",
                    b"read1",
                    b"12"
                )
            );
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn into_bytes_mut_field_reuses_vectors_with_or_without_spare_capacity() {
        for spare in [0, 32] {
            let field = vectors(spare);
            let pointers = field_pointers(&field);
            let capacity = field.sequence().capacity();
            let mutable = field.into_bytes_mut_field();
            assert_eq!(field_pointers(&mutable), pointers);
            assert_eq!(mutable.sequence().capacity(), capacity);
            assert_eq!(mutable.as_slice_field().into_parts(), parts());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn freeze_reuses_split_field_storage() {
        let input = b"@read1 note\r\nA\xff\r\n+read1\r\n12";
        let mut reader = crate::FastqReader::new(input.as_slice());
        let record = reader.bytes_mut_record().unwrap().unwrap();
        let field: FastqField<BytesMut> = record.into();
        let pointers = field_pointers(&field);
        let frozen: FastqField<Bytes> = field.into();
        drop(reader);
        assert_eq!(field_pointers(&frozen), pointers);
        assert_eq!(
            frozen.as_slice_field().into_parts(),
            FastqParts::new(
                HeaderParts::Full(b"read1 note".as_slice()),
                b"A\xff",
                b"read1",
                b"12"
            )
        );
    }

    #[test]
    fn check_sequence_reports_the_first_invalid_base_without_checking_quality() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components([255u8].as_slice(), b""),
            b"AU?X",
            &[255],
            b"! I~",
        ))
        .unwrap();
        let error = field.check_sequence().unwrap_err();
        assert!(matches!(
            error,
            FastqError::InvalidSequence {
                index: 2,
                byte: b'?'
            }
        ));
        assert_eq!(
            error.to_string(),
            "invalid FASTQ sequence at byte offset 2: expected an IUPAC nucleotide, found '?'"
        );
    }

    #[test]
    fn check_quality_reports_the_first_invalid_score_without_checking_sequence() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components([255u8].as_slice(), b""),
            b"AU?X",
            &[255],
            &[b'!', b' ', 127, b'~'],
        ))
        .unwrap();
        let error = field.check_quality().unwrap_err();
        assert!(matches!(
            error,
            FastqError::InvalidQuality {
                index: 1,
                byte: b' '
            }
        ));
        assert_eq!(
            error.to_string(),
            "invalid FASTQ quality at byte offset 1: expected a Phred+33 character ('!' through '~'), found a space"
        );
    }

    #[test]
    fn as_ref_borrows_each_component_without_copying() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components(String::from("read1"), String::from("note")),
            String::from("AC"),
            String::new(),
            String::from("12"),
        ))
        .unwrap();
        let borrowed: FastqField<&String> = field.as_ref();
        assert!(std::ptr::eq(borrowed.id(), field.id()));
        assert!(std::ptr::eq(borrowed.desc(), field.desc()));
        assert!(std::ptr::eq(*borrowed.sequence(), field.sequence()));
        assert!(std::ptr::eq(*borrowed.separator(), field.separator()));
        assert!(std::ptr::eq(*borrowed.quality(), field.quality()));
    }

    #[test]
    fn as_deref_follows_exactly_one_level() {
        let wrap = |text: &str| Rc::new(String::from(text));
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components(wrap("read1"), wrap("")),
            wrap("AC"),
            wrap(""),
            wrap("12"),
        ))
        .unwrap();
        let references = field.as_ref();
        let borrowed: FastqField<&Rc<String>> = references.as_deref();
        assert!(std::ptr::eq(*borrowed.sequence(), field.sequence()));
        let dereferenced: FastqField<&String> = field.as_deref();
        assert!(std::ptr::eq(
            *dereferenced.sequence(),
            field.sequence().as_ref()
        ));
        assert_eq!(dereferenced.id(), b"read1");
        assert!(dereferenced.desc().is_empty());
        assert_eq!(*dereferenced.sequence(), "AC");
        assert_eq!(*dereferenced.separator(), "");
        assert_eq!(*dereferenced.quality(), "12");
    }

    #[test]
    fn as_slice_field_borrows_binary_fields_through_nested_storage() {
        let wrap = |bytes: &'static [u8]| Rc::new(Arc::new(Box::<[u8]>::from(bytes)));
        for description in [b"".as_slice(), b"\xff".as_slice()] {
            let expected = FastqParts {
                header: HeaderParts::Split {
                    id: b"read1".as_slice(),
                    description,
                },
                ..parts()
            };
            let source = FastqField::try_from(FastqParts::new(
                HeaderParts::from_components(wrap(b"read1"), wrap(description)),
                wrap(expected.sequence),
                wrap(expected.separator),
                wrap(expected.quality),
            ))
            .unwrap();
            let bytes = source.as_slice_field();
            assert_eq!(bytes.clone().into_parts(), expected);
            for (original, borrowed) in [
                (source.id(), bytes.id()),
                (source.sequence().as_bytes(), *bytes.sequence()),
                (source.separator().as_bytes(), *bytes.separator()),
                (source.quality().as_bytes(), *bytes.quality()),
            ] {
                assert_eq!(original.as_ptr(), borrowed.as_ptr());
            }
            assert_eq!(source.desc().as_ptr(), bytes.desc().as_ptr());
        }
    }

    #[test]
    fn into_vec_field_copies_borrowed_storage_and_preserves_descriptions() {
        for description in [b"".as_slice(), b"\xff".as_slice()] {
            let field = {
                let mut source = vectors(0);
                source
                    .header_mut()
                    .set_desc(Vec::from(description))
                    .unwrap();
                let field = source.as_deref().into_vec_field();
                assert_eq!(field.as_deref(), source.as_deref());
                assert_ne!(field.id().as_ptr(), source.id().as_ptr());
                field
            };
            assert_eq!(
                field.as_deref().into_parts(),
                FastqParts {
                    header: HeaderParts::Split {
                        id: b"read1".as_slice(),
                        description
                    },
                    ..parts()
                },
            );
        }
    }

    #[test]
    fn try_into_string_field_retains_the_rejected_buffer() {
        let field = vectors(32);
        let pointer = field.sequence().as_ptr();
        let capacity = field.sequence().capacity();
        let error = field.try_into_string_field().unwrap_err();
        let FieldFromUtf8Error { field, source } = error;
        assert_eq!(field, "sequence");
        let bytes: Vec<u8> = source.into_inner();
        assert_eq!(bytes, b"A\xff");
        assert_eq!(bytes.as_ptr(), pointer);
        assert_eq!(bytes.capacity(), capacity);
    }

    #[test]
    fn try_into_string_field_retains_a_borrowed_slice_on_utf8_error() {
        let field = vectors(0);
        let error = field.as_slice_field().try_into_string_field().unwrap_err();
        let details = error.source().unwrap().downcast_ref::<Utf8Error>().unwrap();
        assert_eq!(details.valid_up_to(), 1);
        assert_eq!(details.error_len(), Some(1));
        let FieldFromUtf8Error {
            field: name,
            source,
        } = error;
        assert_eq!(name, "sequence");
        let bytes: &[u8] = source.into_inner();
        assert!(std::ptr::eq(bytes, field.sequence().as_slice()));
    }

    #[test]
    fn try_into_string_field_retains_shared_nested_storage_on_utf8_error() {
        let wrap = |bytes: &[u8]| Rc::new(Arc::new(bytes.to_vec()));
        let original = wrap(&[255]);
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components(original.clone(), wrap(b"")),
            wrap(b"AC"),
            wrap(b""),
            wrap(b"12"),
        ))
        .unwrap();
        let error = field.try_into_string_field().unwrap_err();
        let FieldFromUtf8Error {
            field: name,
            source,
        } = error;
        assert_eq!(name, "identifier");
        assert!(Rc::ptr_eq(source.get_ref(), &original));
        let recovered: Rc<Arc<Vec<u8>>> = source.into_inner();
        assert!(Rc::ptr_eq(&recovered, &original));
    }

    #[test]
    fn try_str_field_borrows_byte_storage_and_preserves_field_contents() {
        let wrap = |text: &str| text.as_bytes().to_vec();
        for description in ["", "说明"] {
            for (sequence, quality) in [("AC", "12"), ("", "")] {
                let bytes = FastqField::<Vec<u8>>::try_from(FastqParts {
                    header: HeaderParts::Split {
                        id: wrap("读1"),
                        description: wrap(description),
                    },
                    sequence: wrap(sequence),
                    separator: wrap("read1"),
                    quality: wrap(quality),
                })
                .unwrap();
                let borrowed = bytes.try_str_field().unwrap();
                let slices = bytes.as_slice_field();
                let from_slices = slices.try_str_field().unwrap();
                assert_eq!(borrowed, from_slices);
                assert_eq!(
                    borrowed.as_slice_field().into_parts(),
                    slices.clone().into_parts()
                );
                for text in [&borrowed, &from_slices] {
                    for (text, data) in [
                        (text.id(), bytes.id()),
                        (text.sequence().as_bytes(), bytes.sequence().as_slice()),
                        (text.separator().as_bytes(), bytes.separator().as_slice()),
                        (text.quality().as_bytes(), bytes.quality().as_slice()),
                    ] {
                        assert_eq!(text.as_ptr(), data.as_ptr());
                    }
                    assert_eq!(text.desc().as_ptr(), bytes.desc().as_ptr());
                }
            }
        }
    }

    #[test]
    fn try_into_string_field_copies_nonstatic_slices_and_outlives_the_source() {
        for description in ["", "说明"] {
            for (sequence, quality) in [("AC", "12"), ("", ""), ("é", "12")] {
                let expected = FastqParts {
                    header: HeaderParts::Split {
                        id: String::from("读1"),
                        description: String::from(description),
                    },
                    sequence: String::from(sequence),
                    separator: String::from("read1"),
                    quality: String::from(quality),
                };
                let owned = {
                    let source = FastqField::try_from(expected.clone()).unwrap();
                    let slices = source.as_slice_field();
                    let owned = slices.try_into_string_field().unwrap();
                    assert_eq!(owned.as_slice_field(), source.as_slice_field());
                    for (copied, original) in [
                        (owned.id(), source.id()),
                        (owned.sequence().as_bytes(), source.sequence().as_bytes()),
                        (owned.separator().as_bytes(), source.separator().as_bytes()),
                        (owned.quality().as_bytes(), source.quality().as_bytes()),
                    ] {
                        if !original.is_empty() {
                            assert_ne!(copied.as_ptr(), original.as_ptr());
                        }
                    }
                    let original = source.desc();
                    if !original.is_empty() {
                        assert_ne!(owned.desc().as_ptr(), original.as_ptr());
                    }
                    owned
                };
                assert_eq!(owned.into_parts(), expected);
            }
        }
    }

    #[test]
    fn try_into_string_field_reuses_uniquely_owned_nested_buffers() {
        let wrap = |text: &str| Rc::new(Arc::new(text.as_bytes().to_vec()));
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components(wrap("read1"), wrap("note")),
            wrap("AC"),
            wrap("read1"),
            wrap("12"),
        ))
        .unwrap();
        let original = field_pointers(&field);
        let strings = field.try_into_string_field().unwrap();
        assert_eq!(
            strings.as_deref().into_parts(),
            FastqParts::new(
                HeaderParts::from_components("read1", "note"),
                "AC",
                "read1",
                "12"
            )
        );
        assert_eq!(field_pointers(&strings), original);
    }

    #[test]
    fn try_str_field_reports_the_field_and_utf8_error() {
        for (name, invalid, valid_prefix) in [
            ("identifier", b"\xff".as_slice(), 0),
            ("description", b"\xff".as_slice(), 0),
            ("sequence", b"A\xff".as_slice(), 1),
            ("separator", b"\xff".as_slice(), 0),
            ("quality", b"1\xff".as_slice(), 1),
        ] {
            let mut input = FastqParts {
                sequence: b"AC".as_slice(),
                ..parts()
            };
            let HeaderParts::Split { id, description } = &mut input.header else {
                panic!("expected a separately supplied ID and description");
            };
            match name {
                "identifier" => *id = invalid,
                "description" => *description = invalid,
                "sequence" => input.sequence = invalid,
                "separator" => input.separator = invalid,
                "quality" => input.quality = invalid,
                _ => unreachable!(),
            }
            let field = FastqField::try_from(input.clone())
                .unwrap()
                .into_vec_field();
            let error = field.try_str_field().unwrap_err();
            assert_eq!(error.field, name);
            assert_eq!(error.source.valid_up_to(), valid_prefix);
            assert_eq!(error.source.error_len(), Some(1));
            assert_eq!(
                error.source().unwrap().downcast_ref::<Utf8Error>(),
                Some(&error.source)
            );
            assert_eq!(field.as_slice_field().into_parts(), input);
        }
    }

    #[test]
    fn owned_text_conversions_retain_rejected_bytes_and_identify_the_field() {
        for (name, invalid, valid_prefix) in [
            ("identifier", b"\xff".as_slice(), 0),
            ("description", b"\xff".as_slice(), 0),
            ("sequence", b"A\xff".as_slice(), 1),
            ("separator", b"\xff".as_slice(), 0),
            ("quality", b"1\xff".as_slice(), 1),
        ] {
            let mut input = FastqParts {
                sequence: b"AC".as_slice(),
                ..parts()
            };
            let HeaderParts::Split { id, description } = &mut input.header else {
                panic!("expected a separately supplied ID and description");
            };
            match name {
                "identifier" => *id = invalid,
                "description" => *description = invalid,
                "sequence" => input.sequence = invalid,
                "separator" => input.separator = invalid,
                "quality" => input.quality = invalid,
                _ => unreachable!(),
            }
            let field = FastqField::try_from(input.clone())
                .unwrap()
                .into_vec_field();
            let result = field.try_into_string_field();
            let error = result.unwrap_err();
            let FieldFromUtf8Error { field, source } = &error;
            assert_eq!(*field, name);
            assert_eq!(source.as_bytes(), invalid);
            assert_eq!(source.utf8_error().valid_up_to(), valid_prefix);
            assert_eq!(source.utf8_error().error_len(), Some(1));
            assert_eq!(
                error.source().unwrap().downcast_ref::<Utf8Error>(),
                Some(&source.utf8_error())
            );
        }
    }

    #[test]
    fn parts_conversion_borrows_components_without_copying() {
        for description in ["", "说明"] {
            let input = FastqParts::new(
                HeaderParts::from_components(String::from("read1"), String::from(description)),
                String::from("AC"),
                String::new(),
                String::from("12"),
            );
            let field = FastqField::try_from(input.as_ref()).unwrap();
            let HeaderParts::Split {
                id,
                description: desc,
            } = &input.header
            else {
                panic!("expected a separately supplied ID and description");
            };
            let (borrowed_id, borrowed_desc) = field.header_components();
            assert_eq!(borrowed_id.as_ptr(), id.as_ptr());
            assert!(std::ptr::eq(*field.sequence(), &input.sequence));
            assert!(std::ptr::eq(*field.separator(), &input.separator));
            assert!(std::ptr::eq(*field.quality(), &input.quality));
            assert_eq!(borrowed_desc, description.as_bytes());
            assert_eq!(borrowed_desc.as_ptr(), desc.as_ptr());
        }
    }

    #[test]
    fn parts_conversion_moves_owned_components_without_copying() {
        let id = b"read1".to_vec();
        let description = b"note".to_vec();
        let header_pointers = HeaderParts::from_components(id.as_ptr(), description.as_ptr());
        let input = FastqParts::new(
            HeaderParts::from_components(id, description),
            b"AC".to_vec(),
            b"read1".to_vec(),
            b"12".to_vec(),
        );
        let pointers = FastqParts::new(
            header_pointers,
            input.sequence.as_ptr(),
            input.separator.as_ptr(),
            input.quality.as_ptr(),
        );
        let field = FastqField::try_from(input).unwrap();
        assert_eq!(
            field.as_slice_field().into_parts(),
            FastqParts::new(
                HeaderParts::from_components(b"read1".as_slice(), b"note".as_slice()),
                b"AC",
                b"read1",
                b"12"
            )
        );
        assert_eq!(field_pointers(&field), pointers);
    }

    #[test]
    fn set_sequence_and_quality_accepts_boxed_str_storage() {
        let wrap = Box::<str>::from;
        let mut field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components(wrap("read1"), wrap("")),
            wrap("AC"),
            wrap(""),
            wrap("12"),
        ))
        .unwrap();
        field
            .set_sequence_and_quality(wrap("T"), wrap("3"))
            .unwrap();
        assert_eq!(field.sequence().as_bytes(), b"T");
        assert_eq!(field.quality().as_bytes(), b"3");
    }

    #[test]
    fn encode_into_vec_reads_shared_str_storage() {
        let wrap = Rc::<str>::from;
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components(wrap("read1"), wrap("note")),
            wrap("AC"),
            wrap(""),
            wrap("12"),
        ))
        .unwrap();
        let mut encoded = Vec::new();
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b"@read1 note\nAC\n+\n12\n");
    }

    #[test]
    fn parts_conversion_accepts_owned_and_borrowed_arrays() {
        let input = FastqParts::new(
            HeaderParts::from_components(*b"read", *b"note"),
            *b"ACGT",
            *b"read",
            *b"1234",
        );
        let borrowed: FastqField<&[u8; 4]> = FastqField::try_from(input.as_ref()).unwrap();
        assert!(std::ptr::eq(*borrowed.sequence(), &input.sequence));
        assert_eq!(borrowed.into_parts(), input.as_ref());
        let owned = FastqField::try_from(input.clone()).unwrap();
        assert_eq!(owned.into_parts(), input);
    }

    #[test]
    fn parts_conversion_checks_the_supplied_header_form() {
        let full = FastqParts::new(HeaderParts::Full("r\nnote"), "A", "", "!");
        assert!(matches!(
            FastqField::try_from(full),
            Err(FastqError::InvalidHeader(HeaderError::InvalidHeader {
                index: 1,
                byte: b'\n'
            }))
        ));

        let split = FastqParts::new(HeaderParts::from_components("r note", ""), "A", "", "!");
        assert!(matches!(
            FastqField::try_from(split),
            Err(FastqError::InvalidHeader(HeaderError::InvalidId))
        ));
        let split = FastqParts::new(HeaderParts::from_components("r", "a\nb"), "A", "", "!");
        assert!(matches!(
            FastqField::try_from(split),
            Err(FastqError::InvalidHeader(HeaderError::InvalidDescription {
                index: 1,
                byte: b'\n'
            }))
        ));
    }

    #[test]
    fn parts_conversion_rejects_line_feeds_in_sequence_separator_and_quality() {
        let sequence = FastqParts::new(HeaderParts::new("r"), "AC\n", "", "12");
        assert!(matches!(
            FastqField::try_from(sequence),
            Err(FastqError::InvalidSequence {
                index: 2,
                byte: b'\n'
            })
        ));
        let separator = FastqParts::new(HeaderParts::new("r"), "AC", "+\n", "12");
        assert!(matches!(
            FastqField::try_from(separator),
            Err(FastqError::InvalidSeparator {
                index: 1,
                byte: b'\n'
            })
        ));
        let quality = FastqParts::new(HeaderParts::new("r"), "AC", "", "1\n");
        assert!(matches!(
            FastqField::try_from(quality),
            Err(FastqError::InvalidQuality {
                index: 1,
                byte: b'\n'
            })
        ));
    }

    #[test]
    fn parts_conversion_rejects_unequal_sequence_and_quality_lengths() {
        let mut input = valid_parts();
        input.quality = b"1";
        assert!(matches!(
            FastqField::try_from(input),
            Err(FastqError::LengthMismatch(lengths)) if (lengths.sequence_len(), lengths.quality_len()) == (2, 1)
        ));
    }

    #[test]
    fn whole_and_split_header_replacements_work_with_fixed_size_storage() {
        let mut field = FastqField::try_from(FastqParts::new(
            HeaderParts::new(*b"read"),
            *b"ACGT",
            *b"read",
            *b"1234",
        ))
        .unwrap();
        field.set_header(Header::new(*b"r\t x").unwrap());
        assert_eq!(field.header(), &Header::new(*b"r\t x").unwrap());
        assert_eq!(
            field.header_components(),
            (b"r\t".as_slice(), b"x".as_slice())
        );
        let mut view = field.as_slice_field();
        view.header_mut().set_id(b"next\tid").unwrap();
        assert_eq!(
            view.header_components(),
            (b"next\tid".as_slice(), b"x".as_slice())
        );
        assert_eq!(field.header(), &Header::new(*b"r\t x").unwrap());
        field.set_header(Header::from_components(*b"next", *b"note").unwrap());
        assert_eq!(
            field.header(),
            &Header::from_components(*b"next", *b"note").unwrap()
        );
    }

    #[test]
    fn invalid_header_edits_keep_the_complete_original_header() {
        let mut field = FastqField::try_from(FastqParts::new(
            HeaderParts::Full("old\t  desc"),
            "A",
            "",
            "!",
        ))
        .unwrap();
        assert!(field.header_mut().set_id("x y").is_err());
        assert!(field.header_mut().set_desc("x\ny").is_err());
        assert_eq!(field.header(), &Header::new("old\t  desc").unwrap());
    }

    #[test]
    fn edited_header_text_conversions_only_validate_the_visible_bytes() {
        for (header, replace_id, expected) in [
            (b"old\xff note".as_slice(), true, "@new note\nAC\n+\n12\n"),
            (b"old note\xff".as_slice(), false, "@old new\nAC\n+\n12\n"),
        ] {
            let mut field = FastqField::try_from(FastqParts::new(
                HeaderParts::Full(header.to_vec()),
                b"AC".to_vec(),
                vec![],
                b"12".to_vec(),
            ))
            .unwrap();
            if replace_id {
                field.header_mut().set_id(b"new".to_vec()).unwrap();
            } else {
                field.header_mut().set_desc(b"new".to_vec()).unwrap();
            }
            assert_eq!(field.try_str_field().unwrap().to_string(), expected);
            assert_eq!(field.try_into_string_field().unwrap().to_string(), expected);
        }
    }

    #[test]
    fn full_header_validation_keeps_the_original_utf8_error_storage() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::Full(b"r\t\xff".to_vec()),
            vec![b'A'],
            vec![],
            vec![b'!'],
        ))
        .unwrap();
        let err = field.try_into_string_field().unwrap_err();
        let FieldFromUtf8Error { field, source } = err;
        assert_eq!(field, "header");
        assert_eq!(source.into_inner(), b"r\t\xff");
    }

    #[test]
    fn set_methods_reject_invalid_replacements_without_changing_any_field() {
        let mut field = FastqField::try_from(valid_parts()).unwrap();
        let before = field.clone();
        for id in [b"read1 extra".as_slice(), b"read1\nextra"] {
            assert!(field.header_mut().set_id(id).is_err());
            assert_eq!(field, before);
        }
        assert!(field.header_mut().set_desc(b"description\nextra").is_err());
        assert_eq!(field, before);
        for separator in [b"\n".as_slice(), b"read1\nextra", b"+\nextra"] {
            assert!(field.set_separator(separator).is_err());
            assert_eq!(field, before);
        }
        for (sequence, quality) in [
            (b"A".as_slice(), b"12".as_slice()),
            (b"A\n".as_slice(), b"12".as_slice()),
            (b"AC".as_slice(), b"1\n".as_slice()),
        ] {
            assert!(field.set_sequence_and_quality(sequence, quality).is_err());
            assert_eq!(field, before);
        }
        for sequence in [b"".as_slice(), b"A", b"ACG", b"A\n"] {
            assert!(field.set_sequence(sequence).is_err());
            assert_eq!(field, before);
        }
        for quality in [b"".as_slice(), b"1", b"123", b"1\n"] {
            assert!(field.set_quality(quality).is_err());
            assert_eq!(field, before);
        }
    }

    #[test]
    fn setters_replace_borrowed_components() {
        let mut field = FastqField::try_from(valid_parts()).unwrap();
        field.set_sequence(b"GT").unwrap();
        assert_eq!(*field.sequence(), b"GT");
        assert_eq!(*field.quality(), b"12");
        field.set_quality(b"34").unwrap();
        assert_eq!(*field.quality(), b"34");
        assert_eq!(*field.sequence(), b"GT");
        field.header_mut().set_id(b"updated").unwrap();
        field.header_mut().set_desc(b"changed").unwrap();
        field.set_separator(b"updated").unwrap();
        field.set_sequence_and_quality(b"C", b"2").unwrap();
        assert_eq!(
            field.into_parts(),
            FastqParts::new(
                HeaderParts::from_components(b"updated".as_slice(), b"changed".as_slice()),
                b"C",
                b"updated",
                b"2",
            )
        );
    }

    #[test]
    fn set_methods_accept_owned_components_and_equal_length_empty_sequence_quality() {
        let mut field = FastqField::try_from(FastqParts {
            header: HeaderParts::Split {
                id: b"read1".to_vec(),
                description: b"description".to_vec(),
            },
            sequence: b"AC".to_vec(),
            separator: b"read1".to_vec(),
            quality: b"12".to_vec(),
        })
        .unwrap();
        field.header_mut().set_id(Vec::new()).unwrap();
        field.header_mut().set_desc(Vec::new()).unwrap();
        field.set_separator(b"".to_vec()).unwrap();
        let sequence = "é".as_bytes().to_vec();
        let sequence_pointer = sequence.as_ptr();
        field.set_sequence(sequence).unwrap();
        assert_eq!(field.sequence().as_ptr(), sequence_pointer);
        assert_eq!(field.quality(), b"12");
        let quality = b"34".to_vec();
        let quality_pointer = quality.as_ptr();
        field.set_quality(quality).unwrap();
        assert_eq!(field.quality().as_ptr(), quality_pointer);
        assert_eq!(field.sequence(), "é".as_bytes());
        field
            .set_sequence_and_quality(Vec::new(), Vec::new())
            .unwrap();
        field.set_sequence(Vec::new()).unwrap();
        field.set_quality(Vec::new()).unwrap();
        assert_eq!(
            field.as_slice_field().into_parts(),
            FastqParts::new(
                HeaderParts::from_components(b"".as_slice(), b""),
                b"",
                b"",
                b""
            )
        );
    }

    #[test]
    fn separator_content_is_retained_without_trimming_or_inserting_a_marker() {
        for separator in [b"".as_slice(), b"read1", b"+read1", b"++", b" \tread1 \t"] {
            let input = FastqParts::new(
                HeaderParts::from_components(b"read1".as_slice(), b""),
                b"AC",
                separator,
                b"12",
            );
            assert_eq!(input.separator, separator);
            let field = FastqField::try_from(input.clone()).unwrap();
            assert_eq!(*field.separator(), separator);
            assert_eq!(field.separator().as_ptr(), separator.as_ptr());
            assert_eq!(field.into_parts(), input);

            let mut field = FastqField::try_from(valid_parts()).unwrap();
            field.set_separator(separator).unwrap();
            assert_eq!(*field.separator(), separator);
            assert_eq!(field.separator().as_ptr(), separator.as_ptr());
        }
    }

    #[test]
    fn display_formats_descriptions_and_empty_fields() {
        for (input, expected) in [
            (
                FastqParts::new(HeaderParts::from_components("r", ""), "AC", "", "12"),
                "@r\nAC\n+\n12\n",
            ),
            (
                FastqParts::new(HeaderParts::from_components("r", " "), "AC", "", "12"),
                "@r  \nAC\n+\n12\n",
            ),
            (
                FastqParts::new(HeaderParts::from_components("r", "说明"), "AC", "r", "12"),
                "@r 说明\nAC\n+r\n12\n",
            ),
            (
                FastqParts::new(HeaderParts::from_components("", ""), "", "", ""),
                "@\n\n+\n\n",
            ),
            (
                FastqParts::new(HeaderParts::from_components("", " "), "", "", ""),
                "@  \n\n+\n\n",
            ),
        ] {
            let field = FastqField::try_from(input).unwrap();
            assert_eq!(field.to_string(), expected);
            assert_eq!(format!("{field:#}"), expected);
            let owned = field.try_into_string_field().unwrap();
            assert_eq!(owned.to_string(), expected);
            assert_eq!(format!("{owned:#}"), expected);
        }
    }

    #[test]
    fn display_propagates_output_errors_and_stops_writing() {
        struct LimitedWriter {
            remaining: usize,
            failed: bool,
            calls_after_failure: usize,
        }

        impl Write for LimitedWriter {
            fn write_str(&mut self, text: &str) -> fmt::Result {
                if self.failed {
                    self.calls_after_failure += 1;
                    return Err(fmt::Error);
                }
                if text.len() > self.remaining {
                    self.failed = true;
                    return Err(fmt::Error);
                }
                self.remaining -= text.len();
                Ok(())
            }
        }

        let field = FastqField::try_from(FastqParts {
            header: HeaderParts::Split {
                id: "read1",
                description: "说明",
            },
            sequence: "AC",
            separator: "read1",
            quality: "12",
        })
        .unwrap();
        let owned = field.clone().try_into_string_field().unwrap();
        for value in [&field as &dyn fmt::Display, &owned] {
            let expected = value.to_string();
            for remaining in 0..=expected.len() {
                let mut writer = LimitedWriter {
                    remaining,
                    failed: false,
                    calls_after_failure: 0,
                };
                let result = write!(writer, "{value}");
                assert_eq!(result.is_ok(), remaining == expected.len());
                assert_eq!(writer.failed, remaining < expected.len());
                assert_eq!(writer.calls_after_failure, 0);
            }
        }
        assert_eq!(field.to_string(), "@read1 说明\nAC\n+read1\n12\n");
    }

    #[test]
    fn encode_into_vec_preserves_raw_bytes_and_descriptions() {
        for (description, expected) in [
            (b"".as_slice(), b"@read1\nA\xff\n++read1\n12\n".as_slice()),
            (b" ".as_slice(), b"@read1  \nA\xff\n++read1\n12\n"),
            (b"note".as_slice(), b"@read1 note\nA\xff\n++read1\n12\n"),
        ] {
            let field = FastqField::try_from(FastqParts::new(
                HeaderParts::from_components(b"read1".as_slice(), description),
                b"A\xff",
                b"+read1",
                b"12",
            ))
            .unwrap();
            let mut encoded = Vec::new();
            field.encode_into_vec(&mut encoded);
            assert_eq!(encoded, expected);
        }
    }

    #[test]
    fn encode_into_vec_appends_without_reallocating_when_capacity_is_available() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components("r", ""),
            "AC",
            "",
            "12",
        ))
        .unwrap();
        let mut encoded = Vec::with_capacity(64);
        encoded.extend_from_slice(b"prefix");
        let pointer = encoded.as_ptr();
        field.encode_into_vec(&mut encoded);
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b"prefix@r\nAC\n+\n12\n@r\nAC\n+\n12\n");
        assert_eq!(encoded.as_ptr(), pointer);
    }

    #[test]
    fn write_preserves_raw_bytes_and_descriptions() {
        for (description, expected) in [
            (b"".as_slice(), b"@read1\nA\xff\n++read1\n12\n".as_slice()),
            (b" ".as_slice(), b"@read1  \nA\xff\n++read1\n12\n"),
            (b"note".as_slice(), b"@read1 note\nA\xff\n++read1\n12\n"),
        ] {
            let field = FastqField::try_from(FastqParts::new(
                HeaderParts::from_components(b"read1".as_slice(), description),
                b"A\xff",
                b"+read1",
                b"12",
            ))
            .unwrap();
            let mut output = b"prefix".to_vec();
            let writer: &mut dyn io::Write = &mut output;
            field.write(writer).unwrap();
            assert_eq!(output, [b"prefix".as_slice(), expected].concat());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_appends_to_growable_buffers() {
        for (description, expected) in [
            (b"".as_slice(), b"@read1\nA\xff\n++read1\n12\n".as_slice()),
            (b" ".as_slice(), b"@read1  \nA\xff\n++read1\n12\n"),
            (b"note".as_slice(), b"@read1 note\nA\xff\n++read1\n12\n"),
        ] {
            let field = FastqField::try_from(FastqParts::new(
                HeaderParts::from_components(b"read1".as_slice(), description),
                b"A\xff",
                b"+read1",
                b"12",
            ))
            .unwrap();
            let mut vector = b"prefix".to_vec();
            field.encode_into_buf(&mut vector);
            assert_eq!(vector, [b"prefix".as_slice(), expected].concat());
            let mut bytes = BytesMut::from(b"prefix".as_slice());
            field.encode_into_buf(&mut bytes);
            assert_eq!(bytes.as_ref(), [b"prefix".as_slice(), expected].concat());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_fills_fixed_and_chained_buffers() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components("r", ""),
            "AC",
            "",
            "12",
        ))
        .unwrap();
        let expected = b"@r\nAC\n+\n12\n";
        let mut storage = [0; 11];
        let mut target = storage.as_mut_slice();
        field.encode_into_buf(&mut target);
        assert!(target.is_empty());
        assert_eq!(&storage, expected);
        for split in 0..=expected.len() {
            let (first, second) = storage.split_at_mut(split);
            first.fill(0);
            second.fill(0);
            field.encode_into_buf(&mut first.chain_mut(second));
            assert_eq!(&storage, expected);
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_panics_when_a_fixed_buffer_is_too_small() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components("r", ""),
            "AC",
            "",
            "12",
        ))
        .unwrap();
        let expected = b"@r\nAC\n+\n12\n";
        for capacity in 0..expected.len() {
            let mut storage = vec![0; capacity];
            let mut target = storage.as_mut_slice();
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                field.encode_into_buf(&mut target);
            }));
            assert!(result.is_err());
            let written = capacity - target.len();
            assert_eq!(storage[..written], expected[..written]);
        }
    }

    #[test]
    fn write_retries_interruptions_and_short_writes() {
        struct ShortWriter {
            output: Vec<u8>,
            interrupted: bool,
        }
        impl io::Write for ShortWriter {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                if !self.interrupted {
                    self.interrupted = true;
                    return Err(io::ErrorKind::Interrupted.into());
                }
                let count = bytes.len().min(1);
                self.output.extend_from_slice(&bytes[..count]);
                Ok(count)
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components("r", ""),
            "AC",
            "",
            "12",
        ))
        .unwrap();
        let mut writer = ShortWriter {
            output: Vec::new(),
            interrupted: false,
        };
        field.write(&mut writer).unwrap();
        assert_eq!(writer.output, b"@r\nAC\n+\n12\n");
        assert!(writer.interrupted);
    }

    #[test]
    fn write_reports_a_full_output_buffer_and_keeps_the_written_prefix() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components("r", ""),
            "AC",
            "",
            "12",
        ))
        .unwrap();
        let expected = b"@r\nAC\n+\n12\n";
        for capacity in 0..expected.len() {
            let mut storage = vec![0; capacity];
            let mut writer = storage.as_mut_slice();
            let error = field.write(&mut writer).unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::WriteZero);
            assert_eq!(storage, expected[..capacity]);
        }
    }

    #[test]
    fn write_stops_at_the_first_io_error() {
        struct LimitedWriter {
            output: Vec<u8>,
            limit: usize,
            interrupted: bool,
            failed: bool,
            calls_after_failure: usize,
        }

        impl io::Write for LimitedWriter {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                if self.failed {
                    self.calls_after_failure += 1;
                }
                if !self.interrupted {
                    self.interrupted = true;
                    return Err(io::ErrorKind::Interrupted.into());
                }
                if self.output.len() == self.limit {
                    self.failed = true;
                    return Err(io::ErrorKind::Other.into());
                }
                let count = bytes.len().min(2).min(self.limit - self.output.len());
                self.output.extend_from_slice(&bytes[..count]);
                Ok(count)
            }

            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }

        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components("r", "note"),
            "AC",
            "r",
            "12",
        ))
        .unwrap();
        let expected = b"@r note\nAC\n+r\n12\n";
        for limit in 0..expected.len() {
            let mut writer = LimitedWriter {
                output: Vec::new(),
                limit,
                interrupted: false,
                failed: false,
                calls_after_failure: 0,
            };
            let result = field.write(&mut writer);
            assert_eq!(result.unwrap_err().kind(), io::ErrorKind::Other);
            assert_eq!(writer.output, expected[..limit]);
            assert!(writer.failed);
            assert_eq!(writer.calls_after_failure, 0);
        }
    }

    #[test]
    fn write_leaves_flushing_to_the_caller() {
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components("r", ""),
            "AC",
            "",
            "12",
        ))
        .unwrap();
        let expected = b"@r\nAC\n+\n12\n";
        #[derive(Default)]
        struct FailsFlush(Vec<u8>);

        impl io::Write for FailsFlush {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                self.0.extend_from_slice(bytes);
                Ok(bytes.len())
            }

            fn flush(&mut self) -> io::Result<()> {
                Err(io::ErrorKind::Other.into())
            }
        }

        let mut writer = io::BufWriter::new(FailsFlush::default());
        field.write(&mut writer).unwrap();
        assert!(writer.get_ref().0.is_empty());
        assert_eq!(writer.flush().unwrap_err().kind(), io::ErrorKind::Other);
        assert_eq!(&writer.get_ref().0, expected);
    }

    #[test]
    fn into_vec_field_reuses_uniquely_owned_nested_buffers() {
        let wrap = |bytes: &[u8]| Rc::new(Arc::new(bytes.to_vec()));
        let field = FastqField::try_from(FastqParts::new(
            HeaderParts::from_components(wrap(b"read1"), wrap(b"note")),
            wrap(b"A\xff"),
            wrap(b"read1"),
            wrap(b"12"),
        ))
        .unwrap();
        let pointers = field_pointers(&field);
        let owned = field.into_vec_field();
        assert_eq!(field_pointers(&owned), pointers);
        assert_eq!(
            owned.as_slice_field().into_parts(),
            FastqParts::new(
                HeaderParts::from_components(b"read1".as_slice(), b"note".as_slice()),
                b"A\xff",
                b"read1",
                b"12",
            )
        );
    }

    fn field_pointers<T: StringBytes>(field: &FastqField<T>) -> FastqParts<*const u8> {
        FastqParts {
            header: match field.header().as_slice_header().into_parts() {
                HeaderParts::Full(header) => HeaderParts::Full(header.as_ptr()),
                HeaderParts::Split { id, description } => {
                    HeaderParts::from_components(id.as_ptr(), description.as_ptr())
                }
            },
            sequence: field.sequence().as_bytes().as_ptr(),
            separator: field.separator().as_bytes().as_ptr(),
            quality: field.quality().as_bytes().as_ptr(),
        }
    }

    fn valid_parts() -> FastqParts<&'static [u8]> {
        FastqParts {
            header: HeaderParts::Split {
                id: b"read1".as_slice(),
                description: b"description",
            },
            sequence: b"AC",
            separator: b"read1",
            quality: b"12",
        }
    }

    fn vectors(spare: usize) -> FastqField<Vec<u8>> {
        let allocate = |bytes: &[u8]| {
            let mut data = Vec::with_capacity(bytes.len() + spare);
            data.extend_from_slice(bytes);
            data
        };
        FastqField::try_from(FastqParts {
            header: HeaderParts::from_components(allocate(b"read1"), allocate(b"note")),
            sequence: allocate(b"A\xff"),
            separator: allocate(b"read1"),
            quality: allocate(b"12"),
        })
        .unwrap()
    }

    fn parts() -> FastqParts<&'static [u8]> {
        FastqParts {
            header: HeaderParts::Split {
                id: b"read1".as_slice(),
                description: b"note",
            },
            sequence: b"A\xff",
            separator: b"read1",
            quality: b"12",
        }
    }
}
