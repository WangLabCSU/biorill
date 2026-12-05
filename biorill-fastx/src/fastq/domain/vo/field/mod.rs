use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{Buf, BufMut, Bytes, BytesMut};
use stringbytes::StringBytes;

mod from_record;

use super::encode;
use super::parts::FastqParts;
use crate::error::{FastqError, FieldFromUtf8Error, FieldUtf8Error};
use crate::utils::check::{
    check_equal_seq_and_qual, check_fastq_sequence, check_quality, check_single_line,
};
use crate::utils::header;

/// A FASTQ record with individually editable fields.
///
/// Build the fields with [`Self::new`] and edit them independently.
/// Call [`Self::check_format`] to check the line structure and lengths before writing.
/// Use [`Self::check_sequence`] and [`Self::check_quality`] for optional
/// nucleotide and quality-character checks.
///
/// Readers keep the entire header. Use [`Self::as_parts`] to edit the sequence ID or description separately.
///
/// # Examples
///
/// ```
/// use biorill_fastx::fastq::FastqField;
///
/// let mut field = FastqField::new("read1", "AC", "", "12");
/// field.set_header("read1 UMI:AC");
/// field.set_sequence("C");
/// field.set_quality("2");
/// field.check_format()?;
/// assert_eq!(field.to_string(), "@read1 UMI:AC\nC\n+\n2\n");
/// # Ok::<(), biorill_fastx::error::FastqError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqField<T> {
    header: T,
    sequence: T,
    separator: T,
    quality: T,
}

impl<T> FastqField<T> {
    /// Takes the full header, sequence, separator and quality without scanning them.
    /// Supply the header and separator without their leading FASTQ markers.
    #[inline]
    pub fn new(header: T, sequence: T, separator: T, quality: T) -> Self {
        Self {
            header,
            sequence,
            separator,
            quality,
        }
    }

    /// Borrows the header with its original spacing.
    #[inline]
    pub fn header(&self) -> &T {
        &self.header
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

    /// Returns the quality scores.
    #[inline]
    pub fn quality(&self) -> &T {
        &self.quality
    }

    /// Replaces the entire header, taking ownership of the supplied value.
    #[inline]
    pub fn set_header(&mut self, header: T) {
        self.header = header;
    }

    /// Replaces the sequence.
    #[inline]
    pub fn set_sequence(&mut self, sequence: T) {
        self.sequence = sequence;
    }

    /// Replaces the content after the separator marker. An empty value gives a bare `+` line.
    #[inline]
    pub fn set_separator(&mut self, separator: T) {
        self.separator = separator;
    }

    /// Replaces the quality scores.
    #[inline]
    pub fn set_quality(&mut self, quality: T) {
        self.quality = quality;
    }

    /// Borrows each field, returning `FastqField<&T>`.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new(
    ///     String::from("read1 note"),
    ///     String::from("AC"),
    ///     String::from(""),
    ///     String::from("12"),
    /// );
    /// let borrowed: FastqField<&String> = field.as_ref();
    /// assert_eq!(borrowed.seqid(), b"read1");
    /// ```
    #[inline]
    pub fn as_ref(&self) -> FastqField<&T> {
        FastqField {
            header: &self.header,
            sequence: &self.sequence,
            separator: &self.separator,
            quality: &self.quality,
        }
    }

    #[inline(always)]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastqField<U> {
        FastqField {
            // Allocate the sequence and quality buffers consecutively when copying to Vec.
            sequence: map(self.sequence),
            quality: map(self.quality),
            header: map(self.header),
            separator: map(self.separator),
        }
    }
}

impl<T: StringBytes> FastqField<T> {
    /// Splits the header at the first ASCII space and borrows all five fields.
    /// Changing a component of the result leaves the source unchanged.
    #[inline]
    pub fn as_parts(&self) -> FastqParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastqParts::new(
            seqid,
            description,
            self.sequence.as_bytes(),
            self.separator.as_bytes(),
            self.quality.as_bytes(),
        )
    }

    /// Borrows the sequence ID.
    /// Use [`Self::header_components`] when you need both fields.
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        self.header_components().0
    }

    /// Borrows the description, or an empty slice if the header has none.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        self.header_components().1
    }

    /// Borrows the sequence ID and description as a pair.
    #[inline]
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header.as_bytes())
    }

    /// Checks that each field fits on one line and there is one quality byte per
    /// sequence byte. A field may contain an interior `\r`, but a final `\r` would
    /// become part of the CRLF line ending when written.
    ///
    /// # Errors
    /// Reports the first field containing `\n` or ending in `\r`, or a length mismatch.
    ///
    /// ```
    /// use biorill_fastx::error::FastqError;
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new("r", "AZ", "", "!!");
    /// assert!(field.check_format().is_ok());
    /// let error = field.check_sequence().unwrap_err();
    /// assert_eq!(error, FastqError::Sequence { index: 1, byte: b'Z' });
    /// ```
    pub fn check_format(&self) -> Result<(), FastqError> {
        self.check_header()?;
        self.check_sequence_format()?;
        self.check_separator()?;
        self.check_quality_format()?;
        self.check_equal_seq_and_qual()
    }

    /// Rejects a line feed or trailing carriage return in the complete header.
    pub fn check_header(&self) -> Result<(), FastqError> {
        check_single_line("header", self.header.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the sequence.
    pub fn check_sequence_format(&self) -> Result<(), FastqError> {
        check_single_line("sequence", self.sequence.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return after the separator marker.
    pub fn check_separator(&self) -> Result<(), FastqError> {
        check_single_line("separator", self.separator.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the quality scores.
    pub fn check_quality_format(&self) -> Result<(), FastqError> {
        check_single_line("quality", self.quality.as_bytes()).map_err(FastqError::from)
    }

    /// Checks that the sequence and quality have the same byte length.
    /// A mismatch reports both lengths.
    pub fn check_equal_seq_and_qual(&self) -> Result<(), FastqError> {
        check_equal_seq_and_qual(
            self.sequence.as_bytes().len(),
            self.quality.as_bytes().len(),
        )
        .map_err(FastqError::from)
    }

    /// Checks the sequence against the IUPAC nucleotide alphabet `ACGTURYSWKMBDHVN`.
    /// Scans the sequence without allocating.
    /// Accepts uppercase and lowercase letters. Empty sequences are accepted.
    ///
    /// # Errors
    /// Reports the first invalid byte and its zero-based position in the sequence.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new("r1", "AcUn", "", "!I~I");
    /// field.check_sequence()?;
    /// # Ok::<(), biorill_fastx::error::FastqError>(())
    /// ```
    #[inline]
    pub fn check_sequence(&self) -> Result<(), FastqError> {
        check_fastq_sequence(self.sequence.as_bytes())
    }

    /// Checks that quality bytes are in the Phred+33 range `!` through `~` (33–126).
    /// Scans the quality scores without allocating. Empty quality scores are accepted.
    ///
    /// # Errors
    /// Returns [`FastqError::Quality`] with the first invalid byte and its
    /// zero-based position in the quality scores.
    ///
    /// ```
    /// use biorill_fastx::error::FastqError;
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let mut field = FastqField::new("r1", "ACU", "", "!I~");
    /// field.check_quality()?;
    ///
    /// field.set_quality("! ~");
    /// let error = field.check_quality().unwrap_err();
    /// assert_eq!(error, FastqError::Quality { index: 1, byte: b' ' });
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
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new(
    ///     b"read1".to_vec(), b"AC".to_vec(), Vec::new(), b"12".to_vec(),
    /// );
    /// let slices: FastqField<&[u8]> = field.as_deref();
    /// assert_eq!(*slices.sequence(), b"AC");
    /// ```
    #[inline]
    pub fn as_deref(&self) -> FastqField<&T::Target>
    where
        T: Deref,
    {
        self.as_ref().map_fields(Deref::deref)
    }

    /// Borrows every field as a byte slice without copying its contents.
    ///
    /// # Examples
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new("read1", "AC", "", "12");
    /// let view = field.as_slice_field();
    /// assert_eq!(*view.sequence(), b"AC");
    /// ```
    #[inline]
    pub fn as_slice_field(&self) -> FastqField<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts all fields to owned byte vectors, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new("r1", "AC", "", "12");
    /// let bytes: FastqField<Vec<u8>> = field.into_vec_field();
    /// assert_eq!(bytes.sequence(), b"AC");
    /// ```
    #[inline]
    pub fn into_vec_field(self) -> FastqField<Vec<u8>> {
        self.map_fields(StringBytes::into_bytes)
    }

    /// Converts the fields to boxed byte slices, consuming `self`.
    /// Reuses storage where possible and copies otherwise. Allocations with
    /// spare capacity may be shrunk to fit the fields.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// let field = record.field().into_boxed_field();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn into_boxed_field(self) -> FastqField<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts all fields to [`Bytes`], consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    /// Use [`FastqField::freeze`] to convert `BytesMut` fields without copying.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new("r", "AC", "", "12");
    /// let field = field.into_bytes_field();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// ```
    #[inline]
    #[cfg(feature = "bytes")]
    pub fn into_bytes_field(self) -> FastqField<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts the fields to owned mutable byte buffers, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// let field = record.field().into_bytes_mut_field();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    #[inline]
    #[cfg(feature = "bytes")]
    pub fn into_bytes_mut_field(self) -> FastqField<BytesMut> {
        // Bytes takes ownership of the vector; converting that unique Bytes
        // into BytesMut transfers the allocation without copying its data.
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows all fields as UTF-8 text.
    /// Scans fields for UTF-8 validity where needed, without allocating or copying.
    ///
    /// # Errors
    /// Returns [`FieldUtf8Error`] for the first invalid field.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new(
    ///     b"r1".to_vec(), b"AC".to_vec(), Vec::new(), b"12".to_vec(),
    /// );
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
            header: try_borrow_str("header", &self.header)?,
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
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new(
    ///     b"r1".as_slice(), b"AC", b"", b"12",
    /// );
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
            header: text("header", self.header)?,
            sequence: text("sequence", self.sequence)?,
            separator: text("separator", self.separator)?,
            quality: text("quality", self.quality)?,
        })
    }

    /// Writes the supplied fields with FASTQ markers and LF endings.
    /// Writes all field bytes verbatim, including the complete header.
    /// To validate the fields before writing, call [`Self::check_format`].
    /// If a line's contents end in a carriage return, [`crate::fastq::FastqReader`]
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
        encode::write(
            self.header.as_bytes(),
            b"",
            self.sequence.as_bytes(),
            self.separator.as_bytes(),
            self.quality.as_bytes(),
            writer,
        )
    }

    /// Appends the record to `buf` in the same FASTQ format as [`Self::write`].
    /// Copies the field contents and grows the vector if needed.
    #[inline]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        encode::encode_into_vec(
            self.header.as_bytes(),
            b"",
            self.sequence.as_bytes(),
            self.separator.as_bytes(),
            self.quality.as_bytes(),
            buf,
        )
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
        encode::encode_into_buf(
            self.header.as_bytes(),
            b"",
            self.sequence.as_bytes(),
            self.separator.as_bytes(),
            self.quality.as_bytes(),
            buf,
        )
    }
}

impl<'a, T: StringBytes> From<&'a FastqField<T>> for FastqField<&'a [u8]> {
    /// Borrows the fields as byte slices without allocating or copying.
    /// Replacing fields in the result does not change `field`.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqField;
    ///
    /// let field = FastqField::new("r", "AC", "", "12");
    /// let view: FastqField<&[u8]> = (&field).into();
    /// assert_eq!(*view.sequence(), b"AC");
    /// assert_eq!(view.sequence().as_ptr(), field.sequence().as_ptr());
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
    /// use biorill_fastx::fastq::{FastqField, FastqReader};
    /// use bytes::BytesMut;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let field: FastqField<BytesMut> = reader.bytes_mut_record()?.unwrap().into();
    /// let field = field.freeze();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn freeze(self) -> FastqField<Bytes> {
        self.map_fields(BytesMut::freeze)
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
    /// Formats the supplied fields with FASTQ markers and LF endings.
    /// Keeps the full header verbatim.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "@{}", self.header)?;
        write!(
            formatter,
            "\n{}\n+{}\n{}\n",
            self.sequence, self.separator, self.quality,
        )
    }
}

impl FastqField<Vec<u8>> {
    /// With an empty description, the sequence ID becomes the header through
    /// [`StringBytes::into_bytes`]. Otherwise, copies the ID and description
    /// into a new header with a space between them. The other fields also use
    /// [`StringBytes::into_bytes`].
    pub fn from_parts<T: StringBytes>(parts: FastqParts<T>) -> Self {
        Self::new(
            header::join_vec(parts.seqid, parts.description.as_bytes()),
            parts.sequence.into_bytes(),
            parts.separator.into_bytes(),
            parts.quality.into_bytes(),
        )
    }

    /// Splits the header into owned fields. The sequence ID keeps the original
    /// vector, and a nonempty description is copied into a new vector. Other fields
    /// keep their allocations.
    pub fn into_parts(self) -> FastqParts<Vec<u8>> {
        let (seqid, description) = header::into_components(self.header);
        FastqParts::new(
            seqid,
            description,
            self.sequence,
            self.separator,
            self.quality,
        )
    }
}

impl<T: StringBytes> TryFrom<FastqParts<T>> for FastqField<Vec<u8>> {
    type Error = FastqError;

    /// Checks the parts, then joins them as in [`Self::from_parts`].
    fn try_from(parts: FastqParts<T>) -> Result<Self, Self::Error> {
        parts.check_format()?;
        Ok(Self::from_parts(parts))
    }
}

#[cfg(feature = "bytes")]
impl FastqField<BytesMut> {
    /// Splits the header at the first ASCII space without copying field bytes.
    pub fn into_parts(self) -> FastqParts<BytesMut> {
        let mut seqid = self.header;
        let description = match memchr::memchr(b' ', &seqid) {
            Some(space) => {
                let mut description = seqid.split_off(space);
                description.advance(1);
                description
            }
            None => BytesMut::new(),
        };
        FastqParts::new(
            seqid,
            description,
            self.sequence,
            self.separator,
            self.quality,
        )
    }
}

#[cfg(feature = "bytes")]
impl FastqField<Bytes> {
    /// Splits the header at the first ASCII space without copying field bytes.
    pub fn into_parts(self) -> FastqParts<Bytes> {
        let mut seqid = self.header;
        let description = match memchr::memchr(b' ', &seqid) {
            Some(space) => {
                let mut description = seqid.split_off(space);
                description.advance(1);
                description
            }
            None => Bytes::new(),
        };
        FastqParts::new(
            seqid,
            description,
            self.sequence,
            self.separator,
            self.quality,
        )
    }
}

impl<'a> FastqField<&'a [u8]> {
    /// Splits the header without copying. The parts borrow the original slices.
    pub fn into_parts(self) -> FastqParts<&'a [u8]> {
        let (seqid, description) = header::components(self.header);
        FastqParts::new(
            seqid,
            description,
            self.sequence,
            self.separator,
            self.quality,
        )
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
    use crate::error::FormatError;
    use crate::fastq::FastqReader;

    #[test]
    fn into_parts_reuses_the_sequence_id_and_body_allocations() {
        let field = FastqField::new(
            b"old  note".to_vec(),
            b"AC".to_vec(),
            b"+id".to_vec(),
            b"!!".to_vec(),
        );
        let seqid_pointer = field.header().as_ptr();
        let sequence_pointer = field.sequence().as_ptr();
        let mut parts = field.into_parts();
        assert_eq!(parts.seqid, b"old");
        assert_eq!(parts.description, b" note");
        assert_eq!(parts.seqid.as_ptr(), seqid_pointer);
        parts.set_desc(b"new".to_vec());
        let joined = FastqField::from_parts(parts);
        assert_eq!(joined.header(), b"old new");
        assert_eq!(joined.sequence().as_ptr(), sequence_pointer);
    }

    #[test]
    fn into_boxed_field_reuses_exact_capacity_vectors() {
        let field = vectors(0);
        let pointers = field_pointers(&field);
        let boxed = field.into_boxed_field();
        assert_eq!(field_pointers(&boxed), pointers);
        assert_eq!(boxed.as_slice_field(), sample_field());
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
                shared.as_slice_field(),
                FastqField::new(b"read1 note".as_slice(), b"A\xff", b"read1", b"12")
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
            assert_eq!(mutable.as_slice_field(), sample_field());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn freeze_reuses_split_field_storage() {
        let input = b"@read1 note\r\nA\xff\r\n+read1\r\n12";
        let mut reader = crate::fastq::FastqReader::new(input.as_slice());
        let record = reader.bytes_mut_record().unwrap().unwrap();
        let field: FastqField<BytesMut> = record.into();
        let pointers = field_pointers(&field);
        let frozen: FastqField<Bytes> = field.into();
        drop(reader);
        assert_eq!(field_pointers(&frozen), pointers);
        assert_eq!(
            frozen.as_slice_field(),
            FastqField::new(b"read1 note".as_slice(), b"A\xff", b"read1", b"12")
        );
    }

    #[test]
    fn check_sequence_reports_the_first_invalid_base_without_checking_quality() {
        let field = FastqField::new([255u8].as_slice(), b"AU?X", &[255], b"! I~");
        let error = field.check_sequence().unwrap_err();
        assert_eq!(
            error,
            FastqError::Sequence {
                index: 2,
                byte: b'?'
            }
        );
        assert_eq!(
            error.to_string(),
            "The FASTQ sequence contains an unexpected '?' at byte offset 2."
        );
    }

    #[test]
    fn check_quality_reports_the_first_invalid_score_without_checking_sequence() {
        let field = FastqField::new(
            [255u8].as_slice(),
            b"AU?X",
            &[255],
            &[b'!', b' ', 127, b'~'],
        );
        let error = field.check_quality().unwrap_err();
        assert_eq!(
            error,
            FastqError::Quality {
                index: 1,
                byte: b' '
            }
        );
        assert_eq!(
            error.to_string(),
            "The FASTQ quality field contains an unexpected ' ' at byte offset 1. Quality characters must range from '!' to '~'."
        );
    }

    #[test]
    fn quality_checks_distinguish_a_trailing_cr_from_an_invalid_score() {
        let field = FastqField::new("r", "AC", "", "I\r");
        assert!(matches!(
            field.check_quality_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "quality",
                index: 1
            }))
        ));
        let error = field.check_quality().unwrap_err();
        assert_eq!(
            error,
            FastqError::Quality {
                index: 1,
                byte: b'\r'
            }
        );
    }

    #[test]
    fn as_ref_borrows_each_component_without_copying() {
        let field = FastqField::new(
            String::from("read1 note"),
            String::from("AC"),
            String::new(),
            String::from("12"),
        );
        let borrowed: FastqField<&String> = field.as_ref();
        assert!(std::ptr::eq(borrowed.seqid(), field.seqid()));
        assert!(std::ptr::eq(borrowed.desc(), field.desc()));
        assert!(std::ptr::eq(*borrowed.sequence(), field.sequence()));
        assert!(std::ptr::eq(*borrowed.separator(), field.separator()));
        assert!(std::ptr::eq(*borrowed.quality(), field.quality()));
    }

    #[test]
    fn as_deref_follows_exactly_one_level() {
        let wrap = |text: &str| Rc::new(String::from(text));
        let field = FastqField::new(wrap("read1"), wrap("AC"), wrap(""), wrap("12"));
        let references = field.as_ref();
        let borrowed: FastqField<&Rc<String>> = references.as_deref();
        assert!(std::ptr::eq(*borrowed.sequence(), field.sequence()));
        let dereferenced: FastqField<&String> = field.as_deref();
        assert!(std::ptr::eq(
            *dereferenced.sequence(),
            field.sequence().as_ref()
        ));
        assert_eq!(dereferenced.seqid(), b"read1");
        assert!(dereferenced.desc().is_empty());
        assert_eq!(*dereferenced.sequence(), "AC");
        assert_eq!(*dereferenced.separator(), "");
        assert_eq!(*dereferenced.quality(), "12");
    }

    #[test]
    fn as_slice_field_borrows_binary_fields_through_nested_storage() {
        let wrap = |bytes: &'static [u8]| Rc::new(Arc::new(Box::<[u8]>::from(bytes)));
        for header in [b"read1".as_slice(), b"read1 \xff".as_slice()] {
            let expected = FastqField {
                header,
                ..sample_field()
            };
            let source = FastqField::new(
                wrap(header),
                wrap(expected.sequence),
                wrap(expected.separator),
                wrap(expected.quality),
            );
            let bytes = source.as_slice_field();
            assert_eq!(bytes, expected);
            for (original, borrowed) in [
                (source.seqid(), bytes.seqid()),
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
        for header in [b"read1".as_slice(), b"read1 \xff".as_slice()] {
            let field = {
                let mut source = vectors(0);
                source.set_header(header.to_vec());
                let field = source.as_deref().into_vec_field();
                assert_eq!(field.as_deref(), source.as_deref());
                assert_ne!(field.seqid().as_ptr(), source.seqid().as_ptr());
                field
            };
            assert_eq!(
                field.as_deref(),
                FastqField {
                    header,
                    ..sample_field()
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
        let field = FastqField::new(original.clone(), wrap(b"AC"), wrap(b""), wrap(b"12"));
        let error = field.try_into_string_field().unwrap_err();
        let FieldFromUtf8Error {
            field: name,
            source,
        } = error;
        assert_eq!(name, "header");
        assert!(Rc::ptr_eq(source.get_ref(), &original));
        let recovered: Rc<Arc<Vec<u8>>> = source.into_inner();
        assert!(Rc::ptr_eq(&recovered, &original));
    }

    #[test]
    fn try_str_field_borrows_byte_storage_and_preserves_field_contents() {
        let wrap = |text: &str| text.as_bytes().to_vec();
        for header in ["读1", "读1 说明"] {
            for (sequence, quality) in [("AC", "12"), ("", "")] {
                let bytes = FastqField {
                    header: wrap(header),
                    sequence: wrap(sequence),
                    separator: wrap("read1"),
                    quality: wrap(quality),
                };
                let borrowed = bytes.try_str_field().unwrap();
                let slices = bytes.as_slice_field();
                let from_slices = slices.try_str_field().unwrap();
                assert_eq!(borrowed, from_slices);
                assert_eq!(borrowed.as_slice_field(), slices.clone());
                for text in [&borrowed, &from_slices] {
                    for (text, data) in [
                        (text.seqid(), bytes.seqid()),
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
        for header in ["读1", "读1 说明"] {
            for (sequence, quality) in [("AC", "12"), ("", ""), ("é", "12")] {
                let expected = FastqField {
                    header: String::from(header),
                    sequence: String::from(sequence),
                    separator: String::from("read1"),
                    quality: String::from(quality),
                };
                let owned = {
                    let source = expected.clone();
                    let slices = source.as_slice_field();
                    let owned = slices.try_into_string_field().unwrap();
                    assert_eq!(owned.as_slice_field(), source.as_slice_field());
                    for (copied, original) in [
                        (owned.seqid(), source.seqid()),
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
                assert_eq!(owned, expected);
            }
        }
    }

    #[test]
    fn try_into_string_field_reuses_uniquely_owned_nested_buffers() {
        let wrap = |text: &str| Rc::new(Arc::new(text.as_bytes().to_vec()));
        let field = FastqField::new(wrap("read1 note"), wrap("AC"), wrap("read1"), wrap("12"));
        let original = field_pointers(&field);
        let strings = field.try_into_string_field().unwrap();
        assert_eq!(
            strings.as_deref(),
            FastqField::new("read1 note", "AC", "read1", "12")
        );
        assert_eq!(field_pointers(&strings), original);
    }

    #[test]
    fn text_conversions_report_the_field_containing_invalid_utf8() {
        for (name, invalid, offset) in [
            ("header", b"\xff".as_slice(), 0),
            ("sequence", b"A\xff", 1),
            ("separator", b"\xff", 0),
            ("quality", b"1\xff", 1),
        ] {
            let mut parts = valid_field();
            match name {
                "header" => parts.header = invalid,
                "sequence" => parts.sequence = invalid,
                "separator" => parts.separator = invalid,
                "quality" => parts.quality = invalid,
                _ => unreachable!(),
            }
            let field = parts.into_vec_field();
            let borrowed = field.try_str_field().unwrap_err();
            assert_eq!(borrowed.field, name);
            assert_eq!(borrowed.source.valid_up_to(), offset);

            let owned = field.try_into_string_field().unwrap_err();
            assert_eq!(owned.field, name);
            assert_eq!(owned.source.utf8_error().valid_up_to(), offset);
            assert_eq!(owned.source.into_inner(), invalid);
        }
    }

    #[test]
    fn to_parts_borrows_the_header_components_and_sequence() {
        let field = FastqField::new(
            "read1 note".to_owned(),
            "AC".to_owned(),
            String::new(),
            "12".to_owned(),
        );
        let parts = field.as_parts();
        assert_eq!(parts.seqid.as_ptr(), field.header().as_ptr());
        assert_eq!(
            parts.description.as_ptr(),
            field.header().as_bytes()[6..].as_ptr()
        );
        assert_eq!(parts.sequence.as_ptr(), field.sequence().as_ptr());
    }

    #[test]
    fn sequence_and_quality_setters_accept_boxed_str_storage() {
        let wrap = Box::<str>::from;
        let mut field = FastqField::new(wrap("read1"), wrap("AC"), wrap(""), wrap("12"));
        field.set_sequence(wrap("T"));
        field.set_quality(wrap("3"));
        assert_eq!(field.sequence().as_bytes(), b"T");
        assert_eq!(field.quality().as_bytes(), b"3");
    }

    #[test]
    fn encode_into_vec_reads_shared_str_storage() {
        let wrap = Rc::<str>::from;
        let field = FastqField::new(wrap("read1 note"), wrap("AC"), wrap(""), wrap("12"));
        let mut encoded = Vec::new();
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b"@read1 note\nAC\n+\n12\n");
    }

    #[test]
    fn check_header_accepts_a_title_even_when_the_sequence_spans_two_lines() {
        let field = FastqField::new("r note", "A\nC", "", "!!");
        field.check_header().unwrap();
    }

    #[test]
    fn check_format_reports_a_newline_in_the_header() {
        let field = FastqField::new("r\nnote", "A", "", "!");
        assert!(matches!(
            field.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "header",
                index: 1
            }))
        ));
    }

    #[test]
    fn check_format_rejects_line_feeds_in_sequence_separator_and_quality() {
        let sequence = FastqField::new("r", "AC\n", "", "12");
        assert!(matches!(
            sequence.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "sequence",
                index: 2
            }))
        ));
        let separator = FastqField::new("r", "AC", "+\n", "12");
        assert!(matches!(
            separator.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "separator",
                index: 1
            }))
        ));
        let quality = FastqField::new("r", "AC", "", "1\n");
        assert!(matches!(
            quality.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "quality",
                index: 1
            }))
        ));
    }

    #[test]
    fn check_format_reports_a_trailing_carriage_return_in_each_line() {
        let header = FastqField::new("id\r", "A", "", "!");
        assert!(matches!(
            header.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "header",
                index: 2
            }))
        ));
        let sequence = FastqField::new("id", "A\r", "", "!!");
        assert!(matches!(
            sequence.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "sequence",
                index: 1
            }))
        ));
        let separator = FastqField::new("id", "A", "\r", "!");
        assert!(matches!(
            separator.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "separator",
                index: 0
            }))
        ));
        let quality = FastqField::new("id", "A", "", "\r");
        assert!(matches!(
            quality.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "quality",
                index: 0
            }))
        ));
    }

    #[test]
    fn check_format_accepts_interior_carriage_returns() {
        let field = FastqField::new("a\rb", "A\rC", "x\ry", "!\r!");
        field.check_format().unwrap();
    }

    #[test]
    fn check_format_rejects_unequal_sequence_and_quality_lengths() {
        let mut input = valid_field();
        input.quality = b"1";
        assert!(matches!(
            input.check_format(),
            Err(FastqError::Format(FormatError::LengthMismatch {
                sequence_len: 2,
                quality_len: 1
            }))
        ));
    }

    #[test]
    fn whole_and_split_header_replacements_work_with_fixed_size_storage() {
        let mut field = FastqField::new(*b"read", *b"ACGT", *b"read", *b"1234");
        field.set_header(*b"r\t x");
        let mut parts = field.as_parts();
        parts.set_seqid(b"next");
        assert_eq!(parts.description, b"x");
        assert_eq!(field.header(), b"r\t x");
    }

    #[test]
    fn encoding_a_field_after_replacing_its_seqid_keeps_the_original_description() {
        let mut reader = FastqReader::new(b"@old  original\nAC\n+\n!!\n".as_slice());
        let mut field = reader.vec_field().unwrap().unwrap().into_parts();
        field.set_seqid(b"new".to_vec());
        let expected = b"@new  original\nAC\n+\n!!\n";
        let mut encoded = Vec::new();
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, expected);
        encoded.clear();
        field.write(&mut encoded).unwrap();
        assert_eq!(encoded, expected);
        #[cfg(feature = "bytes")]
        {
            encoded.clear();
            field.encode_into_buf(&mut encoded);
            assert_eq!(encoded, expected);
        }
    }

    #[test]
    fn full_header_validation_keeps_the_original_utf8_error_storage() {
        let field = FastqField::new(b"r\t\xff".to_vec(), vec![b'A'], vec![], vec![b'!']);
        let err = field.try_into_string_field().unwrap_err();
        let FieldFromUtf8Error { field, source } = err;
        assert_eq!(field, "header");
        assert_eq!(source.into_inner(), b"r\t\xff");
    }

    #[test]
    fn lengths_can_be_checked_after_editing_the_fields_independently() {
        let mut field = valid_field();
        field.set_sequence(b"A");
        let mismatch = field.check_equal_seq_and_qual().unwrap_err();
        assert_eq!(
            mismatch,
            FastqError::Format(FormatError::LengthMismatch {
                sequence_len: 1,
                quality_len: 2
            })
        );
        field.set_quality(b"!");
        assert!(field.check_format().is_ok());
    }

    #[test]
    fn writing_edited_fields_preserves_embedded_line_feeds() {
        let mut field = valid_field();
        field.set_sequence(b"A\nC");
        field.set_quality(b"!\n!");
        field.set_separator(b"r\nnote");
        assert!(matches!(
            field.check_sequence_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "sequence",
                index: 1
            }))
        ));
        assert!(matches!(
            field.check_separator(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "separator",
                index: 1
            }))
        ));
        assert!(matches!(
            field.check_quality_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "quality",
                index: 1
            }))
        ));
        let mut output = Vec::new();
        field.write(&mut output).unwrap();
        assert_eq!(output, b"@read1 description\nA\nC\n+r\nnote\n!\n!\n");
    }

    #[test]
    fn setters_replace_borrowed_components() {
        let mut field = valid_field();
        field.set_sequence(b"GT");
        assert_eq!(*field.sequence(), b"GT");
        assert_eq!(*field.quality(), b"12");
        field.set_quality(b"34");
        assert_eq!(*field.quality(), b"34");
        assert_eq!(*field.sequence(), b"GT");
        field.set_header(b"updated changed".as_slice());
        field.set_separator(b"updated");
        field.set_sequence(b"C");
        field.set_quality(b"2");
        assert_eq!(
            field,
            FastqField::new(b"updated changed".as_slice(), b"C", b"updated", b"2",)
        );
    }

    #[test]
    fn set_methods_accept_owned_components_and_equal_length_empty_sequence_quality() {
        let mut field = FastqField {
            header: b"read1 description".to_vec(),
            sequence: b"AC".to_vec(),
            separator: b"read1".to_vec(),
            quality: b"12".to_vec(),
        };
        field.set_header(Vec::new());
        field.set_separator(b"".to_vec());
        let sequence = "é".as_bytes().to_vec();
        let sequence_pointer = sequence.as_ptr();
        field.set_sequence(sequence);
        assert_eq!(field.sequence().as_ptr(), sequence_pointer);
        assert_eq!(field.quality(), b"12");
        let quality = b"34".to_vec();
        let quality_pointer = quality.as_ptr();
        field.set_quality(quality);
        assert_eq!(field.quality().as_ptr(), quality_pointer);
        assert_eq!(field.sequence(), "é".as_bytes());
        field.set_sequence(Vec::new());
        field.set_quality(Vec::new());
        assert_eq!(
            field.as_slice_field(),
            FastqField::new(b"".as_slice(), b"", b"", b"")
        );
    }

    #[test]
    fn separator_content_is_retained_without_trimming_or_inserting_a_marker() {
        for separator in [b"".as_slice(), b"read1", b"+read1", b"++", b" \tread1 \t"] {
            let input = FastqField::new(b"read1".as_slice(), b"AC", separator, b"12");
            assert_eq!(input.separator, separator);
            let field = input.clone();
            assert_eq!(*field.separator(), separator);
            assert_eq!(field.separator().as_ptr(), separator.as_ptr());
            assert_eq!(field, input);

            let mut field = valid_field();
            field.set_separator(separator);
            assert_eq!(*field.separator(), separator);
            assert_eq!(field.separator().as_ptr(), separator.as_ptr());
        }
    }

    #[test]
    fn display_formats_descriptions_and_empty_fields() {
        for (input, expected) in [
            (FastqField::new("r", "AC", "", "12"), "@r\nAC\n+\n12\n"),
            (FastqField::new("r  ", "AC", "", "12"), "@r  \nAC\n+\n12\n"),
            (
                FastqField::new("r 说明", "AC", "r", "12"),
                "@r 说明\nAC\n+r\n12\n",
            ),
            (FastqField::new("", "", "", ""), "@\n\n+\n\n"),
            (FastqField::new("  ", "", "", ""), "@  \n\n+\n\n"),
        ] {
            let field = input;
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

        let field = FastqField {
            header: "read1 说明",
            sequence: "AC",
            separator: "read1",
            quality: "12",
        };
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
        for (header, expected) in [
            (
                b"read1".as_slice(),
                b"@read1\nA\xff\n++read1\n12\n".as_slice(),
            ),
            (b"read1  ".as_slice(), b"@read1  \nA\xff\n++read1\n12\n"),
            (
                b"read1 note".as_slice(),
                b"@read1 note\nA\xff\n++read1\n12\n",
            ),
        ] {
            let field = FastqField::new(header, b"A\xff", b"+read1", b"12");
            let mut encoded = Vec::new();
            field.encode_into_vec(&mut encoded);
            assert_eq!(encoded, expected);
        }
    }

    #[test]
    fn encode_into_vec_appends_without_reallocating_when_capacity_is_available() {
        let field = FastqField::new("r", "AC", "", "12");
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
        for (header, expected) in [
            (
                b"read1".as_slice(),
                b"@read1\nA\xff\n++read1\n12\n".as_slice(),
            ),
            (b"read1  ".as_slice(), b"@read1  \nA\xff\n++read1\n12\n"),
            (
                b"read1 note".as_slice(),
                b"@read1 note\nA\xff\n++read1\n12\n",
            ),
        ] {
            let field = FastqField::new(header, b"A\xff", b"+read1", b"12");
            let mut output = b"prefix".to_vec();
            let writer: &mut dyn io::Write = &mut output;
            field.write(writer).unwrap();
            assert_eq!(output, [b"prefix".as_slice(), expected].concat());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_appends_to_growable_buffers() {
        for (header, expected) in [
            (
                b"read1".as_slice(),
                b"@read1\nA\xff\n++read1\n12\n".as_slice(),
            ),
            (b"read1  ".as_slice(), b"@read1  \nA\xff\n++read1\n12\n"),
            (
                b"read1 note".as_slice(),
                b"@read1 note\nA\xff\n++read1\n12\n",
            ),
        ] {
            let field = FastqField::new(header, b"A\xff", b"+read1", b"12");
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
        let field = FastqField::new("r", "AC", "", "12");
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
        let field = FastqField::new("r", "AC", "", "12");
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
        let field = FastqField::new("r", "AC", "", "12");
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
        let field = FastqField::new("r", "AC", "", "12");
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

        let field = FastqField::new("r note", "AC", "r", "12");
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
        let field = FastqField::new("r", "AC", "", "12");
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
        let field = FastqField::new(
            wrap(b"read1 note"),
            wrap(b"A\xff"),
            wrap(b"read1"),
            wrap(b"12"),
        );
        let pointers = field_pointers(&field);
        let owned = field.into_vec_field();
        assert_eq!(field_pointers(&owned), pointers);
        assert_eq!(
            owned.as_slice_field(),
            FastqField::new(b"read1 note".as_slice(), b"A\xff", b"read1", b"12",)
        );
    }

    fn field_pointers<T: StringBytes>(field: &FastqField<T>) -> FastqField<*const u8> {
        FastqField {
            header: field.header().as_bytes().as_ptr(),
            sequence: field.sequence().as_bytes().as_ptr(),
            separator: field.separator().as_bytes().as_ptr(),
            quality: field.quality().as_bytes().as_ptr(),
        }
    }

    fn valid_field() -> FastqField<&'static [u8]> {
        FastqField {
            header: b"read1 description".as_slice(),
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
        FastqField {
            header: allocate(b"read1 note"),
            sequence: allocate(b"A\xff"),
            separator: allocate(b"read1"),
            quality: allocate(b"12"),
        }
    }

    fn sample_field() -> FastqField<&'static [u8]> {
        FastqField {
            header: b"read1 note".as_slice(),
            sequence: b"A\xff",
            separator: b"read1",
            quality: b"12",
        }
    }
}
