use std::fmt;
use std::io::{self, Write};
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{BufMut, Bytes, BytesMut};
use memchr::{memchr, memchr2};
use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};
use thiserror::Error;

use super::parts::FastqParts;
use super::record::FastqRecord;
use crate::domain::validation::{check_quality, check_sequence};

/// A FASTQ record with individually editable fields.
///
/// Create a record from [`FastqParts`] with [`Self::try_from`], then use the
/// `set_*` methods to replace fields. These operations scan for forbidden
/// delimiters and check that sequence and quality byte lengths match.
/// Use [`Self::check_sequence`] and [`Self::check_quality`] for optional
/// nucleotide and quality-character checks.
///
/// Fields can use any storage supported by [`StringBytes`].
///
/// # Examples
///
/// ```
/// use biorill_fastx::{FastqField, FastqParts};
///
/// let mut field = FastqField::try_from(FastqParts::new("read1", None, "AC", "", "12"))?;
/// field.set_description(Some("UMI:AC"))?;
/// field.set_sequence_and_quality("C", "2")?;
/// assert_eq!(field.to_string(), "@read1 UMI:AC\nC\n+\n2\n");
/// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqField<T> {
    id: T,
    description: Option<T>,
    sequence: T,
    separator: T,
    quality: T,
}

impl<T> FastqField<T> {
    /// Returns the identifier, excluding the leading `@` and description.
    pub fn id(&self) -> &T {
        &self.id
    }

    /// Returns the description, excluding the first space or tab after the identifier.
    /// Additional leading whitespace is part of the description.
    pub fn description(&self) -> Option<&T> {
        self.description.as_ref()
    }

    /// Returns the sequence.
    pub fn sequence(&self) -> &T {
        &self.sequence
    }

    /// Returns the content after the separator line's `+`. A bare `+` line has empty content.
    pub fn separator(&self) -> &T {
        &self.separator
    }

    /// Returns the quality scores, one byte per sequence byte.
    pub fn quality(&self) -> &T {
        &self.quality
    }

    /// Borrows each field, returning `FastqField<&T>`.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     String::from("read1"),
    ///     Some(String::from("note")),
    ///     String::from("AC"),
    ///     String::from(""),
    ///     String::from("12"),
    /// ))?;
    /// let borrowed: FastqField<&String> = field.as_ref();
    /// assert_eq!(*borrowed.id(), "read1");
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    pub fn as_ref(&self) -> FastqField<&T> {
        FastqField {
            id: &self.id,
            description: self.description.as_ref(),
            sequence: &self.sequence,
            separator: &self.separator,
            quality: &self.quality,
        }
    }

    /// Returns the fields as editable [`FastqParts`], consuming `self`.
    pub fn into_parts(self) -> FastqParts<T> {
        FastqParts {
            id: self.id,
            description: self.description,
            sequence: self.sequence,
            separator: self.separator,
            quality: self.quality,
        }
    }

    /// Map the components without validating the result.
    ///
    /// # Safety
    /// Every call to `map` must preserve the input component's validated byte sequence.
    unsafe fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastqField<U> {
        FastqField {
            id: map(self.id),
            description: self.description.map(&map),
            sequence: map(self.sequence),
            separator: map(self.separator),
            quality: map(self.quality),
        }
    }

    /// Map the components, stopping at the first error, without validating the result.
    ///
    /// # Safety
    /// Every successful call to `map` must preserve the input component's
    /// validated byte sequence.
    unsafe fn try_map_fields<U, E>(
        self,
        map: impl Fn(&'static str, T) -> Result<U, E>,
    ) -> Result<FastqField<U>, E> {
        Ok(FastqField {
            id: map("identifier", self.id)?,
            description: self
                .description
                .map(|value| map("description", value))
                .transpose()?,
            sequence: map("sequence", self.sequence)?,
            separator: map("separator", self.separator)?,
            quality: map("quality", self.quality)?,
        })
    }
}

impl<T: StringBytes> FastqField<T> {
    /// Checks the sequence against the IUPAC nucleotide alphabet `ACGTURYSWKMBDHVN`.
    /// Scans the sequence without allocating.
    /// Accepts uppercase and lowercase letters. Empty sequences are accepted.
    ///
    /// # Errors
    /// Returns [`FastqFieldError::InvalidSequence`] with the first invalid byte and
    /// its zero-based position in the sequence.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new("r1", None, "AcUn", "", "!I~I"))?;
    /// field.check_sequence()?;
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    pub fn check_sequence(&self) -> Result<(), FastqFieldError<T>> {
        let sequence = self.sequence.as_bytes();
        match check_sequence(sequence) {
            Some(offset) => Err(FastqFieldError::InvalidSequence {
                index: offset,
                // SAFETY: check_sequence delegates to Shufti::mismatch, whose
                // returned index identifies a byte within this sequence slice.
                byte: unsafe { *sequence.get_unchecked(offset) },
            }),
            None => Ok(()),
        }
    }

    /// Checks that quality bytes are in the Phred+33 range `!` through `~` (33–126).
    /// Scans the quality scores without allocating. Empty quality scores are accepted.
    ///
    /// # Errors
    /// Returns [`FastqFieldError::InvalidQuality`] with the first invalid byte and
    /// its zero-based position in the quality scores.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqFieldError, FastqParts};
    ///
    /// let mut field = FastqField::try_from(FastqParts::new("r1", None, "ACU", "", "!I~"))?;
    /// field.check_quality()?;
    ///
    /// field.set_quality("! ~")?;
    /// assert!(matches!(
    ///     field.check_quality(),
    ///     Err(FastqFieldError::InvalidQuality { index: 1, byte: b' ' })
    /// ));
    /// # Ok::<(), FastqFieldError<_>>(())
    /// ```
    pub fn check_quality(&self) -> Result<(), FastqFieldError<T>> {
        let quality = self.quality.as_bytes();
        match check_quality(quality) {
            Some(offset) => Err(FastqFieldError::InvalidQuality {
                index: offset,
                // SAFETY: check_quality returns an index within this quality
                // slice; its kernels exclude padding and map block offsets
                // back to input positions before returning.
                byte: unsafe { *quality.get_unchecked(offset) },
            }),
            None => Ok(()),
        }
    }

    /// Borrows each field through [`Deref`].
    /// For example, `FastqField<Vec<u8>>` becomes `FastqField<&[u8]>`.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     b"read1".to_vec(), None, b"AC".to_vec(), Vec::new(), b"12".to_vec(),
    /// ))?;
    /// let slices: FastqField<&[u8]> = field.as_deref();
    /// assert_eq!(*slices.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    pub fn as_deref(&self) -> FastqField<&T::Target>
    where
        T: Deref,
    {
        // SAFETY: StringBytes guarantees that Deref::Target implements StringBytes
        // and exposes the same byte slice, preserving each component's validated bytes.
        unsafe { self.as_ref().map_fields(Deref::deref) }
    }

    /// Borrows all fields as byte slices.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     "read1", None, "AC", "", "12",
    /// ))?;
    /// let view = field.byte_view();
    /// assert_eq!(*view.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    pub fn byte_view(&self) -> FastqField<&[u8]> {
        // SAFETY: StringBytes::as_bytes exposes each component's validated bytes.
        unsafe { self.as_ref().map_fields(T::as_bytes) }
    }

    /// Converts all fields to owned byte vectors, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new("r1", None, "AC", "", "12"))?;
    /// let bytes: FastqField<Vec<u8>> = field.into_field_vec();
    /// assert_eq!(bytes.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    #[inline(always)]
    pub fn into_field_vec(self) -> FastqField<Vec<u8>> {
        // Convert the two payloads together before handling the optional description.
        FastqField {
            sequence: self.sequence.into_bytes(),
            quality: self.quality.into_bytes(),
            id: self.id.into_bytes(),
            description: self.description.map(StringBytes::into_bytes),
            separator: self.separator.into_bytes(),
        }
    }

    /// Converts the fields to boxed byte slices, consuming `self`.
    /// Reuses storage where possible and copies otherwise. Allocations with
    /// spare capacity may be shrunk to fit the fields.
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_view()?.unwrap();
    /// let field = record.field().into_field_boxed();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn into_field_boxed(self) -> FastqField<Box<[u8]>> {
        // SAFETY: StringBytes::into_bytes and Vec::into_boxed_slice preserve
        // each component's bytes while transferring ownership.
        unsafe { self.map_fields(|value| value.into_bytes().into_boxed_slice()) }
    }

    /// Converts all fields to [`Bytes`], consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    /// Use [`FastqField::freeze`] to convert `BytesMut` fields without copying.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new("r", None, "AC", "", "12"))?;
    /// let field = field.into_field_bytes();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    #[cfg(feature = "bytes")]
    pub fn into_field_bytes(self) -> FastqField<Bytes> {
        // SAFETY: StringBytes::into_bytes preserves each component's validated
        // bytes, and Bytes::from takes the vector without changing its contents.
        unsafe { self.map_fields(|value| Bytes::from(value.into_bytes())) }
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
    /// let record = reader.record_view()?.unwrap();
    /// let field = record.field().into_field_bytes_mut();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    #[cfg(feature = "bytes")]
    pub fn into_field_bytes_mut(self) -> FastqField<BytesMut> {
        // Bytes takes ownership of the vector; converting that unique Bytes
        // into BytesMut transfers the allocation without copying its data.
        // SAFETY: StringBytes::into_bytes and both bytes conversions preserve
        // each component's validated byte sequence.
        unsafe { self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes()))) }
    }

    /// Borrows all fields as UTF-8 text.
    /// Scans fields for UTF-8 validity where needed, without allocating or copying.
    ///
    /// # Errors
    /// Returns [`FastqFieldError::Utf8Error`] for the first invalid field.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     b"r1".to_vec(), None, b"AC".to_vec(), Vec::new(), b"12".to_vec(),
    /// ))?;
    /// let text = field.try_str_view()?;
    /// assert_eq!(*text.sequence(), "AC");
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    pub fn try_str_view(&self) -> Result<FastqField<&str>, FastqFieldError<T>> {
        // SAFETY: Successful StringBytes text views preserve the input bytes.
        unsafe {
            self.as_ref().try_map_fields(|field, value| {
                T::try_borrow_str(value)
                    .map_err(|source| FastqFieldError::Utf8Error { field, source })
            })
        }
    }

    /// Converts all fields to owned strings, consuming `self` and checking UTF-8 where needed.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::try_into_string`] for the costs of each storage type.
    ///
    /// # Errors
    /// Returns [`FastqFieldError::FromUtf8Error`] for the first invalid field,
    /// retaining its name and original storage without copying or converting it.
    /// Recover that storage with [`FromUtf8Error::into_inner`]. The other fields
    /// are dropped.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new(
    ///     b"r1".as_slice(), None, b"AC", b"", b"12",
    /// ))?;
    /// let text: FastqField<String> = field.try_into_field_string()?;
    /// assert_eq!(text.sequence(), "AC");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_into_field_string(self) -> Result<FastqField<String>, FastqFieldError<T>> {
        // SAFETY: Successful StringBytes::try_into_string conversions preserve the input bytes.
        unsafe {
            self.try_map_fields(|field, value| {
                value
                    .try_into_string()
                    .map_err(|source| FastqFieldError::FromUtf8Error { field, source })
            })
        }
    }

    /// Replaces the identifier. Supply only the name, without `@` or a description.
    ///
    /// # Errors
    /// Returns [`FastqFieldError`] without changing the fields if `id` contains
    /// LF, a space, or a tab.
    pub fn set_id(&mut self, id: T) -> Result<(), FastqFieldError<T>> {
        validate_line("identifier", id.as_bytes())?;
        validate_id_delimiters(id.as_bytes())?;
        self.id = id;
        Ok(())
    }

    /// Replaces the description, or removes it with `None`.
    ///
    /// # Errors
    /// Returns [`FastqFieldError::LineFeed`] without changing the fields if the
    /// description contains LF.
    pub fn set_description(&mut self, description: Option<T>) -> Result<(), FastqFieldError<T>> {
        if let Some(description) = &description {
            validate_line("description", description.as_bytes())?;
        }
        self.description = description;
        Ok(())
    }

    /// Replaces the content after the separator line's `+`.
    /// Use an empty value for a bare `+` line. The supplied content is kept as-is.
    ///
    /// # Errors
    /// Returns [`FastqFieldError::LineFeed`] without changing the fields if the
    /// separator content contains LF.
    pub fn set_separator(&mut self, separator: T) -> Result<(), FastqFieldError<T>> {
        validate_line("separator", separator.as_bytes())?;
        self.separator = separator;
        Ok(())
    }

    /// Replaces the sequence, keeping its current byte length.
    /// To change both lengths, use [`Self::set_sequence_and_quality`].
    ///
    /// # Errors
    /// Returns [`FastqFieldError`] without changing the fields if the sequence
    /// contains LF or its byte length differs from the current quality length.
    pub fn set_sequence(&mut self, sequence: T) -> Result<(), FastqFieldError<T>> {
        validate_line("sequence", sequence.as_bytes())?;
        validate_lengths(sequence.as_bytes(), self.quality.as_bytes())?;
        self.sequence = sequence;
        Ok(())
    }

    /// Replaces the quality scores, keeping their current byte length.
    /// To change both lengths, use [`Self::set_sequence_and_quality`].
    ///
    /// # Errors
    /// Returns [`FastqFieldError`] without changing the fields if the quality
    /// contains LF or its byte length differs from the current sequence length.
    pub fn set_quality(&mut self, quality: T) -> Result<(), FastqFieldError<T>> {
        validate_line("quality", quality.as_bytes())?;
        validate_lengths(self.sequence.as_bytes(), quality.as_bytes())?;
        self.quality = quality;
        Ok(())
    }

    /// Replaces both the sequence and quality scores, allowing their length to change.
    /// The new values must have equal byte lengths; both may be empty.
    ///
    /// # Errors
    /// Returns [`FastqFieldError`] without changing either field if a replacement
    /// contains LF or the replacement lengths differ.
    pub fn set_sequence_and_quality(
        &mut self,
        sequence: T,
        quality: T,
    ) -> Result<(), FastqFieldError<T>> {
        validate_line("sequence", sequence.as_bytes())?;
        validate_line("quality", quality.as_bytes())?;
        validate_lengths(sequence.as_bytes(), quality.as_bytes())?;
        self.sequence = sequence;
        self.quality = quality;
        Ok(())
    }

    /// Writes the record as four LF-terminated FASTQ lines.
    /// A present description follows the identifier, separated by one space.
    /// Field contents are written as-is, including non-UTF-8 bytes.
    ///
    /// # Errors
    /// Returns the writer's error if the fields cannot be written in full.
    /// A prefix may already have been written.
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        writer.write_all(b"@")?;
        writer.write_all(self.id.as_bytes())?;
        if let Some(description) = &self.description {
            writer.write_all(b" ")?;
            writer.write_all(description.as_bytes())?;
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
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        let amt = self.id.as_bytes().len()
            + self
                .description
                .as_ref()
                .map_or(0, |desc| desc.as_bytes().len() + 1)
            + self.sequence.as_bytes().len()
            + self.separator.as_bytes().len()
            + self.quality.as_bytes().len()
            + 6;
        buf.reserve(amt);
        buf.push(b'@');
        buf.extend_from_slice(self.id.as_bytes());
        if let Some(description) = &self.description {
            buf.push(b' ');
            buf.extend_from_slice(description.as_bytes());
        }
        buf.push(b'\n');
        buf.extend_from_slice(self.sequence.as_bytes());
        buf.extend_from_slice(b"\n+");
        buf.extend_from_slice(self.separator.as_bytes());
        buf.push(b'\n');
        buf.extend_from_slice(self.quality.as_bytes());
        buf.push(b'\n');
    }

    /// Appends the record to `buf` in the same FASTQ format as [`Self::write`].
    /// Copies the field contents into the buffer.
    ///
    /// Available with the `bytes` feature.
    ///
    /// # Panics
    /// Panics if `buf` cannot accept the fields. A prefix may already have been appended.
    #[cfg(feature = "bytes")]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        buf.put_slice(b"@");
        buf.put_slice(self.id.as_bytes());
        if let Some(description) = &self.description {
            buf.put_slice(b" ");
            buf.put_slice(description.as_bytes());
        }
        buf.put_slice(b"\n");
        buf.put_slice(self.sequence.as_bytes());
        buf.put_slice(b"\n+");
        buf.put_slice(self.separator.as_bytes());
        buf.put_slice(b"\n");
        buf.put_slice(self.quality.as_bytes());
        buf.put_slice(b"\n");
    }

    /// Assembles validated field contents without scanning or copying them.
    ///
    /// # Safety
    /// No component may contain LF, the identifier must contain neither a space
    /// nor a tab, and the sequence and quality must have equal byte lengths.
    pub(crate) unsafe fn from_parsed(parts: FastqParts<T>) -> Self {
        Self {
            id: parts.id,
            description: parts.description,
            sequence: parts.sequence,
            separator: parts.separator,
            quality: parts.quality,
        }
    }
}

impl FastqField<Vec<u8>> {
    /// Consumes a record and copies its fields into separate byte vectors.
    /// Excludes FASTQ markers and line endings without revalidating the fields.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r note\r\nAC\r\n+r\r\n12\r\n".as_slice());
    /// let record = reader.record_view()?.unwrap();
    /// let field = FastqField::<Vec<u8>>::from_record(record);
    /// drop(reader);
    /// assert_eq!(field.id(), b"r");
    /// assert_eq!(field.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn from_record<T: StringBytes>(record: FastqRecord<T>) -> Self {
        record.field().into_field_vec()
    }
}

impl<T: StringBytes> From<FastqRecord<T>> for FastqField<Vec<u8>> {
    /// Consumes a record and copies its fields into separate byte vectors.
    /// Uses the same conversion as [`Self::from_record`].
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let field: FastqField<Vec<u8>> = reader.record_vec()?.unwrap().into();
    /// assert_eq!(field.id(), b"r");
    /// assert_eq!(field.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    fn from(record: FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a> FastqField<&'a [u8]> {
    /// Borrows the record's fields as byte slices without allocating or copying.
    /// Replacing fields in the result does not change `record`.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_vec()?.unwrap();
    /// let field = FastqField::<&[u8]>::from_record(&record);
    /// assert_eq!(*field.sequence(), b"AC");
    /// assert_eq!(field.sequence().as_ptr(), record.sequence().as_ptr());
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn from_record<T: StringBytes>(record: &'a FastqRecord<T>) -> Self {
        // The record already validates these ranges and fields. StringBytes
        // keeps the borrowed bytes unchanged through shared access.
        Self {
            id: record.id(),
            description: record.description(),
            sequence: record.sequence(),
            separator: record.separator(),
            quality: record.quality(),
        }
    }
}

impl<'a, T: StringBytes> From<&'a FastqRecord<T>> for FastqField<&'a [u8]> {
    /// Borrows the record's fields as byte slices.
    /// Replacing fields in the result does not change the source record.
    fn from(record: &'a FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

impl<'a, T: StringBytes> From<&'a FastqField<T>> for FastqField<&'a [u8]> {
    /// Borrows the fields as byte slices without allocating or copying.
    /// Replacing fields in the result does not change `field`.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts};
    ///
    /// let field = FastqField::try_from(FastqParts::new("r", None, "AC", "", "12"))?;
    /// let view: FastqField<&[u8]> = (&field).into();
    /// assert_eq!(*view.sequence(), b"AC");
    /// assert_eq!(view.sequence().as_ptr(), field.sequence().as_ptr());
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    fn from(field: &'a FastqField<T>) -> Self {
        field.byte_view()
    }
}

impl<'a> From<FastqRecord<&'a [u8]>> for FastqField<&'a [u8]> {
    /// Takes the fields from a borrowed record without copying or revalidating them.
    /// The fields retain the lifetime of the original byte slice.
    fn from(record: FastqRecord<&'a [u8]>) -> Self {
        let (buf, ranges) = record.into_parts();
        // SAFETY: the record's ranges are in bounds and select validated fields.
        // Moving its borrowed buffer preserves both the bytes and their lifetime.
        let slice = |range| unsafe { buf.get_unchecked(range) };
        Self {
            id: slice(ranges.id),
            description: ranges.description.map(slice),
            sequence: slice(ranges.sequence),
            separator: slice(ranges.separator),
            quality: slice(ranges.quality),
        }
    }
}

#[cfg(feature = "bytes")]
impl FastqField<Bytes> {
    /// Consumes the record and returns fields that share owned byte storage.
    ///
    /// Reuses a `Vec<u8>` or `String` buffer without copying its bytes. Other
    /// storage follows [`StringBytes::into_bytes`]. Sharing the storage may
    /// allocate; keeping any nonempty field keeps the complete buffer alive.
    /// For a record already stored in [`Bytes`], use [`FastqRecord::slice_field`]
    /// to share its bytes directly.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqReader};
    /// use bytes::Bytes;
    ///
    /// let field = {
    ///     let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    ///     FastqField::<Bytes>::from_record(reader.record_vec()?.unwrap())
    /// };
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn from_record<T: StringBytes>(record: FastqRecord<T>) -> Self {
        record.into_record_bytes().slice_field()
    }
}

#[cfg(feature = "bytes")]
impl<T: StringBytes> From<FastqRecord<T>> for FastqField<Bytes> {
    /// Consumes the record and returns fields that share owned byte storage.
    /// Reuse and copying follow [`Self::from_record`].
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqReader};
    /// use bytes::Bytes;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let field: FastqField<Bytes> = reader.record_vec()?.unwrap().into();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    fn from(record: FastqRecord<T>) -> Self {
        Self::from_record(record)
    }
}

#[cfg(feature = "bytes")]
impl FastqField<BytesMut> {
    /// Consumes a record and splits its storage into mutable fields.
    /// Does not copy field bytes or revalidate them. Splitting may allocate.
    /// See [`FastqRecord::split_field`].
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqReader};
    /// use bytes::BytesMut;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let field = FastqField::<BytesMut>::from_record(reader.record_bytes()?.unwrap());
    /// drop(reader);
    /// assert_eq!(field.id().as_ref(), b"r");
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn from_record(record: FastqRecord<BytesMut>) -> Self {
        record.split_field()
    }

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
    /// let field: FastqField<BytesMut> = reader.record_bytes()?.unwrap().into();
    /// let field = field.freeze();
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn freeze(self) -> FastqField<Bytes> {
        // SAFETY: BytesMut::freeze preserves each field's validated bytes.
        unsafe { self.map_fields(BytesMut::freeze) }
    }
}

#[cfg(feature = "bytes")]
impl From<FastqRecord<BytesMut>> for FastqField<BytesMut> {
    /// Consumes a record and splits its storage into mutable fields.
    /// Does not copy field bytes. Splitting may allocate.
    /// See [`Self::from_record`].
    fn from(record: FastqRecord<BytesMut>) -> Self {
        Self::from_record(record)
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

impl<T: fmt::Display> fmt::Display for FastqField<T> {
    /// Formats the fields as four LF-terminated FASTQ lines.
    /// Uses each field's [`fmt::Display`] implementation, with a space before any description.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "@{}", self.id)?;
        if let Some(description) = &self.description {
            write!(formatter, " {description}")?;
        }
        write!(
            formatter,
            "\n{}\n+{}\n{}\n",
            self.sequence, self.separator, self.quality,
        )
    }
}

impl<T: StringBytes> TryFrom<FastqParts<T>> for FastqField<T> {
    type Error = FastqFieldError<T>;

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
    /// Returns [`FastqFieldError`] if a field contains LF, the identifier contains
    /// a space or tab, or the sequence and quality have different byte lengths.
    fn try_from(parts: FastqParts<T>) -> Result<Self, Self::Error> {
        // Validate borrowed bytes, then move the original components unchanged.
        // StringBytes keeps their byte views stable while the fields own them.
        let byte_parts = FastqParts::new(
            parts.id.as_bytes(),
            parts.description.as_ref().map(StringBytes::as_bytes),
            parts.sequence.as_bytes(),
            parts.separator.as_bytes(),
            parts.quality.as_bytes(),
        );
        for (field, bytes) in [
            ("identifier", byte_parts.id),
            ("description", byte_parts.description.unwrap_or_default()),
            ("sequence", byte_parts.sequence),
            ("separator", byte_parts.separator),
            ("quality", byte_parts.quality),
        ] {
            validate_line(field, bytes)?;
        }
        validate_id_delimiters(byte_parts.id)?;
        validate_lengths(byte_parts.sequence, byte_parts.quality)?;

        Ok(Self {
            id: parts.id,
            description: parts.description,
            sequence: parts.sequence,
            separator: parts.separator,
            quality: parts.quality,
        })
    }
}

fn validate_line<T: StringBytes>(
    field: &'static str,
    bytes: &[u8],
) -> Result<(), FastqFieldError<T>> {
    if memchr(b'\n', bytes).is_some() {
        return Err(FastqFieldError::LineFeed { field });
    }
    Ok(())
}

fn validate_id_delimiters<T: StringBytes>(id: &[u8]) -> Result<(), FastqFieldError<T>> {
    if memchr2(b' ', b'\t', id).is_some() {
        return Err(FastqFieldError::InvalidId);
    }
    Ok(())
}

fn validate_lengths<T: StringBytes>(
    sequence: &[u8],
    quality: &[u8],
) -> Result<(), FastqFieldError<T>> {
    if sequence.len() != quality.len() {
        return Err(LengthMismatch {
            seq: sequence.len(),
            qual: quality.len(),
        }
        .into());
    }
    Ok(())
}

/// Sequence and quality have different byte lengths.
#[derive(Debug, Error)]
#[error("sequence and quality lengths do not match ({seq} vs {qual})")]
pub struct LengthMismatch {
    /// The sequence byte length.
    seq: usize,
    /// The quality byte length.
    qual: usize,
}

impl LengthMismatch {
    /// Returns the sequence length in bytes.
    pub fn seq(&self) -> usize {
        self.seq
    }

    /// Returns the quality length in bytes.
    pub fn qual(&self) -> usize {
        self.qual
    }
}

/// FASTQ fields could not be validated or converted to text.
///
/// `T` is the original storage retained by an owned UTF-8 conversion error.
/// Its error source is the UTF-8 validation error, including when `T` borrows data.
pub enum FastqFieldError<T: StringBytes> {
    /// A field contains an LF byte that would introduce another record line.
    LineFeed { field: &'static str },
    /// An identifier contains a FASTQ header delimiter.
    InvalidId,
    /// Sequence and quality byte lengths differ.
    LengthMismatch(LengthMismatch),
    /// The sequence contains a byte outside the accepted nucleotide alphabet.
    InvalidSequence {
        /// Zero-based byte position in the sequence.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// A quality byte is outside the Phred+33 range `!` through `~` (33–126).
    InvalidQuality {
        /// Zero-based byte position in the quality scores.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// A field cannot be converted to UTF-8 text.
    FromUtf8Error {
        /// The field containing invalid UTF-8.
        field: &'static str,
        /// The UTF-8 error and the field's original storage.
        source: FromUtf8Error<T>,
    },
    /// A borrowed field cannot be viewed as UTF-8 text.
    Utf8Error {
        /// The field containing invalid UTF-8.
        field: &'static str,
        /// The UTF-8 validation error.
        source: Utf8Error,
    },
}

impl<T: StringBytes> fmt::Debug for FastqFieldError<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LineFeed { field } => f.debug_struct("LineFeed").field("field", field).finish(),
            Self::InvalidId => f.write_str("InvalidId"),
            Self::LengthMismatch(source) => f.debug_tuple("LengthMismatch").field(source).finish(),
            Self::InvalidSequence { index, byte } => f
                .debug_struct("InvalidSequence")
                .field("index", index)
                .field("byte", byte)
                .finish(),
            Self::InvalidQuality { index, byte } => f
                .debug_struct("InvalidQuality")
                .field("index", index)
                .field("byte", byte)
                .finish(),
            Self::FromUtf8Error { field, source } => f
                .debug_struct("FromUtf8Error")
                .field("field", field)
                .field("source", source)
                .finish(),
            Self::Utf8Error { field, source } => f
                .debug_struct("Utf8Error")
                .field("field", field)
                .field("source", source)
                .finish(),
        }
    }
}

impl<T: StringBytes> fmt::Display for FastqFieldError<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LineFeed { field } => write!(f, "FASTQ {field} contains a line feed"),
            Self::InvalidId => f.write_str("FASTQ identifier contains a space or tab"),
            Self::LengthMismatch(source) => fmt::Display::fmt(source, f),
            Self::InvalidSequence { index, byte } => {
                write!(
                    f,
                    "invalid FASTQ sequence byte {byte:#04x} at position {index}"
                )
            }
            Self::InvalidQuality { index, byte } => {
                write!(
                    f,
                    "invalid FASTQ quality byte {byte:#04x} at position {index}"
                )
            }
            Self::FromUtf8Error { field, source } => {
                write!(f, "FASTQ {field} contains invalid UTF-8: {source}")
            }
            Self::Utf8Error { field, source } => {
                write!(f, "FASTQ {field} contains invalid UTF-8: {source}")
            }
        }
    }
}

impl<T: StringBytes> std::error::Error for FastqFieldError<T> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::LengthMismatch(source) => std::error::Error::source(source),
            // The storage may borrow data, so the enclosing FromUtf8Error<T>
            // need not be 'static. Its validation error contains no borrows.
            Self::FromUtf8Error { source, .. } => std::error::Error::source(source),
            Self::Utf8Error { source, .. } => Some(source),
            _ => None,
        }
    }
}

impl<T: StringBytes> From<LengthMismatch> for FastqFieldError<T> {
    fn from(source: LengthMismatch) -> Self {
        Self::LengthMismatch(source)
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

    use super::{FastqField, FastqFieldError, LengthMismatch};
    use crate::FastqParts;

    #[test]
    fn into_field_boxed_reuses_exact_capacity_vectors() {
        let field = vectors(0);
        let pointers = field_pointers(&field);
        let boxed = field.into_field_boxed();
        assert_eq!(field_pointers(&boxed), pointers);
        assert_eq!(boxed.byte_view().into_parts(), parts());
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn into_field_bytes_reuses_vectors_with_or_without_spare_capacity() {
        for spare in [0, 32] {
            let field = vectors(spare);
            let pointers = field_pointers(&field);
            let shared = field.into_field_bytes();
            assert_eq!(field_pointers(&shared), pointers);
            assert_eq!(
                shared.byte_view().into_parts(),
                FastqParts::new(
                    b"read1".as_slice(),
                    Some(b"note".as_slice()),
                    b"A\xff",
                    b"read1",
                    b"12"
                )
            );
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn into_field_bytes_mut_reuses_vectors_with_or_without_spare_capacity() {
        for spare in [0, 32] {
            let field = vectors(spare);
            let pointers = field_pointers(&field);
            let capacity = field.sequence().capacity();
            let mutable = field.into_field_bytes_mut();
            assert_eq!(field_pointers(&mutable), pointers);
            assert_eq!(mutable.sequence().capacity(), capacity);
            assert_eq!(mutable.byte_view().into_parts(), parts());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn freeze_reuses_split_field_storage() {
        let input = b"@read1 note\r\nA\xff\r\n+read1\r\n12";
        let mut reader = crate::FastqReader::new(input.as_slice());
        let record = reader.record_bytes().unwrap().unwrap();
        let field: FastqField<BytesMut> = record.into();
        let pointers = field_pointers(&field);
        let frozen: FastqField<Bytes> = field.into();
        drop(reader);
        assert_eq!(field_pointers(&frozen), pointers);
        assert_eq!(
            frozen.byte_view().into_parts(),
            FastqParts::new(
                b"read1".as_slice(),
                Some(b"note".as_slice()),
                b"A\xff",
                b"read1",
                b"12"
            )
        );
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn from_record_reuses_the_owned_buffer_for_all_fields() {
        let input = b"@read1 description\r\nA\xff\r\n+read1\r\n12";
        let record = crate::FastqReader::new(input.as_slice())
            .record_vec()
            .unwrap()
            .unwrap();
        let pointer = record.byte_view().into_parts().0.as_ptr();
        let field = FastqField::<Bytes>::from_record(record);
        assert_eq!(
            field.byte_view().into_parts(),
            FastqParts::new(
                b"read1".as_slice(),
                Some(b"description".as_slice()),
                b"A\xff",
                b"read1",
                b"12",
            )
        );
        for (field, offset) in [
            (field.id(), 1),
            (field.description().unwrap(), 7),
            (field.sequence(), 20),
            (field.separator(), 25),
            (field.quality(), 32),
        ] {
            assert_eq!(field.as_ptr(), pointer.wrapping_add(offset));
        }
        let quality = field.into_parts().quality;
        assert_eq!(quality.as_ref(), b"12");
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn from_record_copies_borrowed_storage_and_outlives_the_reader() {
        let field = {
            let mut reader = crate::FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
            let record = reader.record_view().unwrap().unwrap();
            let pointer = record.sequence().as_ptr();
            let field = FastqField::<Bytes>::from_record(record);
            assert_ne!(field.sequence().as_ptr(), pointer);
            field
        };
        assert_eq!(
            field.byte_view().into_parts(),
            FastqParts::new(b"r".as_slice(), None, b"AC", b"", b"12")
        );
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn from_record_preserves_empty_fields() {
        let record = crate::FastqReader::new(b"@\n\n+\n\n".as_slice())
            .record_vec()
            .unwrap()
            .unwrap();
        let field = FastqField::<Bytes>::from_record(record);
        assert_eq!(
            field.byte_view().into_parts(),
            FastqParts::new(b"".as_slice(), None, b"", b"", b"")
        );
    }

    #[test]
    fn check_sequence_reports_the_first_invalid_base_without_checking_quality() {
        let field = FastqField::try_from(FastqParts::new(
            [255u8].as_slice(),
            None,
            b"AU?X",
            &[255],
            b"! I~",
        ))
        .unwrap();
        let error = field.check_sequence().unwrap_err();
        assert!(matches!(
            error,
            FastqFieldError::InvalidSequence {
                index: 2,
                byte: b'?'
            }
        ));
        assert_eq!(
            error.to_string(),
            "invalid FASTQ sequence byte 0x3f at position 2"
        );
    }

    #[test]
    fn check_quality_reports_the_first_invalid_score_without_checking_sequence() {
        let field = FastqField::try_from(FastqParts::new(
            [255u8].as_slice(),
            None,
            b"AU?X",
            &[255],
            &[b'!', b' ', 127, b'~'],
        ))
        .unwrap();
        let error = field.check_quality().unwrap_err();
        assert!(matches!(
            error,
            FastqFieldError::InvalidQuality {
                index: 1,
                byte: b' '
            }
        ));
        assert_eq!(
            error.to_string(),
            "invalid FASTQ quality byte 0x20 at position 1"
        );
    }

    #[test]
    fn as_ref_borrows_each_component_without_copying() {
        let field = FastqField::try_from(FastqParts::new(
            String::from("read1"),
            Some(String::from("note")),
            String::from("AC"),
            String::new(),
            String::from("12"),
        ))
        .unwrap();
        let borrowed: FastqField<&String> = field.as_ref();
        assert!(std::ptr::eq(*borrowed.id(), field.id()));
        assert!(std::ptr::eq(
            *borrowed.description().unwrap(),
            field.description().unwrap()
        ));
        assert!(std::ptr::eq(*borrowed.sequence(), field.sequence()));
        assert!(std::ptr::eq(*borrowed.separator(), field.separator()));
        assert!(std::ptr::eq(*borrowed.quality(), field.quality()));
    }

    #[test]
    fn as_deref_follows_exactly_one_level() {
        let wrap = |text: &str| Rc::new(String::from(text));
        let field = FastqField::try_from(FastqParts::new(
            wrap("read1"),
            None,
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
        assert_eq!(*dereferenced.id(), "read1");
        assert_eq!(dereferenced.description(), None);
        assert_eq!(*dereferenced.sequence(), "AC");
        assert_eq!(*dereferenced.separator(), "");
        assert_eq!(*dereferenced.quality(), "12");
    }

    #[test]
    fn byte_view_borrows_binary_fields_through_nested_storage() {
        let wrap = |bytes: &'static [u8]| Rc::new(Arc::new(Box::<[u8]>::from(bytes)));
        for description in [None, Some(b"".as_slice()), Some(b"\xff".as_slice())] {
            let expected = FastqParts {
                description,
                ..parts()
            };
            let source = FastqField::try_from(FastqParts::new(
                wrap(expected.id),
                expected.description.map(&wrap),
                wrap(expected.sequence),
                wrap(expected.separator),
                wrap(expected.quality),
            ))
            .unwrap();
            let bytes = source.byte_view();
            assert_eq!(bytes.clone().into_parts(), expected);
            for (original, borrowed) in [
                (source.id(), *bytes.id()),
                (source.sequence(), *bytes.sequence()),
                (source.separator(), *bytes.separator()),
                (source.quality(), *bytes.quality()),
            ] {
                assert_eq!(original.as_bytes().as_ptr(), borrowed.as_ptr());
            }
            assert_eq!(
                source.description().map(|value| value.as_bytes().as_ptr()),
                bytes.description().map(|value| value.as_ptr())
            );
        }
    }

    #[test]
    fn into_field_vec_copies_borrowed_storage_and_preserves_optional_descriptions() {
        for description in [None, Some(b"".as_slice()), Some(b"\xff".as_slice())] {
            let field = {
                let mut source = vectors(0);
                source.set_description(description.map(Vec::from)).unwrap();
                let field = source.as_deref().into_field_vec();
                assert_eq!(field.as_deref(), source.as_deref());
                assert_ne!(field.id().as_ptr(), source.id().as_ptr());
                field
            };
            assert_eq!(
                field.as_deref().into_parts(),
                FastqParts {
                    description,
                    ..parts()
                },
            );
        }
    }

    #[test]
    fn try_into_field_string_retains_the_rejected_buffer() {
        let field = vectors(32);
        let pointer = field.sequence().as_ptr();
        let capacity = field.sequence().capacity();
        let error = field.try_into_field_string().unwrap_err();
        let FastqFieldError::FromUtf8Error { field, source } = error else {
            panic!("expected an owned UTF-8 error");
        };
        assert_eq!(field, "sequence");
        let bytes: Vec<u8> = source.into_inner();
        assert_eq!(bytes, b"A\xff");
        assert_eq!(bytes.as_ptr(), pointer);
        assert_eq!(bytes.capacity(), capacity);
    }

    #[test]
    fn try_into_field_string_retains_a_borrowed_slice_on_utf8_error() {
        let field = vectors(0);
        let error = field.byte_view().try_into_field_string().unwrap_err();
        let details = error.source().unwrap().downcast_ref::<Utf8Error>().unwrap();
        assert_eq!(details.valid_up_to(), 1);
        assert_eq!(details.error_len(), Some(1));
        let FastqFieldError::FromUtf8Error {
            field: name,
            source,
        } = error
        else {
            panic!("expected an owned UTF-8 conversion error");
        };
        assert_eq!(name, "sequence");
        let bytes: &[u8] = source.into_inner();
        assert!(std::ptr::eq(bytes, field.sequence().as_slice()));
    }

    #[test]
    fn try_into_field_string_retains_shared_nested_storage_on_utf8_error() {
        let wrap = |bytes: &[u8]| Rc::new(Arc::new(bytes.to_vec()));
        let original = wrap(&[255]);
        let field = FastqField::try_from(FastqParts::new(
            original.clone(),
            None,
            wrap(b"AC"),
            wrap(b""),
            wrap(b"12"),
        ))
        .unwrap();
        let error = field.try_into_field_string().unwrap_err();
        let FastqFieldError::FromUtf8Error {
            field: name,
            source,
        } = error
        else {
            panic!("expected an owned UTF-8 conversion error");
        };
        assert_eq!(name, "identifier");
        assert!(Rc::ptr_eq(source.get_ref(), &original));
        let recovered: Rc<Arc<Vec<u8>>> = source.into_inner();
        assert!(Rc::ptr_eq(&recovered, &original));
    }

    #[test]
    fn try_str_view_borrows_byte_storage_and_preserves_field_contents() {
        let wrap = |text: &str| text.as_bytes().to_vec();
        for description in [None, Some(""), Some("说明")] {
            for (sequence, quality) in [("AC", "12"), ("", "")] {
                let bytes = FastqField::<Vec<u8>>::try_from(FastqParts {
                    id: wrap("读1"),
                    description: description.map(&wrap),
                    sequence: wrap(sequence),
                    separator: wrap("read1"),
                    quality: wrap(quality),
                })
                .unwrap();
                let borrowed = bytes.try_str_view().unwrap();
                let slices = bytes.byte_view();
                let from_slices = slices.try_str_view().unwrap();
                assert_eq!(borrowed, from_slices);
                assert_eq!(
                    borrowed.byte_view().into_parts(),
                    slices.clone().into_parts()
                );
                for text in [&borrowed, &from_slices] {
                    for (text, data) in [
                        (*text.id(), bytes.id().as_slice()),
                        (*text.sequence(), bytes.sequence().as_slice()),
                        (*text.separator(), bytes.separator().as_slice()),
                        (*text.quality(), bytes.quality().as_slice()),
                    ] {
                        assert_eq!(text.as_ptr(), data.as_ptr());
                    }
                    assert_eq!(
                        text.description().map(|text| text.as_ptr()),
                        bytes.description().map(|data| data.as_ptr())
                    );
                }
            }
        }
    }

    #[test]
    fn try_into_field_string_copies_nonstatic_slices_and_outlives_the_source() {
        for description in [None, Some(""), Some("说明")] {
            for (sequence, quality) in [("AC", "12"), ("", ""), ("é", "12")] {
                let expected = FastqParts {
                    id: String::from("读1"),
                    description: description.map(String::from),
                    sequence: String::from(sequence),
                    separator: String::from("read1"),
                    quality: String::from(quality),
                };
                let owned = {
                    let source = FastqField::try_from(expected.clone()).unwrap();
                    let slices = source.byte_view();
                    let owned = slices.try_into_field_string().unwrap();
                    assert_eq!(owned.byte_view(), source.byte_view());
                    for (copied, original) in [
                        (owned.id(), source.id()),
                        (owned.sequence(), source.sequence()),
                        (owned.separator(), source.separator()),
                        (owned.quality(), source.quality()),
                    ] {
                        if !original.is_empty() {
                            assert_ne!(copied.as_ptr(), original.as_ptr());
                        }
                    }
                    if let Some(original) = source.description().filter(|text| !text.is_empty()) {
                        assert_ne!(owned.description().unwrap().as_ptr(), original.as_ptr());
                    }
                    owned
                };
                assert_eq!(owned.into_parts(), expected);
            }
        }
    }

    #[test]
    fn try_into_field_string_reuses_uniquely_owned_nested_buffers() {
        let wrap = |text: &str| Rc::new(Arc::new(text.as_bytes().to_vec()));
        let field = FastqField::try_from(FastqParts::new(
            wrap("read1"),
            Some(wrap("note")),
            wrap("AC"),
            wrap("read1"),
            wrap("12"),
        ))
        .unwrap();
        let original = field_pointers(&field);
        let strings = field.try_into_field_string().unwrap();
        assert_eq!(
            strings.as_deref().into_parts(),
            FastqParts::new("read1", Some("note"), "AC", "read1", "12")
        );
        assert_eq!(field_pointers(&strings), original);
    }

    #[test]
    fn try_str_view_reports_the_field_and_utf8_error() {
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
            match name {
                "identifier" => input.id = invalid,
                "description" => input.description = Some(invalid),
                "sequence" => input.sequence = invalid,
                "separator" => input.separator = invalid,
                "quality" => input.quality = invalid,
                _ => unreachable!(),
            }
            let field = FastqField::try_from(input.clone())
                .unwrap()
                .into_field_vec();
            let error = field.try_str_view().unwrap_err();
            let FastqFieldError::Utf8Error {
                field: field_name,
                source,
            } = &error
            else {
                panic!("expected a borrowed UTF-8 error");
            };
            assert_eq!(*field_name, name);
            assert_eq!(source.valid_up_to(), valid_prefix);
            assert_eq!(source.error_len(), Some(1));
            assert_eq!(
                error.source().unwrap().downcast_ref::<Utf8Error>(),
                Some(source)
            );
            assert_eq!(field.byte_view().into_parts(), input);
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
            match name {
                "identifier" => input.id = invalid,
                "description" => input.description = Some(invalid),
                "sequence" => input.sequence = invalid,
                "separator" => input.separator = invalid,
                "quality" => input.quality = invalid,
                _ => unreachable!(),
            }
            let field = FastqField::try_from(input.clone())
                .unwrap()
                .into_field_vec();
            let result = field.try_into_field_string();
            let error = result.unwrap_err();
            let FastqFieldError::FromUtf8Error { field, source } = &error else {
                panic!("expected an owned UTF-8 error");
            };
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
        for description in [None, Some(""), Some("说明")] {
            let input = FastqParts::new(
                String::from("read1"),
                description.map(String::from),
                String::from("AC"),
                String::new(),
                String::from("12"),
            );
            let field = FastqField::try_from(input.as_ref()).unwrap();
            assert!(std::ptr::eq(*field.id(), &input.id));
            assert!(std::ptr::eq(*field.sequence(), &input.sequence));
            assert!(std::ptr::eq(*field.separator(), &input.separator));
            assert!(std::ptr::eq(*field.quality(), &input.quality));
            assert_eq!(
                field.description().copied().map(String::as_str),
                description
            );
            if let Some(original) = &input.description {
                assert!(std::ptr::eq(*field.description().unwrap(), original));
            }
        }
    }

    #[test]
    fn parts_conversion_moves_owned_components_without_copying() {
        let input = FastqParts::new(
            b"read1".to_vec(),
            Some(b"note".to_vec()),
            b"AC".to_vec(),
            b"read1".to_vec(),
            b"12".to_vec(),
        );
        let pointers = FastqParts::new(
            input.id.as_ptr(),
            input.description.as_ref().map(Vec::as_ptr),
            input.sequence.as_ptr(),
            input.separator.as_ptr(),
            input.quality.as_ptr(),
        );
        let field = FastqField::try_from(input).unwrap();
        assert_eq!(
            field.byte_view().into_parts(),
            FastqParts::new(
                b"read1".as_slice(),
                Some(b"note".as_slice()),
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
            wrap("read1"),
            None,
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
            wrap("read1"),
            Some(wrap("note")),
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
        let input = FastqParts::new(*b"read", Some(*b"note"), *b"ACGT", *b"read", *b"1234");
        let borrowed: FastqField<&[u8; 4]> = FastqField::try_from(input.as_ref()).unwrap();
        assert!(std::ptr::eq(*borrowed.sequence(), &input.sequence));
        assert_eq!(borrowed.into_parts(), input.as_ref());
        let owned = FastqField::try_from(input.clone()).unwrap();
        assert_eq!(owned.into_parts(), input);
    }

    #[test]
    fn parts_conversion_rejects_line_feeds_in_each_component() {
        for name in [
            "identifier",
            "description",
            "sequence",
            "separator",
            "quality",
        ] {
            let mut input = valid_parts();
            match name {
                "identifier" => input.id = b"read1\nextra",
                "description" => input.description = Some(b"description\nextra"),
                "sequence" => input.sequence = b"A\n",
                "separator" => input.separator = b"+read1\nextra",
                "quality" => input.quality = b"1\n",
                _ => unreachable!(),
            }
            assert!(matches!(
                FastqField::try_from(input),
                Err(FastqFieldError::LineFeed { field }) if field == name
            ));
        }
    }

    #[test]
    fn parts_conversion_rejects_identifier_delimiters() {
        for id in [b"read1 extra".as_slice(), b"read1\textra"] {
            let mut input = valid_parts();
            input.id = id;
            assert!(matches!(
                FastqField::try_from(input),
                Err(FastqFieldError::InvalidId)
            ));
        }
    }

    #[test]
    fn parts_conversion_rejects_unequal_sequence_and_quality_lengths() {
        let mut input = valid_parts();
        input.quality = b"1";
        assert!(matches!(
            FastqField::try_from(input),
            Err(FastqFieldError::LengthMismatch(LengthMismatch {
                seq: 2,
                qual: 1
            }))
        ));
    }

    #[test]
    fn set_methods_reject_invalid_replacements_without_changing_any_field() {
        let mut field = FastqField::try_from(valid_parts()).unwrap();
        let before = field.clone();
        for id in [b"read1 extra".as_slice(), b"read1\textra", b"read1\nextra"] {
            assert!(field.set_id(id).is_err());
            assert_eq!(field, before);
        }
        assert!(field.set_description(Some(b"description\nextra")).is_err());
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
        field.set_id(b"updated").unwrap();
        field.set_description(Some(b"changed")).unwrap();
        field.set_separator(b"updated").unwrap();
        field.set_sequence_and_quality(b"C", b"2").unwrap();
        assert_eq!(
            field.into_parts(),
            FastqParts::new(
                b"updated".as_slice(),
                Some(b"changed".as_slice()),
                b"C",
                b"updated",
                b"2",
            )
        );
    }

    #[test]
    fn set_methods_accept_owned_components_and_equal_length_empty_sequence_quality() {
        let mut field = FastqField::try_from(FastqParts {
            id: b"read1".to_vec(),
            description: Some(b"description".to_vec()),
            sequence: b"AC".to_vec(),
            separator: b"read1".to_vec(),
            quality: b"12".to_vec(),
        })
        .unwrap();
        field.set_id(Vec::new()).unwrap();
        field.set_description(None).unwrap();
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
            field.byte_view().into_parts(),
            FastqParts::new(b"".as_slice(), None, b"", b"", b"")
        );
    }

    #[test]
    fn separator_content_is_retained_without_trimming_or_inserting_a_marker() {
        for separator in [b"".as_slice(), b"read1", b"+read1", b"++", b" \tread1 \t"] {
            let input = FastqParts::new(b"read1".as_slice(), None, b"AC", separator, b"12");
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
    fn display_formats_optional_descriptions_and_empty_fields() {
        for (input, expected) in [
            (
                FastqParts::new("r", None, "AC", "", "12"),
                "@r\nAC\n+\n12\n",
            ),
            (
                FastqParts::new("r", Some(""), "AC", "", "12"),
                "@r \nAC\n+\n12\n",
            ),
            (
                FastqParts::new("r", Some("说明"), "AC", "r", "12"),
                "@r 说明\nAC\n+r\n12\n",
            ),
            (FastqParts::new("", None, "", "", ""), "@\n\n+\n\n"),
            (FastqParts::new("", Some(""), "", "", ""), "@ \n\n+\n\n"),
        ] {
            let field = FastqField::try_from(input).unwrap();
            assert_eq!(field.to_string(), expected);
            assert_eq!(format!("{field:#}"), expected);
            let owned = field.try_into_field_string().unwrap();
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
            id: "read1",
            description: Some("说明"),
            sequence: "AC",
            separator: "read1",
            quality: "12",
        })
        .unwrap();
        let owned = field.clone().try_into_field_string().unwrap();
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
    fn encode_into_vec_preserves_raw_bytes_and_optional_descriptions() {
        for (description, expected) in [
            (None, b"@read1\nA\xff\n++read1\n12\n".as_slice()),
            (Some(b"".as_slice()), b"@read1 \nA\xff\n++read1\n12\n"),
            (
                Some(b"note".as_slice()),
                b"@read1 note\nA\xff\n++read1\n12\n",
            ),
        ] {
            let field = FastqField::try_from(FastqParts::new(
                b"read1".as_slice(),
                description,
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
        let field = FastqField::try_from(FastqParts::new("r", None, "AC", "", "12")).unwrap();
        let mut encoded = Vec::with_capacity(64);
        encoded.extend_from_slice(b"prefix");
        let pointer = encoded.as_ptr();
        field.encode_into_vec(&mut encoded);
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b"prefix@r\nAC\n+\n12\n@r\nAC\n+\n12\n");
        assert_eq!(encoded.as_ptr(), pointer);
    }

    #[test]
    fn write_preserves_raw_bytes_and_optional_descriptions() {
        for (description, expected) in [
            (None, b"@read1\nA\xff\n++read1\n12\n".as_slice()),
            (Some(b"".as_slice()), b"@read1 \nA\xff\n++read1\n12\n"),
            (
                Some(b"note".as_slice()),
                b"@read1 note\nA\xff\n++read1\n12\n",
            ),
        ] {
            let field = FastqField::try_from(FastqParts::new(
                b"read1".as_slice(),
                description,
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
            (None, b"@read1\nA\xff\n++read1\n12\n".as_slice()),
            (Some(b"".as_slice()), b"@read1 \nA\xff\n++read1\n12\n"),
            (
                Some(b"note".as_slice()),
                b"@read1 note\nA\xff\n++read1\n12\n",
            ),
        ] {
            let field = FastqField::try_from(FastqParts::new(
                b"read1".as_slice(),
                description,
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
        let field = FastqField::try_from(FastqParts::new("r", None, "AC", "", "12")).unwrap();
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
        let field = FastqField::try_from(FastqParts::new("r", None, "AC", "", "12")).unwrap();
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
                let count = bytes.len().min(2);
                self.output.extend_from_slice(&bytes[..count]);
                Ok(count)
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let field = FastqField::try_from(FastqParts::new("r", None, "AC", "", "12")).unwrap();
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
        let field = FastqField::try_from(FastqParts::new("r", None, "AC", "", "12")).unwrap();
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

        let field =
            FastqField::try_from(FastqParts::new("r", Some("note"), "AC", "r", "12")).unwrap();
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
        let field = FastqField::try_from(FastqParts::new("r", None, "AC", "", "12")).unwrap();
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
    fn into_field_vec_reuses_uniquely_owned_nested_buffers() {
        let wrap = |bytes: &[u8]| Rc::new(Arc::new(bytes.to_vec()));
        let field = FastqField::try_from(FastqParts::new(
            wrap(b"read1"),
            Some(wrap(b"note")),
            wrap(b"A\xff"),
            wrap(b"read1"),
            wrap(b"12"),
        ))
        .unwrap();
        let pointers = field_pointers(&field);
        let owned = field.into_field_vec();
        assert_eq!(field_pointers(&owned), pointers);
        assert_eq!(
            owned.byte_view().into_parts(),
            FastqParts::new(
                b"read1".as_slice(),
                Some(b"note".as_slice()),
                b"A\xff",
                b"read1",
                b"12",
            )
        );
    }

    fn field_pointers<T: StringBytes>(field: &FastqField<T>) -> FastqParts<*const u8> {
        FastqParts {
            id: field.id().as_bytes().as_ptr(),
            description: field.description().map(|value| value.as_bytes().as_ptr()),
            sequence: field.sequence().as_bytes().as_ptr(),
            separator: field.separator().as_bytes().as_ptr(),
            quality: field.quality().as_bytes().as_ptr(),
        }
    }

    fn valid_parts() -> FastqParts<&'static [u8]> {
        FastqParts {
            id: b"read1",
            description: Some(b"description"),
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
        let input = parts();
        FastqField::try_from(FastqParts {
            id: allocate(input.id),
            description: input.description.map(allocate),
            sequence: allocate(input.sequence),
            separator: allocate(input.separator),
            quality: allocate(input.quality),
        })
        .unwrap()
    }

    fn parts() -> FastqParts<&'static [u8]> {
        FastqParts {
            id: b"read1",
            description: Some(b"note"),
            sequence: b"A\xff",
            separator: b"read1",
            quality: b"12",
        }
    }
}
