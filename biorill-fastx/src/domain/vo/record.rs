use std::fmt;
use std::io::{self, Write};
use std::ops::{Deref, Range};

#[cfg(feature = "bytes")]
use bytes::{BufMut, Bytes, BytesMut};
use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};
use thiserror::Error;

use super::field::{FastqField, FastqFieldError};
use super::parts::FastqParts;
use crate::domain::validation::{check_quality, check_sequence};

/// A complete FASTQ record in a single buffer.
///
/// Records read by [`crate::FastqReader`] retain their original `@` and `+`
/// markers, header whitespace, and line endings. A nonempty final quality line
/// may omit its newline. Constructing an owned record from [`FastqField`] or
/// [`FastqParts`] copies and encodes the fields into a new buffer with LF endings
/// and one space before a present description.
///
/// Storage conversions keep the complete record. Field accessors return byte
/// slices without the markers or line endings, even with text storage.
///
/// Use [`Self::field`] to borrow the fields for editing, or [`Self::write`] to
/// write FASTQ. To format the fields as text, use [`FastqField::try_str_view`]
/// on the borrowed fields.
///
/// ```
/// use biorill_fastx::FastqReader;
///
/// let input = b"@read1\r\nAC\r\n+\r\n12\r\n";
/// let mut reader = FastqReader::new(input.as_slice());
/// let record = reader.record_view()?.unwrap();
/// assert_eq!(record.sequence(), b"AC");
/// assert_eq!(record.quality(), b"12");
/// assert_eq!(record.into_parts().0, input);
/// # Ok::<(), biorill_fastx::Error>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqRecord<T> {
    // Construction retains a parsed record or encodes validated fields, including
    // the framing. Field ranges occur in FASTQ order without overlap. Storage
    // conversions use StringBytes operations that preserve the bytes and their order.
    buf: T,
    ranges: FastqParts<Range<usize>>,
}

impl<T> FastqRecord<T> {
    /// Borrows the record's buffer, returning `FastqRecord<&T>`.
    ///
    /// ```
    /// use biorill_fastx::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@read1\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_vec()?.unwrap();
    /// let borrowed: FastqRecord<&Vec<u8>> = record.as_ref();
    /// assert_eq!(borrowed.sequence(), b"AC");
    /// assert_eq!(borrowed.into_parts().0, b"@read1\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn as_ref(&self) -> FastqRecord<&T> {
        FastqRecord {
            buf: &self.buf,
            ranges: self.ranges.clone(),
        }
    }

    /// Returns the complete record buffer and field byte ranges, consuming `self`.
    pub fn into_parts(self) -> (T, FastqParts<Range<usize>>) {
        (self.buf, self.ranges)
    }
}

impl<T: StringBytes> FastqRecord<T> {
    /// Borrows the record's buffer through [`Deref`], without copying or revalidating it.
    /// For example, `FastqRecord<String>` becomes `FastqRecord<&str>`.
    ///
    /// ```
    /// use biorill_fastx::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@read1\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_vec()?.unwrap().try_into_record_string()?;
    /// let text: FastqRecord<&str> = record.as_deref();
    /// assert_eq!(text.sequence(), b"AC");
    /// assert_eq!(text.into_parts().0, "@read1\nAC\n+\n12\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn as_deref(&self) -> FastqRecord<&T::Target>
    where
        T: Deref,
    {
        // StringBytes guarantees that the dereference target exposes the same
        // byte slice, so the validated field ranges still apply.
        FastqRecord {
            buf: self.buf.deref(),
            ranges: self.ranges.clone(),
        }
    }

    /// Borrows the complete buffer as a byte slice, without allocating or copying.
    ///
    /// ```
    /// use biorill_fastx::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r1\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_vec()?.unwrap();
    /// let bytes: FastqRecord<&[u8]> = record.byte_view();
    /// assert_eq!(bytes.into_parts().0, b"@r1\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn byte_view(&self) -> FastqRecord<&[u8]> {
        FastqRecord {
            buf: self.buf.as_bytes(),
            ranges: self.ranges.clone(),
        }
    }

    /// Converts the buffer to an owned byte vector, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// ```
    /// use biorill_fastx::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r1\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_view()?.unwrap();
    /// let bytes: FastqRecord<Vec<u8>> = record.into_record_vec();
    /// assert_eq!(bytes.into_parts().0, b"@r1\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn into_record_vec(self) -> FastqRecord<Vec<u8>> {
        // StringBytes::into_bytes preserves the buffer bytes, so the validated
        // field ranges still apply without revalidation.
        FastqRecord {
            buf: self.buf.into_bytes(),
            ranges: self.ranges,
        }
    }

    /// Converts the buffer to boxed byte storage, consuming `self`.
    /// Reuses storage where possible and copies otherwise. Allocations with
    /// spare capacity may be shrunk to fit the record.
    pub fn into_record_boxed(self) -> FastqRecord<Box<[u8]>> {
        // Both conversions preserve the record bytes, so the ranges still apply.
        FastqRecord {
            buf: self.buf.into_bytes().into_boxed_slice(),
            ranges: self.ranges,
        }
    }

    /// Converts the buffer to shared byte storage, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    /// Use [`FastqRecord::freeze`] to convert `BytesMut` storage without copying.
    ///
    /// Available with the `bytes` feature.
    #[cfg(feature = "bytes")]
    pub fn into_record_bytes(self) -> FastqRecord<Bytes> {
        // Both conversions preserve the record bytes, so the ranges still apply.
        FastqRecord {
            buf: Bytes::from(self.buf.into_bytes()),
            ranges: self.ranges,
        }
    }

    /// Converts the buffer to owned mutable byte storage, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// Available with the `bytes` feature.
    #[cfg(feature = "bytes")]
    pub fn into_record_bytes_mut(self) -> FastqRecord<BytesMut> {
        // Bytes owns the vector uniquely, allowing BytesMut to take its allocation.
        // All conversions preserve the bytes, so the ranges still apply.
        FastqRecord {
            buf: BytesMut::from(Bytes::from(self.buf.into_bytes())),
            ranges: self.ranges,
        }
    }

    /// Borrows the complete buffer as UTF-8 text.
    /// Checks UTF-8 where needed, without allocating or copying.
    ///
    /// # Errors
    /// Returns [`FastqRecordError::Utf8Error`] if any buffer bytes are
    /// invalid UTF-8.
    ///
    /// ```
    /// use biorill_fastx::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r1\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_view()?.unwrap();
    /// let text: FastqRecord<&str> = record.try_str_view().unwrap();
    /// assert_eq!(text.into_parts().0, "@r1\nAC\n+\n12\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_str_view(&self) -> Result<FastqRecord<&str>, FastqRecordError<T>> {
        Ok(FastqRecord {
            buf: self.buf.try_borrow_str()?,
            ranges: self.ranges.clone(),
        })
    }

    /// Converts the buffer to an owned string, consuming `self` and checking UTF-8 where needed.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::try_into_string`] for the costs of each storage type.
    ///
    /// # Errors
    /// Returns [`FastqRecordError::FromUtf8Error`] if any buffer bytes are invalid
    /// UTF-8. The error retains the original buffer without copying or converting
    /// it. Recover that storage with [`FromUtf8Error::into_inner`].
    ///
    /// ```
    /// use biorill_fastx::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r1\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_vec()?.unwrap();
    /// let text: FastqRecord<String> = record.try_into_record_string()?;
    /// assert_eq!(text.into_parts().0, "@r1\nAC\n+\n12\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_into_record_string(self) -> Result<FastqRecord<String>, FastqRecordError<T>> {
        // Successful StringBytes text conversions preserve the buffer bytes,
        // keeping the validated field ranges applicable.
        Ok(FastqRecord {
            buf: self.buf.try_into_string()?,
            ranges: self.ranges,
        })
    }

    /// Returns the identifier, excluding the leading `@` and description.
    pub fn id(&self) -> &[u8] {
        // SAFETY: Parsing or field encoding supplies an in-bounds range. StringBytes keeps
        // the bytes unchanged through shared access and storage conversions.
        unsafe { self.buf.as_bytes().get_unchecked(self.ranges.id.clone()) }
    }

    /// Returns the description, excluding the first space or tab after the identifier.
    /// Additional leading whitespace is part of the description.
    pub fn description(&self) -> Option<&[u8]> {
        self.ranges.description.as_ref().map(|range| {
            // SAFETY: Parsing or field encoding supplies an in-bounds description range.
            // StringBytes keeps the validated buffer bytes unchanged.
            unsafe { self.buf.as_bytes().get_unchecked(range.clone()) }
        })
    }

    /// Returns the sequence.
    pub fn sequence(&self) -> &[u8] {
        // SAFETY: Parsing or field encoding supplies an in-bounds range, and StringBytes keeps
        // the validated buffer bytes unchanged.
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.ranges.sequence.clone())
        }
    }

    /// Returns the content after the separator line's `+`. A bare `+` line has empty content.
    pub fn separator(&self) -> &[u8] {
        // SAFETY: Parsing or field encoding supplies an in-bounds range, and StringBytes keeps
        // the validated buffer bytes unchanged.
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.ranges.separator.clone())
        }
    }

    /// Returns the quality scores, one byte per sequence byte.
    pub fn quality(&self) -> &[u8] {
        // SAFETY: Parsing or field encoding supplies an in-bounds range, and StringBytes keeps
        // the validated buffer bytes unchanged.
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.ranges.quality.clone())
        }
    }

    /// Checks for uppercase and lowercase IUPAC nucleotides, including `T` and `U`.
    /// Scans only the sequence, without allocating. Empty sequences are accepted.
    /// See [`FastqField::check_sequence`] for the accepted letters.
    ///
    /// # Errors
    /// Returns [`FastqRecordError::InvalidSequence`] with the first invalid byte and
    /// its zero-based position in the sequence.
    pub fn check_sequence(&self) -> Result<(), FastqRecordError<T>> {
        let sequence = self.sequence();
        match check_sequence(sequence) {
            Some(index) => Err(FastqRecordError::InvalidSequence {
                index,
                // SAFETY: check_sequence returns the position of a byte within
                // this sequence slice, as reported by Shufti::mismatch.
                byte: unsafe { *sequence.get_unchecked(index) },
            }),
            None => Ok(()),
        }
    }

    /// Checks that quality bytes are in the Phred+33 range `!` through `~` (33–126).
    /// Scans only the quality scores, without allocating. Empty quality scores are accepted.
    ///
    /// # Errors
    /// Returns [`FastqRecordError::InvalidQuality`] with the first invalid byte and
    /// its zero-based position in the quality scores.
    pub fn check_quality(&self) -> Result<(), FastqRecordError<T>> {
        let quality = self.quality();
        match check_quality(quality) {
            Some(index) => Err(FastqRecordError::InvalidQuality {
                index,
                // SAFETY: check_quality returns an index within this quality
                // slice; its kernels exclude padding and map block offsets
                // back to input positions before returning.
                byte: unsafe { *quality.get_unchecked(index) },
            }),
            None => Ok(()),
        }
    }

    /// Writes the record as four LF-terminated FASTQ lines.
    /// A present description follows the identifier, separated by one space.
    /// Field contents are written as-is, including non-UTF-8 bytes.
    ///
    /// # Errors
    /// Returns the writer's error if the record cannot be written in full.
    /// A prefix of the record may already have been written.
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        self.field().write(writer)
    }

    /// Appends the record to `buf` in the same FASTQ format as [`Self::write`].
    /// Copies the field contents into the buffer.
    ///
    /// Available with the `bytes` feature.
    ///
    /// # Panics
    /// Panics if `buf` cannot accept the record. A prefix may already have been appended.
    #[cfg(feature = "bytes")]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        self.field().encode_into_buf(buf);
    }

    /// Appends the record to `buf` in the same FASTQ format as [`Self::write`].
    /// Copies the field contents and grows the vector if needed.
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        self.field().encode_into_vec(buf);
    }

    /// Borrows the fields as byte slices.
    /// Replacing fields in the result does not change this record.
    ///
    /// To format the fields as FASTQ text:
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@read1\nAC\n+\n12\n".as_slice());
    /// let record = reader.record_view()?.unwrap();
    /// let field = record.field();
    /// let text: FastqField<&str> = field.try_str_view().unwrap();
    /// assert_eq!(text.to_string(), "@read1\nAC\n+\n12\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn field(&self) -> FastqField<&[u8]> {
        FastqField::<&[u8]>::from_record(self)
    }

    /// Borrows the fields as editable [`FastqParts`].
    /// Replacing fields in the result does not change this record.
    pub fn parts(&self) -> FastqParts<&[u8]> {
        FastqParts {
            id: self.id(),
            description: self.description(),
            sequence: self.sequence(),
            separator: self.separator(),
            quality: self.quality(),
        }
    }

    /// Assembles a parsed record without rechecking its buffer or field ranges.
    ///
    /// # Safety
    /// `buf` must contain exactly the complete record parsed by `RecordParser`
    /// to produce `ranges`. Every range must satisfy `start <= end <= buf.len()`
    /// in bytes and select its corresponding field, excluding markers and line
    /// endings. Ranges must occur in FASTQ field order without overlap.
    /// The fields must satisfy the `FastqField` constraints.
    pub(crate) unsafe fn from_parsed(buf: T, ranges: FastqParts<Range<usize>>) -> Self {
        Self { buf, ranges }
    }
}

impl FastqRecord<Vec<u8>> {
    /// Copies and encodes the fields into a new FASTQ buffer without revalidating them.
    /// Uses four LF-terminated lines, with one space before a present description.
    ///
    /// ```
    /// use biorill_fastx::{FastqField, FastqParts, FastqRecord};
    ///
    /// let field = FastqField::try_from(FastqParts::new("r", Some("note"), "AC", "", "12"))?;
    /// let record = FastqRecord::<Vec<u8>>::from_field(field);
    /// assert_eq!(record.sequence(), b"AC");
    /// assert_eq!(record.into_parts().0, b"@r note\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    pub fn from_field<T: StringBytes>(field: FastqField<T>) -> Self {
        let id_len = field.id().as_bytes().len();
        let description_len = field.description().map(|desc| desc.as_bytes().len());
        let sequence_len = field.sequence().as_bytes().len();
        let separator_len = field.separator().as_bytes().len();
        let quality_len = field.quality().as_bytes().len();

        let mut buf = Vec::new();
        field.encode_into_vec(&mut buf);

        // Skip '@', the optional description space, and the line endings when
        // locating fields. The separator also skips its leading '+' marker.
        let id = 1..1 + id_len;
        let description = description_len.map(|len| id.end + 1..id.end + 1 + len);
        let sequence_start = description.as_ref().map_or(id.end, |range| range.end) + 1;
        let sequence = sequence_start..sequence_start + sequence_len;
        let separator_start = sequence.end + 2;
        let separator = separator_start..separator_start + separator_len;
        let quality_start = separator.end + 1;
        let quality = quality_start..quality_start + quality_len;

        Self {
            buf,
            ranges: FastqParts {
                id,
                description,
                sequence,
                separator,
                quality,
            },
        }
    }
}

impl<T: StringBytes> From<FastqField<T>> for FastqRecord<Vec<u8>> {
    /// Copies and encodes the fields into a new FASTQ buffer.
    /// Uses the same format as [`Self::from_field`].
    fn from(field: FastqField<T>) -> Self {
        Self::from_field(field)
    }
}

impl<'a, T: StringBytes> From<&'a FastqRecord<T>> for FastqRecord<&'a [u8]> {
    /// Borrows the complete record as byte storage, without allocating or copying.
    ///
    /// ```
    /// use biorill_fastx::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r\r\nAC\r\n+\r\n12\r\n".as_slice());
    /// let record = reader.record_vec()?.unwrap();
    /// let view: FastqRecord<&[u8]> = (&record).into();
    /// assert_eq!(view.into_parts().0, b"@r\r\nAC\r\n+\r\n12\r\n");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    fn from(record: &'a FastqRecord<T>) -> Self {
        record.byte_view()
    }
}

impl<'a, T: StringBytes> TryFrom<&'a FastqRecord<T>> for FastqRecord<&'a str> {
    type Error = FastqRecordError<T>;

    /// Borrows the complete record as UTF-8 text.
    /// Checks UTF-8 where needed, without allocating or copying.
    ///
    /// # Errors
    /// Returns [`FastqRecordError::Utf8Error`] if any buffer bytes are invalid UTF-8.
    ///
    /// ```
    /// use biorill_fastx::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r\r\nAC\r\n+\r\n12\r\n".as_slice());
    /// let record = reader.record_vec()?.unwrap();
    /// let view: FastqRecord<&str> = (&record).try_into()?;
    /// assert_eq!(view.into_parts().0, "@r\r\nAC\r\n+\r\n12\r\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from(record: &'a FastqRecord<T>) -> Result<Self, Self::Error> {
        record.try_str_view()
    }
}

#[cfg(feature = "bytes")]
impl FastqRecord<Bytes> {
    /// Returns fields that share this record's byte storage.
    /// The fields can outlive the record and exclude FASTQ markers and line endings.
    ///
    /// Does not copy field bytes or revalidate them. Creating the shared views
    /// may allocate; keeping any nonempty field keeps the record's storage alive.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let record = reader.record_vec()?.unwrap().into_record_bytes();
    /// let field = record.slice_field();
    /// drop(record);
    /// assert_eq!(field.id().as_ref(), b"r");
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn slice_field(&self) -> FastqField<Bytes> {
        let parts = FastqParts {
            id: self.buf.slice(self.ranges.id.clone()),
            description: self
                .ranges
                .description
                .as_ref()
                .map(|range| self.buf.slice(range.clone())),
            sequence: self.buf.slice(self.ranges.sequence.clone()),
            separator: self.buf.slice(self.ranges.separator.clone()),
            quality: self.buf.slice(self.ranges.quality.clone()),
        };
        // SAFETY: these ranges select this record's validated fields. Bytes::slice
        // shares their exact contents, preserving delimiters and sequence/quality lengths.
        unsafe { FastqField::from_parsed(parts) }
    }
}

#[cfg(feature = "bytes")]
impl FastqRecord<BytesMut> {
    /// Converts the buffer to [`Bytes`], consuming `self` without copying its bytes
    /// or revalidating the record.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let input = b"@r\r\nAC\r\n+\r\n12\r\n";
    /// let mut reader = FastqReader::new(input.as_slice());
    /// let record = reader.record_bytes()?.unwrap().freeze();
    /// assert_eq!(record.into_parts().0.as_ref(), input);
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn freeze(self) -> FastqRecord<Bytes> {
        // BytesMut::freeze keeps the buffer bytes unchanged, so the field ranges
        // still select the same validated contents.
        FastqRecord {
            buf: self.buf.freeze(),
            ranges: self.ranges,
        }
    }

    /// Consumes the record and splits its storage into mutable fields.
    /// Each field owns a separate region of the original buffer, excluding
    /// FASTQ markers and line endings.
    ///
    /// Does not copy field bytes or revalidate them. Splitting may allocate.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let field = reader.record_bytes()?.unwrap().split_field();
    /// drop(reader);
    /// assert_eq!(field.id().as_ref(), b"r");
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    pub fn split_field(self) -> FastqField<BytesMut> {
        let Self { mut buf, ranges } = self;

        // Take fields from the end so the remaining prefix keeps its original
        // offsets. split_off gives each field a disjoint region; truncate removes
        // the formatting bytes between that field and the next one.
        let mut quality = buf.split_off(ranges.quality.start);
        quality.truncate(ranges.quality.len());
        let mut separator = buf.split_off(ranges.separator.start);
        separator.truncate(ranges.separator.len());
        let mut sequence = buf.split_off(ranges.sequence.start);
        sequence.truncate(ranges.sequence.len());
        let description = ranges.description.map(|range| {
            let mut description = buf.split_off(range.start);
            description.truncate(range.len());
            description
        });
        let mut id = buf.split_off(ranges.id.start);
        id.truncate(ranges.id.len());

        // SAFETY: the record's ordered, nonoverlapping ranges select validated
        // fields. Splitting and truncating retain exactly those bytes, preserving
        // the field constraints and keeping sequence and quality equally long.
        unsafe {
            FastqField::from_parsed(FastqParts {
                id,
                description,
                sequence,
                separator,
                quality,
            })
        }
    }
}

#[cfg(feature = "bytes")]
impl From<FastqRecord<BytesMut>> for FastqRecord<Bytes> {
    /// Converts the buffer to `Bytes` without copying its bytes.
    /// Equivalent to [`FastqRecord::freeze`].
    fn from(record: FastqRecord<BytesMut>) -> Self {
        record.freeze()
    }
}

impl<T: StringBytes> TryFrom<FastqParts<T>> for FastqRecord<Vec<u8>> {
    type Error = FastqFieldError<T>;

    /// Checks the fields, then copies and encodes them into a new FASTQ buffer.
    /// Uses the same format as [`FastqField::write`].
    ///
    /// # Errors
    /// Returns [`FastqFieldError`] if a field contains LF, the identifier contains
    /// a space or tab, or the sequence and quality have different byte lengths.
    /// Nucleotide and quality-character checks remain optional.
    ///
    /// ```
    /// use biorill_fastx::{FastqParts, FastqRecord};
    ///
    /// let record = FastqRecord::<Vec<u8>>::try_from(
    ///     FastqParts::new("r", None, "AC", "", "12"),
    /// )?.into_record_boxed();
    /// assert_eq!(record.into_parts().0.as_ref(), b"@r\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
    /// ```
    fn try_from(parts: FastqParts<T>) -> Result<Self, Self::Error> {
        FastqField::try_from(parts).map(Self::from)
    }
}

/// A FASTQ record failed a sequence or quality check or could not be converted to text.
///
/// `T` is the original buffer retained by an owned UTF-8 conversion error.
#[derive(Error)]
pub enum FastqRecordError<T: StringBytes> {
    /// The sequence contains a byte outside the accepted nucleotide alphabet.
    #[error("invalid FASTQ sequence byte {byte:#04x} at position {index}")]
    InvalidSequence {
        /// Zero-based byte position in the sequence.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// A quality byte is outside the Phred+33 range `!` through `~` (33–126).
    #[error("invalid FASTQ quality byte {byte:#04x} at position {index}")]
    InvalidQuality {
        /// Zero-based byte position in the quality scores.
        index: usize,
        /// The rejected byte.
        byte: u8,
    },
    /// The backing storage is invalid UTF-8; retains the original buffer.
    #[error(transparent)]
    FromUtf8Error(#[from] FromUtf8Error<T>),
    /// The borrowed backing storage is invalid UTF-8.
    #[error(transparent)]
    Utf8Error(#[from] Utf8Error),
}

impl<T: StringBytes> fmt::Debug for FastqRecordError<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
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
            Self::FromUtf8Error(source) => f.debug_tuple("FromUtf8Error").field(source).finish(),
            Self::Utf8Error(source) => f.debug_tuple("Utf8Error").field(source).finish(),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::error::Error;
    use std::io;
    use std::ops::Range;
    use std::rc::Rc;
    use std::sync::Arc;

    #[cfg(feature = "bytes")]
    use bytes::{Bytes, BytesMut};
    use stringbytes::{StringBytes, Utf8Error};

    use super::{FastqRecord, FastqRecordError};
    use crate::{FastqField, FastqFieldError, FastqParts, FastqReader};

    const DATA: &[u8] = b"@read1\tnote\r\nAC\r\n+read1\r\n12\r\n";

    #[test]
    fn from_field_encodes_complete_records_and_locates_each_field() {
        for (parts, expected_buffer, expected_ranges) in [
            (
                FastqParts::new(
                    b"read".as_slice(),
                    Some(b"note".as_slice()),
                    b"A\xff",
                    b"+r",
                    b"12",
                ),
                b"@read note\nA\xff\n++r\n12\n".as_slice(),
                FastqParts::new(1..5, Some(6..10), 11..13, 15..17, 18..20),
            ),
            (
                FastqParts::new(b"", None, b"", b"", b""),
                b"@\n\n+\n\n",
                FastqParts::new(1..1, None, 2..2, 4..4, 5..5),
            ),
            (
                FastqParts::new(b"id", Some(b""), b"", b"id", b""),
                b"@id \n\n+id\n\n",
                FastqParts::new(1..3, Some(4..4), 5..5, 7..9, 10..10),
            ),
            (
                FastqParts::new(
                    "读".as_bytes(),
                    Some("注".as_bytes()),
                    "é".as_bytes(),
                    b"+r",
                    b"12",
                ),
                "@读 注\né\n++r\n12\n".as_bytes(),
                FastqParts::new(1..4, Some(5..8), 9..11, 13..15, 16..18),
            ),
        ] {
            let field = FastqField::try_from(parts.clone()).unwrap();
            let record = FastqRecord::<Vec<u8>>::from_field(field);
            assert_eq!(record.parts(), parts);
            let (buffer, ranges) = record.into_parts();
            assert_eq!(buffer, expected_buffer);
            assert_eq!(ranges, expected_ranges);
        }
    }

    #[test]
    fn try_into_record_string_retains_encoded_fields_on_utf8_error() {
        let field =
            FastqField::try_from(FastqParts::new(b"r".as_slice(), None, b"A\xff", b"", b"12"))
                .unwrap();
        let error = FastqRecord::<Vec<u8>>::from_field(field)
            .try_into_record_string()
            .unwrap_err();
        let FastqRecordError::FromUtf8Error(source) = error else {
            panic!("expected an owned UTF-8 conversion error");
        };
        assert_eq!(source.as_bytes(), b"@r\nA\xff\n+\n12\n");
        assert_eq!(source.utf8_error().valid_up_to(), 4);
    }

    #[test]
    fn into_record_boxed_reuses_an_exact_capacity_buffer() {
        let mut record = read_record(DATA);
        record.buf = record.buf.into_boxed_slice().into_vec();
        let pointer = record.buf.as_ptr();
        let boxed = record.into_record_boxed();
        let (buffer, returned_ranges) = boxed.into_parts();
        assert_eq!(buffer.as_ptr(), pointer);
        assert_eq!(buffer.as_ref(), DATA);
        assert_eq!(returned_ranges, ranges());
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn byte_storage_conversions_reuse_unique_buffers_and_spare_capacity() {
        for spare in [0, 32] {
            let mut record = read_record(DATA);
            record.buf.reserve(spare);
            let pointer = record.buf.as_ptr();
            let capacity = record.buf.capacity();
            let shared = record.into_record_bytes();
            assert_eq!(shared.buf.as_ptr(), pointer);
            assert_eq!(shared.buf.as_ref(), DATA);
            assert_eq!(shared.ranges, ranges());

            let mutable = shared.into_record_bytes_mut();
            let (buffer, returned_ranges) = mutable.into_parts();
            assert_eq!(buffer.as_ptr(), pointer);
            assert_eq!(buffer.capacity(), capacity);
            assert_eq!(buffer.as_ref(), DATA);
            assert_eq!(returned_ranges, ranges());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn slice_field_shares_storage_and_outlives_the_record() {
        let record = read_record(DATA).into_record_bytes();
        let other = record.clone();
        let field = record.slice_field();
        assert_eq!(field.id().as_ptr(), record.id().as_ptr());
        assert_eq!(
            field.description().unwrap().as_ptr(),
            record.description().unwrap().as_ptr()
        );
        assert_eq!(field.sequence().as_ptr(), record.sequence().as_ptr());
        assert_eq!(field.separator().as_ptr(), record.separator().as_ptr());
        assert_eq!(field.quality().as_ptr(), record.quality().as_ptr());
        drop(record);
        drop(other);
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
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn freeze_keeps_the_buffer_address_and_field_ranges() {
        let mut reader = FastqReader::new(DATA);
        let record = reader.record_bytes().unwrap().unwrap();
        let pointer = record.buf.as_ptr();
        let frozen: FastqRecord<Bytes> = record.into();
        drop(reader);
        assert_eq!(frozen.buf.as_ptr(), pointer);
        assert_eq!(frozen.buf.as_ref(), DATA);
        assert_eq!(
            frozen.ranges,
            FastqParts::new(1..6, Some(7..11), 13..15, 18..23, 25..27)
        );
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn split_field_preserves_the_original_field_addresses() {
        let input = b"@read1\tnote\r\nA\xff\r\n+read1\r\n12";
        let record = read_record(input).into_record_bytes_mut();
        let pointer = record.buf.as_ptr();
        let field = record.split_field();
        for (bytes, offset) in [
            (field.id(), 1),
            (field.description().unwrap(), 7),
            (field.sequence(), 13),
            (field.separator(), 18),
            (field.quality(), 25),
        ] {
            assert_eq!(bytes.as_ptr(), pointer.wrapping_add(offset));
        }
        assert_eq!(
            field.byte_view().into_parts(),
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
    fn split_field_keeps_mutable_regions_disjoint() {
        let record = read_record(DATA).into_record_bytes_mut();
        let mut parts = record.split_field().into_parts();
        let description = parts.description.as_mut().unwrap();
        for (previous, next) in [
            (&parts.id, &*description),
            (&*description, &parts.sequence),
            (&parts.sequence, &parts.separator),
            (&parts.separator, &parts.quality),
        ] {
            assert!(previous.as_ptr().wrapping_add(previous.capacity()) <= next.as_ptr());
        }
        parts.id.resize(parts.id.capacity(), b'x');
        description.resize(description.capacity(), b'x');
        parts.sequence.resize(parts.sequence.capacity(), b'x');
        parts.separator.resize(parts.separator.capacity(), b'x');
        assert_eq!(
            parts.as_deref(),
            FastqParts::new(
                b"read1x".as_slice(),
                Some(b"notexx".as_slice()),
                b"ACxxx",
                b"read1xx",
                b"12"
            )
        );
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn split_field_preserves_empty_fields_and_optional_descriptions() {
        for description in [None, Some(b"".as_slice())] {
            let field =
                FastqField::try_from(FastqParts::new(b"".as_slice(), description, b"", b"", b""))
                    .unwrap();
            let record = FastqRecord::<Vec<u8>>::from_field(field).into_record_bytes_mut();
            let field = record.split_field();
            assert_eq!(
                field.byte_view().into_parts(),
                FastqParts::new(b"".as_slice(), description, b"", b"", b"")
            );
        }
    }

    #[test]
    fn try_from_parts_rejects_unequal_sequence_and_quality_lengths() {
        let error = FastqRecord::<Vec<u8>>::try_from(FastqParts::new("r", None, "AC", "", "1"))
            .unwrap_err();
        let FastqFieldError::LengthMismatch(lengths) = error else {
            panic!("expected a length mismatch");
        };
        assert_eq!(lengths.seq(), 2);
        assert_eq!(lengths.qual(), 1);
    }

    #[test]
    fn check_sequence_reports_a_field_relative_position() {
        let record = read_record(b"@r\nAu?X\n+\n!!!!\n");
        assert!(matches!(
            record.check_sequence(),
            Err(FastqRecordError::InvalidSequence {
                index: 2,
                byte: b'?'
            })
        ));
    }

    #[test]
    fn check_quality_reports_a_field_relative_position() {
        let record = read_record(b"@r\nACGT\n+\n!! ~\n");
        assert!(matches!(
            record.check_quality(),
            Err(FastqRecordError::InvalidQuality {
                index: 2,
                byte: b' '
            })
        ));
    }

    #[test]
    fn parts_borrow_field_bytes_without_markers_or_line_endings() {
        let record = read_record(DATA);
        let parts = record.parts();
        assert_eq!(
            parts,
            FastqParts::new(
                b"read1".as_slice(),
                Some(b"note".as_slice()),
                b"AC",
                b"read1",
                b"12",
            )
        );
        for (field, start) in [
            (parts.id, 1),
            (parts.description.unwrap(), 7),
            (parts.sequence, 13),
            (parts.separator, 18),
            (parts.quality, 25),
        ] {
            assert_eq!(field.as_ptr(), record.buf[start..].as_ptr());
        }
    }

    #[test]
    fn editing_borrowed_parts_leaves_the_complete_record_unchanged() {
        let record = read_record(DATA);
        let mut parts = record.parts();
        parts.id = b"new";
        parts.description = None;
        let field = FastqField::try_from(parts).unwrap();
        let mut encoded = Vec::new();
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b"@new\nAC\n+read1\n12\n");
        assert_eq!(record.into_parts().0, DATA);
    }

    #[test]
    fn byte_view_borrows_nested_storage_without_changing_ranges() {
        let record = read_nested_record(DATA);
        let pointer = record.buf.as_bytes().as_ptr();
        let borrowed = record.byte_view();
        assert_eq!(borrowed.parts(), record.parts());
        let (bytes, returned_ranges) = borrowed.into_parts();
        assert_eq!(bytes.as_ptr(), pointer);
        assert_eq!(bytes, DATA);
        assert_eq!(returned_ranges, ranges());
    }

    #[test]
    fn as_ref_borrows_the_buffer_without_calling_custom_as_ref() {
        // StringBytes guarantees that AsRef<[u8]> exposes the same bytes, but
        // this custom AsRef target has no such guarantee. Record borrowing
        // must borrow the buffer itself without calling that implementation.
        trait LocalBytes {
            fn bytes(&self) -> &[u8];
        }
        impl LocalBytes for Vec<u8> {
            fn bytes(&self) -> &[u8] {
                self.as_slice()
            }
        }
        impl AsRef<dyn LocalBytes> for Vec<u8> {
            fn as_ref(&self) -> &(dyn LocalBytes + 'static) {
                static OTHER: Vec<u8> = Vec::new();
                &OTHER
            }
        }

        let record = read_record(DATA);
        assert!(AsRef::<dyn LocalBytes>::as_ref(&record.buf)
            .bytes()
            .is_empty());
        let borrowed: FastqRecord<&Vec<u8>> = record.as_ref();
        let (buffer, returned_ranges) = borrowed.into_parts();
        assert!(std::ptr::eq(buffer, &record.buf));
        assert_eq!(buffer, DATA);
        assert_eq!(returned_ranges, ranges());
    }

    #[test]
    fn as_deref_borrows_one_level_and_preserves_ranges() {
        let record = read_nested_record(DATA);
        let pointer = Rc::as_ptr(&record.buf);
        let view: FastqRecord<&Arc<Vec<u8>>> = record.as_deref();
        assert_eq!(view.sequence(), b"AC");
        let (buffer, returned_ranges) = view.into_parts();
        assert!(std::ptr::eq(buffer, pointer));
        assert_eq!(buffer.as_slice(), DATA);
        assert_eq!(returned_ranges, ranges());
    }

    #[test]
    fn record_view_conversions_borrow_the_complete_record() {
        let input = "@read1\tnote\r\né\r\n+read1\r\n12\r\n";
        let record = read_record(input.as_bytes());
        let pointer = record.buf.as_ptr();
        let text = FastqRecord::<&str>::try_from(&record).unwrap();
        assert_eq!(text.sequence(), "é".as_bytes());
        let (text, text_ranges) = text.into_parts();
        assert_eq!(text.as_ptr(), pointer);
        assert_eq!(text, input);
        assert_eq!(text_ranges, ranges());

        let (bytes, byte_ranges) = FastqRecord::<&[u8]>::from(&record).into_parts();
        assert_eq!(bytes.as_ptr(), pointer);
        assert_eq!(bytes, input.as_bytes());
        assert_eq!(byte_ranges, ranges());
    }

    #[test]
    fn try_str_view_reports_the_invalid_byte_offset_in_the_complete_record() {
        for invalid_offset in [ranges().id.start, ranges().sequence.start] {
            let mut input = DATA.to_vec();
            input[invalid_offset] = 255;
            let record = read_record(&input);
            let error = record.try_str_view().unwrap_err();
            let FastqRecordError::Utf8Error(source) = error else {
                panic!("expected a borrowed UTF-8 conversion error");
            };
            assert_eq!(source.valid_up_to(), invalid_offset);
            assert_eq!(source.error_len(), Some(1));
        }
    }

    #[test]
    fn owned_storage_conversions_reuse_unique_nested_buffers() {
        let record = read_nested_record(DATA);
        let pointer = record.buf.as_bytes().as_ptr();
        let text = record.try_into_record_string().unwrap();
        let (buffer, text_ranges) = text.as_ref().into_parts();
        assert_eq!(buffer.as_ptr(), pointer);
        assert_eq!(buffer.as_bytes(), DATA);
        assert_eq!(text_ranges, ranges());

        let (buffer, byte_ranges) = text.into_record_vec().into_parts();
        assert_eq!(buffer.as_ptr(), pointer);
        assert_eq!(buffer, DATA);
        assert_eq!(byte_ranges, ranges());
    }

    #[test]
    fn owned_storage_conversions_copy_borrowed_storage_and_outlive_the_source() {
        let (bytes, text) = {
            let source = read_record(DATA);
            let pointer = source.buf.as_ptr();
            let bytes = source.as_ref().into_record_vec();
            let text = source.as_ref().try_into_record_string().unwrap();
            assert_ne!(bytes.buf.as_ptr(), pointer);
            assert_ne!(text.buf.as_ptr(), pointer);
            (bytes, text)
        };
        let (buffer, byte_ranges) = bytes.into_parts();
        assert_eq!(buffer, DATA);
        assert_eq!(byte_ranges, ranges());
        let (buffer, text_ranges) = text.into_parts();
        assert_eq!(buffer.as_bytes(), DATA);
        assert_eq!(text_ranges, ranges());
    }

    #[test]
    fn try_into_record_string_retains_the_complete_invalid_buffer() {
        let mut input = DATA.to_vec();
        input[13] = 255;
        let record = read_record(&input);
        let pointer = record.buf.as_ptr();
        let capacity = record.buf.capacity();
        let error = record.try_into_record_string().unwrap_err();
        let FastqRecordError::FromUtf8Error(source) = error else {
            panic!("expected an owned UTF-8 conversion error");
        };
        assert_eq!(source.utf8_error().valid_up_to(), 13);
        let buffer: Vec<u8> = source.into_inner();
        assert_eq!(buffer, input);
        assert_eq!(buffer.as_ptr(), pointer);
        assert_eq!(buffer.capacity(), capacity);
    }

    #[test]
    fn try_into_record_string_retains_a_borrowed_buffer_on_utf8_error() {
        let record = read_record(b"@r\nA\xff\n+\n12\n");
        let error = record.byte_view().try_into_record_string().unwrap_err();
        let details = error.source().unwrap().downcast_ref::<Utf8Error>().unwrap();
        assert_eq!(details.valid_up_to(), 4);
        assert_eq!(details.error_len(), Some(1));
        let FastqRecordError::FromUtf8Error(source) = error else {
            panic!("expected an owned UTF-8 conversion error");
        };
        let buffer: &[u8] = source.into_inner();
        assert!(std::ptr::eq(buffer, record.buf.as_slice()));
    }

    #[test]
    fn try_into_record_string_retains_shared_nested_storage_on_utf8_error() {
        let record = read_nested_record(b"@r\nA\xff\n+\n12\n");
        let original = record.buf.clone();
        let error = record.try_into_record_string().unwrap_err();
        let FastqRecordError::FromUtf8Error(source) = error else {
            panic!("expected an owned UTF-8 conversion error");
        };
        assert!(Rc::ptr_eq(source.get_ref(), &original));
        let recovered: Rc<Arc<Vec<u8>>> = source.into_inner();
        assert!(Rc::ptr_eq(&recovered, &original));
    }

    #[test]
    fn field_borrows_only_the_field_contents() {
        let record = read_record(DATA);
        let field = record.field();
        assert_eq!(
            field.into_parts(),
            FastqParts::new(
                b"read1".as_slice(),
                Some(b"note".as_slice()),
                b"AC",
                b"read1",
                b"12",
            )
        );
        assert_eq!(record.field().id().as_ptr(), record.id().as_ptr());
        assert_eq!(
            record.field().sequence().as_ptr(),
            record.sequence().as_ptr()
        );
        assert_eq!(record.field().quality().as_ptr(), record.quality().as_ptr());
    }

    #[test]
    fn encode_into_vec_normalizes_framing_and_preserves_field_bytes() {
        for (input, expected) in [
            (
                b"@read1\r\nA\xff\r\n++read1\r\n12".as_slice(),
                b"@read1\nA\xff\n++read1\n12\n".as_slice(),
            ),
            (
                b"@read1\tnote\r\nA\xff\r\n++read1\r\n12\r\n",
                b"@read1 note\nA\xff\n++read1\n12\n",
            ),
        ] {
            let record = read_record(input);
            let mut encoded = b"prefix".to_vec();
            record.encode_into_vec(&mut encoded);
            assert_eq!(encoded, [b"prefix".as_slice(), expected].concat());
            assert_eq!(record.into_parts().0, input);
        }
    }

    #[test]
    fn write_normalizes_framing_and_preserves_field_bytes() {
        let record = read_record(b"@read1\tnote\r\nA\xff\r\n++read1\r\n12");
        let mut output = b"prefix".to_vec();
        let writer: &mut dyn io::Write = &mut output;
        record.write(writer).unwrap();
        assert_eq!(output, b"prefix@read1 note\nA\xff\n++read1\n12\n");
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_appends_to_growable_buffers() {
        let record = read_record(DATA);
        let mut vector = b"prefix".to_vec();
        record.encode_into_buf(&mut vector);
        assert_eq!(vector, b"prefix@read1 note\nAC\n+read1\n12\n");
        let mut bytes = BytesMut::from(b"prefix".as_slice());
        record.encode_into_buf(&mut bytes);
        assert_eq!(bytes.as_ref(), b"prefix@read1 note\nAC\n+read1\n12\n");
    }

    #[test]
    fn write_reports_a_full_output_buffer_and_keeps_the_written_prefix() {
        let expected = b"@r\nAC\n+\n12\n";
        let record = read_record(expected);
        for capacity in 0..expected.len() {
            let mut storage = vec![0; capacity];
            let mut writer = storage.as_mut_slice();
            let error = record.write(&mut writer).unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::WriteZero);
            assert_eq!(storage, expected[..capacity]);
        }
    }

    fn read_nested_record(input: &[u8]) -> FastqRecord<Rc<Arc<Vec<u8>>>> {
        let record = read_record(input);
        // Wrap only the storage of a reader-created record, retaining all bytes
        // and field ranges, to exercise StringBytes with nested storage.
        FastqRecord {
            buf: Rc::new(Arc::new(record.buf)),
            ranges: record.ranges,
        }
    }

    fn read_record(input: &[u8]) -> FastqRecord<Vec<u8>> {
        FastqReader::new(input).record_vec().unwrap().unwrap()
    }

    fn ranges() -> FastqParts<Range<usize>> {
        FastqParts::new(1..6, Some(7..11), 13..15, 18..23, 25..27)
    }
}
