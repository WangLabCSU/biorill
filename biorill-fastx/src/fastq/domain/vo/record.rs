use std::io::{self, Write};
use std::ops::{Deref, Range};

#[cfg(feature = "bytes")]
use bytes::{Buf, BufMut, Bytes, BytesMut};
use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};

use super::encode;
use super::field::FastqField;
use super::parts::FastqParts;
use crate::error::FastqError;
use crate::utils::check::{check_fastq_sequence, check_quality, check_trailing_cr};
use crate::utils::header;

/// A complete FASTQ record in a single buffer, with one quality byte per sequence byte.
///
/// Records read by [`crate::fastq::FastqReader`] retain their original `@` and `+`
/// markers, header whitespace, and line endings. A nonempty final quality line
/// may omit its newline. [`Self::try_from_field`] and [`Self::try_from_parts`]
/// validate the fields before copying them into a new record.
///
/// Storage conversions keep the complete record. Field accessors return byte
/// slices without the markers or line endings, even with text storage.
///
/// Use [`Self::field`] to borrow the fields for editing, or [`Self::write`] to
/// write FASTQ. To format the fields as text, use [`FastqField::try_str_field`]
/// on the borrowed fields.
///
/// ```
/// use biorill_fastx::fastq::FastqReader;
///
/// let input = b"@read1\r\nAC\r\n+\r\n12\r\n";
/// let mut reader = FastqReader::new(input.as_slice());
/// let record = reader.slice_record()?.unwrap();
/// assert_eq!(record.sequence(), b"AC");
/// assert_eq!(record.quality(), b"12");
/// assert_eq!(record.into_parts().0, input);
/// # Ok::<(), biorill_fastx::error::FastqReadError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqRecord<T> {
    // Construction retains a parsed record or encodes supplied fields, including
    // the framing. Field ranges occur in FASTQ order without overlap. Storage
    // conversions use StringBytes operations that preserve the bytes and their order.
    buf: T,
    ranges: RecordLayout,
}

/// Byte ranges of the four fields in an encoded FASTQ record.
/// Ranges exclude markers and line endings. The header spans its original spacing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordLayout {
    /// The contents after the leading `@`.
    pub header: Range<usize>,
    /// The sequence line.
    pub sequence: Range<usize>,
    /// The contents after the separator marker `+`.
    pub separator: Range<usize>,
    /// The quality line.
    pub quality: Range<usize>,
}

impl<T> FastqRecord<T> {
    /// Borrows the record's buffer, returning `FastqRecord<&T>`.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@read1\nAC\n+\n12\n".as_slice());
    /// let record = reader.vec_record()?.unwrap();
    /// let borrowed: FastqRecord<&Vec<u8>> = record.as_ref();
    /// assert_eq!(borrowed.sequence(), b"AC");
    /// assert_eq!(borrowed.into_parts().0, b"@read1\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    pub fn as_ref(&self) -> FastqRecord<&T> {
        FastqRecord {
            buf: &self.buf,
            ranges: self.ranges.clone(),
        }
    }

    /// Returns the complete record buffer and field byte ranges, consuming `self`.
    pub fn into_parts(self) -> (T, RecordLayout) {
        (self.buf, self.ranges)
    }

    /// Assembles a parsed record without rechecking its buffer or field ranges.
    ///
    /// # Safety
    /// `buf` must contain exactly the complete record parsed by `FastqParser`
    /// to produce `ranges`. Every range must satisfy `start <= end <= buf.len()`
    /// in bytes and select its corresponding field, excluding markers and line
    /// endings. Ranges must occur in FASTQ field order without overlap.
    pub(in crate::fastq::domain) unsafe fn from_parsed(buf: T, ranges: RecordLayout) -> Self {
        Self { buf, ranges }
    }
}

impl<T: StringBytes> FastqRecord<T> {
    /// Borrows the record's buffer through [`Deref`], without copying or revalidating it.
    /// For example, `FastqRecord<String>` becomes `FastqRecord<&str>`.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@read1\nAC\n+\n12\n".as_slice());
    /// let record = reader.vec_record()?.unwrap().try_into_string_record()?;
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

    /// Borrows the header between the leading `@` and the line ending.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r  note\nA\n+\n!\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// assert_eq!(record.header(), b"r  note");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn header(&self) -> &[u8] {
        // SAFETY: the range selects the full header contents within this record.
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.ranges.header.clone())
        }
    }

    /// Borrows the sequence ID and description, splitting the header once.
    #[inline]
    pub fn header_components(&self) -> (&[u8], &[u8]) {
        header::components(self.header())
    }

    /// Borrows the sequence ID up to the first ASCII space in the header.
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        self.header_components().0
    }

    /// Borrows the description, or an empty slice if the header has none.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        self.header_components().1
    }

    /// Returns the sequence.
    #[inline]
    pub fn sequence(&self) -> &[u8] {
        // SAFETY: Parsing or field encoding supplies an in-bounds range, and StringBytes keeps
        // the buffer bytes unchanged.
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.ranges.sequence.clone())
        }
    }

    /// Returns the content after the separator line's `+`. A bare `+` line has empty content.
    #[inline]
    pub fn separator(&self) -> &[u8] {
        // SAFETY: Parsing or field encoding supplies an in-bounds range, and StringBytes keeps
        // the buffer bytes unchanged.
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.ranges.separator.clone())
        }
    }

    /// Returns the quality scores.
    #[inline]
    pub fn quality(&self) -> &[u8] {
        // SAFETY: Parsing or field encoding supplies an in-bounds range, and StringBytes keeps
        // the buffer bytes unchanged.
        unsafe {
            self.buf
                .as_bytes()
                .get_unchecked(self.ranges.quality.clone())
        }
    }

    /// Checks the four fields for a trailing carriage return.
    /// Reports the first field whose contents end in `\r`. CRLF line endings are accepted.
    /// Use [`Self::check_sequence`] to check nucleotides and [`Self::check_quality`]
    /// to check quality scores.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\r\nAC\r\n+\r\n!!\r\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// record.check_format()?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn check_format(&self) -> Result<(), FastqError> {
        self.check_header()?;
        self.check_sequence_format()?;
        self.check_separator()?;
        self.check_quality_format()
    }

    /// Checks the header for a trailing carriage return.
    pub fn check_header(&self) -> Result<(), FastqError> {
        check_trailing_cr("header", self.header()).map_err(FastqError::from)
    }

    /// Checks the sequence for a trailing carriage return.
    pub fn check_sequence_format(&self) -> Result<(), FastqError> {
        check_trailing_cr("sequence", self.sequence()).map_err(FastqError::from)
    }

    /// Checks the contents after the separator marker for a trailing carriage return.
    pub fn check_separator(&self) -> Result<(), FastqError> {
        check_trailing_cr("separator", self.separator()).map_err(FastqError::from)
    }

    /// Checks the quality scores for a trailing carriage return.
    pub fn check_quality_format(&self) -> Result<(), FastqError> {
        check_trailing_cr("quality", self.quality()).map_err(FastqError::from)
    }

    /// Checks for uppercase and lowercase IUPAC nucleotides, including `T` and `U`.
    /// Scans only the sequence, without allocating. Empty sequences are accepted.
    /// See [`FastqField::check_sequence`] for the accepted letters.
    ///
    /// # Errors
    /// Reports the first invalid byte and its zero-based position in the sequence.
    #[inline]
    pub fn check_sequence(&self) -> Result<(), FastqError> {
        check_fastq_sequence(self.sequence())
    }

    /// Checks that quality bytes are in the Phred+33 range `!` through `~` (33–126).
    /// Scans only the quality scores, without allocating. Empty quality scores are accepted.
    ///
    /// # Errors
    /// Returns [`FastqError::Quality`] with the first invalid byte and
    /// its zero-based position in the quality scores.
    #[inline]
    pub fn check_quality(&self) -> Result<(), FastqError> {
        check_quality(self.quality())
    }

    /// Borrows the whole record as a byte slice, including the `@` and `+`
    /// markers and the original line endings.
    ///
    /// # Examples
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r1\nAC\n+\n12\n".as_slice());
    /// let record = reader.vec_record()?.unwrap();
    /// let bytes: FastqRecord<&[u8]> = record.as_slice_record();
    /// assert_eq!(bytes.into_parts().0, b"@r1\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    pub fn as_slice_record(&self) -> FastqRecord<&[u8]> {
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
    /// use biorill_fastx::fastq::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r1\nAC\n+\n12\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// let bytes: FastqRecord<Vec<u8>> = record.into_vec_record();
    /// assert_eq!(bytes.into_parts().0, b"@r1\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    pub fn into_vec_record(self) -> FastqRecord<Vec<u8>> {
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
    pub fn into_boxed_record(self) -> FastqRecord<Box<[u8]>> {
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
    pub fn into_bytes_record(self) -> FastqRecord<Bytes> {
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
    pub fn into_bytes_mut_record(self) -> FastqRecord<BytesMut> {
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
    /// Returns [`Utf8Error`] with the byte offset in the complete record.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r1\nAC\n+\n12\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// let text: FastqRecord<&str> = record.try_str_record().unwrap();
    /// assert_eq!(text.into_parts().0, "@r1\nAC\n+\n12\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_str_record(&self) -> Result<FastqRecord<&str>, Utf8Error> {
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
    /// Returns [`FromUtf8Error`] if any buffer bytes are invalid
    /// UTF-8. The error retains the original buffer without copying or converting
    /// it. Recover that storage with [`stringbytes::FromUtf8Error::into_inner`].
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r1\nAC\n+\n12\n".as_slice());
    /// let record = reader.vec_record()?.unwrap();
    /// let text: FastqRecord<String> = record.try_into_string_record()?;
    /// assert_eq!(text.into_parts().0, "@r1\nAC\n+\n12\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn try_into_string_record(self) -> Result<FastqRecord<String>, FromUtf8Error<T>> {
        // Successful StringBytes text conversions preserve the buffer bytes,
        // keeping the validated field ranges applicable.
        Ok(FastqRecord {
            buf: self.buf.try_into_string()?,
            ranges: self.ranges,
        })
    }

    /// Writes the record with LF line endings.
    ///
    /// # Errors
    /// Returns the writer's error if the record cannot be written in full.
    /// A prefix of the record may already have been written.
    #[inline]
    pub fn write<W: Write + ?Sized>(&self, writer: &mut W) -> io::Result<()> {
        if let Some(record) = self.lf_terminated_bytes() {
            return writer.write_all(record);
        }
        encode::write(
            self.header(),
            b"",
            self.sequence(),
            self.separator(),
            self.quality(),
            writer,
        )
    }

    /// Appends the record to `buf` in the same FASTQ format as [`Self::write`].
    /// Copies the field contents into the buffer.
    ///
    /// Available with the `bytes` feature.
    ///
    /// # Panics
    /// Panics if `buf` cannot accept the record. A prefix may already have been appended.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn encode_into_buf<B: BufMut + ?Sized>(&self, buf: &mut B) {
        if let Some(record) = self.lf_terminated_bytes() {
            // A short fixed slice can still accept a prefix, e.g. b"@r\n" in
            // three bytes. Let the encoder fill it one field at a time.
            if buf.remaining_mut() >= record.len() {
                buf.put_slice(record);
                return;
            }
        }
        encode::encode_into_buf(
            self.header(),
            b"",
            self.sequence(),
            self.separator(),
            self.quality(),
            buf,
        );
    }

    /// Appends the record to `buf` in the same FASTQ format as [`Self::write`].
    /// Copies the field contents and grows the vector if needed.
    #[inline(always)]
    pub fn encode_into_vec(&self, buf: &mut Vec<u8>) {
        if let Some(record) = self.lf_terminated_bytes() {
            buf.extend_from_slice(record);
        } else {
            encode::encode_into_vec(
                self.header(),
                b"",
                self.sequence(),
                self.separator(),
                self.quality(),
                buf,
            );
        }
    }

    #[inline]
    fn lf_terminated_bytes(&self) -> Option<&[u8]> {
        let bytes = self.buf.as_bytes();
        let ranges = &self.ranges;
        let header_ending = ranges.sequence.start - ranges.header.end;
        // The separator range starts after '+', so exclude that marker.
        let sequence_ending = ranges.separator.start - ranges.sequence.end - 1;
        let separator_ending = ranges.quality.start - ranges.separator.end;
        let quality_ending = bytes.len() - ranges.quality.end;
        // LF has width 1 (01), CRLF has width 2 (10), and a missing final
        // ending has width 0 (00). Only four LFs leave bit 0 set in all four.
        ((header_ending & sequence_ending & separator_ending & quality_ending) == 1)
            .then_some(bytes)
    }

    /// Borrows the fields as byte slices.
    /// Replacing fields in the result does not change this record.
    ///
    /// To format the fields as FASTQ text:
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqField, FastqReader};
    ///
    /// let mut reader = FastqReader::new(b"@read1\nAC\n+\n12\n".as_slice());
    /// let record = reader.slice_record()?.unwrap();
    /// let field = record.field();
    /// let text: FastqField<&str> = field.try_str_field().unwrap();
    /// assert_eq!(text.to_string(), "@read1\nAC\n+\n12\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn field(&self) -> FastqField<&[u8]> {
        FastqField::new(
            self.header(),
            self.sequence(),
            self.separator(),
            self.quality(),
        )
    }

    /// Borrows the fields as editable [`FastqParts`].
    /// Replacing fields in the result does not change this record.
    pub fn parts(&self) -> FastqParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastqParts::new(
            seqid,
            description,
            self.sequence(),
            self.separator(),
            self.quality(),
        )
    }
}

impl<'a, T: StringBytes> From<&'a FastqRecord<T>> for FastqRecord<&'a [u8]> {
    /// Borrows the complete record as byte storage, without allocating or copying.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r\r\nAC\r\n+\r\n12\r\n".as_slice());
    /// let record = reader.vec_record()?.unwrap();
    /// let view: FastqRecord<&[u8]> = (&record).into();
    /// assert_eq!(view.into_parts().0, b"@r\r\nAC\r\n+\r\n12\r\n");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    fn from(record: &'a FastqRecord<T>) -> Self {
        record.as_slice_record()
    }
}

impl<'a, T: StringBytes> TryFrom<&'a FastqRecord<T>> for FastqRecord<&'a str> {
    type Error = Utf8Error;

    /// Borrows the complete record as UTF-8 text.
    /// Checks UTF-8 where needed, without allocating or copying.
    ///
    /// # Errors
    /// Returns [`Utf8Error`] with the byte offset in the complete record.
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqReader, FastqRecord};
    ///
    /// let mut reader = FastqReader::new(b"@r\r\nAC\r\n+\r\n12\r\n".as_slice());
    /// let record = reader.vec_record()?.unwrap();
    /// let view: FastqRecord<&str> = (&record).try_into()?;
    /// assert_eq!(view.into_parts().0, "@r\r\nAC\r\n+\r\n12\r\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from(record: &'a FastqRecord<T>) -> Result<Self, Self::Error> {
        record.try_str_record()
    }
}

impl FastqRecord<Vec<u8>> {
    /// Checks the fields and copies them into a new record with the full header.
    /// Nucleotide and quality-character checks are optional.
    ///
    /// # Errors
    /// Returns the first error from [`FastqField::check_format`].
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqField, FastqRecord};
    ///
    /// let field = FastqField::new("r note", "AC", "", "12");
    /// let record = FastqRecord::try_from_field(field)?;
    /// assert_eq!(record.header(), b"r note");
    /// assert_eq!(record.into_parts().0, b"@r note\nAC\n+\n12\n");
    /// # Ok::<(), biorill_fastx::error::FastqError>(())
    /// ```
    pub fn try_from_field<T: StringBytes>(field: FastqField<T>) -> Result<Self, FastqError> {
        field.check_format()?;
        let field = field.as_slice_field();
        let mut buf = Vec::new();
        field.encode_into_vec(&mut buf);
        Ok(Self::from_encoded(
            buf,
            field.sequence().len(),
            field.separator().len(),
            field.quality().len(),
        ))
    }

    /// Checks the parts and copies them into a new record. A nonempty description
    /// follows the sequence ID with one separating space.
    /// Nucleotide and quality-character checks are optional.
    ///
    /// # Errors
    /// Returns the first error from [`FastqParts::check_format`].
    ///
    /// ```
    /// use biorill_fastx::fastq::{FastqParts, FastqRecord};
    ///
    /// let parts = FastqParts::new("r", "note", "AC", "", "12");
    /// let record = FastqRecord::try_from_parts(parts)?;
    /// assert_eq!(record.header(), b"r note");
    /// # Ok::<(), biorill_fastx::error::FastqError>(())
    /// ```
    pub fn try_from_parts<T: StringBytes>(parts: FastqParts<T>) -> Result<Self, FastqError> {
        let parts = parts.as_slice_parts();
        parts.check_format()?;
        let mut buf = Vec::new();
        parts.encode_into_vec(&mut buf);
        Ok(Self::from_encoded(
            buf,
            parts.sequence.len(),
            parts.separator.len(),
            parts.quality.len(),
        ))
    }

    #[inline(always)]
    fn from_encoded(
        buf: Vec<u8>,
        sequence_len: usize,
        separator_len: usize,
        quality_len: usize,
    ) -> Self {
        // Work back from the final LF. Each line ending occupies one byte,
        // and the separator range starts immediately after '+'.
        let quality_end = buf.len() - 1;
        let quality = quality_end - quality_len..quality_end;
        let separator_end = quality.start - 1;
        let separator = separator_end - separator_len..separator_end;
        let sequence_end = separator.start - 2;
        let sequence = sequence_end - sequence_len..sequence_end;
        let header = 1..sequence.start - 1;
        Self {
            buf,
            ranges: RecordLayout {
                header,
                sequence,
                separator,
                quality,
            },
        }
    }
}

impl<T: StringBytes> TryFrom<FastqField<T>> for FastqRecord<Vec<u8>> {
    type Error = FastqError;

    /// Checks and encodes the fields with [`Self::try_from_field`].
    fn try_from(field: FastqField<T>) -> Result<Self, Self::Error> {
        Self::try_from_field(field)
    }
}

impl<T: StringBytes> TryFrom<FastqParts<T>> for FastqRecord<Vec<u8>> {
    type Error = FastqError;

    /// Checks and encodes the parts with [`Self::try_from_parts`].
    fn try_from(parts: FastqParts<T>) -> Result<Self, Self::Error> {
        Self::try_from_parts(parts)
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
    /// use biorill_fastx::fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let record = reader.vec_record()?.unwrap().into_bytes_record();
    /// let field = record.slice_bytes_field();
    /// drop(record);
    /// assert_eq!(field.seqid(), b"r");
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    pub fn slice_bytes_field(&self) -> FastqField<Bytes> {
        let header = self.buf.slice(self.ranges.header.clone());
        FastqField::new(
            header,
            self.buf.slice(self.ranges.sequence.clone()),
            self.buf.slice(self.ranges.separator.clone()),
            self.buf.slice(self.ranges.quality.clone()),
        )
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
    /// use biorill_fastx::fastq::FastqReader;
    ///
    /// let input = b"@r\r\nAC\r\n+\r\n12\r\n";
    /// let mut reader = FastqReader::new(input.as_slice());
    /// let record = reader.bytes_mut_record()?.unwrap().freeze();
    /// assert_eq!(record.into_parts().0.as_ref(), input);
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    pub fn freeze(self) -> FastqRecord<Bytes> {
        // BytesMut::freeze keeps the buffer bytes unchanged, so the field ranges
        // still select the same contents.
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
    /// use biorill_fastx::fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let field = reader.bytes_mut_record()?.unwrap().split_bytes_mut_field();
    /// drop(reader);
    /// assert_eq!(field.seqid(), b"r");
    /// assert_eq!(field.sequence().as_ref(), b"AC");
    /// # Ok::<(), biorill_fastx::error::FastqReadError>(())
    /// ```
    pub fn split_bytes_mut_field(self) -> FastqField<BytesMut> {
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
        // The remaining prefix already owns the header. Skip '@' in place.
        buf.advance(ranges.header.start);
        buf.truncate(ranges.header.len());

        FastqField::new(buf, sequence, separator, quality)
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

#[cfg(test)]
mod tests {
    use std::error::Error;
    use std::io;
    use std::rc::Rc;
    use std::sync::Arc;

    #[cfg(feature = "bytes")]
    use bytes::{Bytes, BytesMut};
    use stringbytes::{StringBytes, Utf8Error};

    use super::{FastqRecord, RecordLayout};
    use crate::error::{FastqError, FormatError};
    use crate::fastq::{FastqField, FastqParts, FastqReader};

    const DATA: &[u8] = b"@read1\tnote\r\nAC\r\n+read1\r\n12\r\n";

    #[test]
    fn try_from_field_encodes_complete_records_and_locates_each_field() {
        for (field, expected_buffer, expected_ranges) in [
            (
                FastqField::new(b"read note".as_slice(), b"A\xff", b"+r", b"12"),
                b"@read note\nA\xff\n++r\n12\n".as_slice(),
                RecordLayout {
                    header: 1..10,
                    sequence: 11..13,
                    separator: 15..17,
                    quality: 18..20,
                },
            ),
            (
                FastqField::new(b"r\t ".as_slice(), b"AC", b"+", b"12"),
                b"@r\t \nAC\n++\n12\n",
                RecordLayout {
                    header: 1..4,
                    sequence: 5..7,
                    separator: 9..10,
                    quality: 11..13,
                },
            ),
            (
                FastqField::new(b"".as_slice(), b"", b"", b""),
                b"@\n\n+\n\n",
                RecordLayout {
                    header: 1..1,
                    sequence: 2..2,
                    separator: 4..4,
                    quality: 5..5,
                },
            ),
            (
                FastqField::new(b"id".as_slice(), b"", b"id", b""),
                b"@id\n\n+id\n\n",
                RecordLayout {
                    header: 1..3,
                    sequence: 4..4,
                    separator: 6..8,
                    quality: 9..9,
                },
            ),
            (
                FastqField::new("读 注".as_bytes(), "é".as_bytes(), b"+r", b"12"),
                "@读 注\né\n++r\n12\n".as_bytes(),
                RecordLayout {
                    header: 1..8,
                    sequence: 9..11,
                    separator: 13..15,
                    quality: 16..18,
                },
            ),
        ] {
            let record = FastqRecord::<Vec<u8>>::try_from_field(field.clone()).unwrap();
            assert_eq!(
                record.header(),
                &expected_buffer[expected_ranges.header.clone()]
            );
            assert_eq!(record.sequence(), *field.sequence());
            assert_eq!(record.separator(), *field.separator());
            assert_eq!(record.quality(), *field.quality());
            let (buffer, ranges) = record.into_parts();
            assert_eq!(buffer, expected_buffer);
            assert_eq!(ranges, expected_ranges);
        }
    }

    #[test]
    fn into_boxed_record_reuses_an_exact_capacity_buffer() {
        let mut record = read_record(DATA);
        record.buf = record.buf.into_boxed_slice().into_vec();
        let pointer = record.buf.as_ptr();
        let boxed = record.into_boxed_record();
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
            let shared = record.into_bytes_record();
            assert_eq!(shared.buf.as_ptr(), pointer);
            assert_eq!(shared.buf.as_ref(), DATA);
            assert_eq!(shared.ranges, ranges());

            let mutable = shared.into_bytes_mut_record();
            let (buffer, returned_ranges) = mutable.into_parts();
            assert_eq!(buffer.as_ptr(), pointer);
            assert_eq!(buffer.capacity(), capacity);
            assert_eq!(buffer.as_ref(), DATA);
            assert_eq!(returned_ranges, ranges());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn slice_bytes_field_shares_storage_and_outlives_the_record() {
        let record = read_record(b"@read1 note\r\nAC\r\n+read1\r\n12\r\n").into_bytes_record();
        let other = record.clone();
        let field = record.slice_bytes_field();
        let (seqid, desc) = record.header_components();
        let (field_seqid, field_desc) = field.header_components();
        assert_eq!(field_seqid.as_ptr(), seqid.as_ptr());
        assert_eq!(field_desc.as_ptr(), desc.as_ptr());
        assert_eq!(field.sequence().as_ptr(), record.sequence().as_ptr());
        assert_eq!(field.separator().as_ptr(), record.separator().as_ptr());
        assert_eq!(field.quality().as_ptr(), record.quality().as_ptr());
        drop(record);
        drop(other);
        assert_eq!(
            field.as_slice_field().into_parts(),
            FastqParts::new(
                b"read1".as_slice(),
                b"note".as_slice(),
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
        let record = reader.bytes_mut_record().unwrap().unwrap();
        let pointer = record.buf.as_ptr();
        let frozen: FastqRecord<Bytes> = record.into();
        drop(reader);
        assert_eq!(frozen.buf.as_ptr(), pointer);
        assert_eq!(frozen.buf.as_ref(), DATA);
        assert_eq!(
            frozen.ranges,
            RecordLayout {
                header: 1..11,
                sequence: 13..15,
                separator: 18..23,
                quality: 25..27
            }
        );
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn split_bytes_mut_field_preserves_the_original_field_addresses() {
        let input = b"@read1 note\r\nA\xff\r\n+read1\r\n12";
        let record = read_record(input).into_bytes_mut_record();
        let pointer = record.buf.as_ptr();
        let field = record.split_bytes_mut_field();
        for (bytes, offset) in [
            (field.seqid(), 1),
            (field.desc(), 7),
            (field.sequence(), 13),
            (field.separator(), 18),
            (field.quality(), 25),
        ] {
            assert_eq!(bytes.as_ptr(), pointer.wrapping_add(offset));
        }
        assert_eq!(
            field.as_slice_field().into_parts(),
            FastqParts::new(
                b"read1".as_slice(),
                b"note".as_slice(),
                b"A\xff",
                b"read1",
                b"12"
            )
        );
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn split_bytes_mut_field_keeps_mutable_regions_disjoint() {
        let record = read_record(DATA).into_bytes_mut_record();
        let mut parts = record.split_bytes_mut_field().into_parts();
        let header = &parts.seqid;
        assert!(header.as_ptr().wrapping_add(header.len()) <= parts.sequence.as_ptr());
        for (previous, next) in [
            (&parts.sequence, &parts.separator),
            (&parts.separator, &parts.quality),
        ] {
            assert!(previous.as_ptr().wrapping_add(previous.capacity()) <= next.as_ptr());
        }
        parts.sequence.resize(parts.sequence.capacity(), b'x');
        parts.separator.resize(parts.separator.capacity(), b'x');
        assert_eq!(
            parts.as_deref(),
            FastqParts::new(
                b"read1\tnote".as_slice(),
                b"".as_slice(),
                b"ACxxx",
                b"read1xx",
                b"12"
            )
        );
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn split_bytes_mut_field_preserves_empty_fields_and_descriptions() {
        let field = FastqField::new(b"".as_slice(), b"", b"", b"");
        let record = FastqRecord::try_from_field(field)
            .unwrap()
            .into_bytes_mut_record();
        assert_eq!(
            record.split_bytes_mut_field().as_deref().into_parts(),
            FastqParts::new(b"".as_slice(), b"".as_slice(), b"", b"", b"")
        );
    }

    #[test]
    fn try_from_parts_rejects_unequal_sequence_and_quality_lengths() {
        let error =
            FastqRecord::<Vec<u8>>::try_from(FastqParts::new("r", "", "AC", "", "1")).unwrap_err();
        assert_eq!(
            error,
            FastqError::Format(FormatError::LengthMismatch {
                sequence_len: 2,
                quality_len: 1
            })
        );
    }

    #[test]
    fn try_from_field_rejects_an_embedded_sequence_newline() {
        let field = FastqField::new("r", "A\nG", "", "!!!");
        assert!(matches!(
            FastqRecord::try_from(field),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "sequence",
                index: 1
            }))
        ));
    }

    #[test]
    fn try_from_field_rejects_unequal_sequence_and_quality_lengths() {
        let field = FastqField::new("r", "AC", "", "!");
        assert!(matches!(
            FastqRecord::try_from_field(field),
            Err(FastqError::Format(FormatError::LengthMismatch {
                sequence_len: 2,
                quality_len: 1
            }))
        ));
    }

    #[test]
    fn try_from_parts_rejects_a_space_in_the_sequence_id() {
        let parts = FastqParts::new("r 1", "", "A", "", "!");
        assert!(matches!(
            FastqRecord::try_from_parts(parts),
            Err(FastqError::Format(FormatError::UnexpectedSpace {
                field: "seqid",
                index: 1
            }))
        ));
    }

    #[test]
    fn checked_constructors_reject_a_final_carriage_return_in_quality() {
        let field = FastqField::new("r note", "AC", "", "!\r");
        let parts = FastqParts::new("r", "note", "AC", "", "!\r");
        for result in [
            FastqRecord::try_from_field(field),
            FastqRecord::try_from_parts(parts),
        ] {
            assert!(matches!(
                result,
                Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                    field: "quality",
                    index: 1
                }))
            ));
        }
    }

    #[test]
    fn check_format_reports_a_trailing_carriage_return_relative_to_each_field() {
        for (input, field, index) in [
            (b"@id\r\r\nAC\n+\n!!\n".as_slice(), "header", 2),
            (b"@id\nA\r\r\n+\n!!\n", "sequence", 1),
            (b"@id\nAC\n+sep\r\r\n!!\n", "separator", 3),
            (b"@id\nAC\n+\n!\r", "quality", 1),
        ] {
            let record = read_record(input);
            assert_eq!(
                record.check_format(),
                Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                    field,
                    index,
                }))
            );
        }
    }

    #[test]
    fn check_sequence_reports_a_field_relative_position() {
        let record = read_record(b"@r\nAu?X\n+\n!!!!\n");
        let error = record.check_sequence().unwrap_err();
        assert_eq!(
            error,
            FastqError::Sequence {
                index: 2,
                byte: b'?'
            }
        );
    }

    #[test]
    fn check_quality_reports_a_field_relative_position() {
        let record = read_record(b"@r\nACGT\n+\n!! ~\n");
        let error = record.check_quality().unwrap_err();
        assert_eq!(
            error,
            FastqError::Quality {
                index: 2,
                byte: b' '
            }
        );
    }

    #[test]
    fn parts_borrow_field_bytes_without_markers_or_line_endings() {
        let record = read_record(DATA);
        let parts = record.parts();
        assert_eq!(
            parts,
            FastqParts::new(
                b"read1\tnote".as_slice(),
                b"".as_slice(),
                b"AC",
                b"read1",
                b"12",
            )
        );
        let header = parts.seqid;
        for (field, start) in [
            (header, 1),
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
        parts.set_seqid(b"new");
        parts.check_format().unwrap();
        let field = parts;
        let mut encoded = Vec::new();
        field.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b"@new\nAC\n+read1\n12\n");
        assert_eq!(record.into_parts().0, DATA);
    }

    #[test]
    fn as_slice_record_borrows_nested_storage_without_changing_ranges() {
        let record = read_nested_record(DATA);
        let pointer = record.buf.as_bytes().as_ptr();
        let borrowed = record.as_slice_record();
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
    fn slice_record_conversions_borrow_the_complete_record() {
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
    fn try_str_record_reports_the_invalid_byte_offset_in_the_complete_record() {
        for invalid_offset in [1, ranges().sequence.start] {
            let mut input = DATA.to_vec();
            input[invalid_offset] = 255;
            let record = read_record(&input);
            let error = record.try_str_record().unwrap_err();
            assert_eq!(error.valid_up_to(), invalid_offset);
            assert_eq!(error.error_len(), Some(1));
        }
    }

    #[test]
    fn owned_storage_conversions_reuse_unique_nested_buffers() {
        let record = read_nested_record(DATA);
        let pointer = record.buf.as_bytes().as_ptr();
        let text = record.try_into_string_record().unwrap();
        let (buffer, text_ranges) = text.as_ref().into_parts();
        assert_eq!(buffer.as_ptr(), pointer);
        assert_eq!(buffer.as_bytes(), DATA);
        assert_eq!(text_ranges, ranges());

        let (buffer, byte_ranges) = text.into_vec_record().into_parts();
        assert_eq!(buffer.as_ptr(), pointer);
        assert_eq!(buffer, DATA);
        assert_eq!(byte_ranges, ranges());
    }

    #[test]
    fn owned_storage_conversions_copy_borrowed_storage_and_outlive_the_source() {
        let (bytes, text) = {
            let source = read_record(DATA);
            let pointer = source.buf.as_ptr();
            let bytes = source.as_ref().into_vec_record();
            let text = source.as_ref().try_into_string_record().unwrap();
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
    fn try_into_string_record_retains_the_complete_invalid_buffer() {
        let mut input = DATA.to_vec();
        input[13] = 255;
        let record = read_record(&input);
        let pointer = record.buf.as_ptr();
        let capacity = record.buf.capacity();
        let error = record.try_into_string_record().unwrap_err();
        assert_eq!(error.utf8_error().valid_up_to(), 13);
        let buffer: Vec<u8> = error.into_inner();
        assert_eq!(buffer, input);
        assert_eq!(buffer.as_ptr(), pointer);
        assert_eq!(buffer.capacity(), capacity);
    }

    #[test]
    fn try_into_string_record_retains_a_borrowed_buffer_on_utf8_error() {
        let record = read_record(b"@r\nA\xff\n+\n12\n");
        let error = record
            .as_slice_record()
            .try_into_string_record()
            .unwrap_err();
        let details = error.source().unwrap().downcast_ref::<Utf8Error>().unwrap();
        assert_eq!(details.valid_up_to(), 4);
        assert_eq!(details.error_len(), Some(1));
        let buffer: &[u8] = error.into_inner();
        assert!(std::ptr::eq(buffer, record.buf.as_slice()));
    }

    #[test]
    fn try_into_string_record_retains_shared_nested_storage_on_utf8_error() {
        let record = read_nested_record(b"@r\nA\xff\n+\n12\n");
        let original = record.buf.clone();
        let error = record.try_into_string_record().unwrap_err();
        assert!(Rc::ptr_eq(error.get_ref(), &original));
        let recovered: Rc<Arc<Vec<u8>>> = error.into_inner();
        assert!(Rc::ptr_eq(&recovered, &original));
    }

    #[test]
    fn field_borrows_only_the_field_contents() {
        let record = read_record(DATA);
        let field = record.field();
        assert_eq!(
            field.into_parts(),
            FastqParts::new(
                b"read1\tnote".as_slice(),
                b"".as_slice(),
                b"AC",
                b"read1",
                b"12",
            )
        );
        let header = record.header();
        assert_eq!(record.field().seqid().as_ptr(), header.as_ptr());
        assert_eq!(
            record.field().sequence().as_ptr(),
            record.sequence().as_ptr()
        );
        assert_eq!(record.field().quality().as_ptr(), record.quality().as_ptr());
    }

    #[test]
    fn from_field_and_reader_agree_on_empty_and_whitespace_descriptions() {
        for (description, encoded) in [
            ("", b"@new\nA\n+\n!\n".as_slice()),
            (" ", b"@new  \nA\n+\n!\n"),
            (" note", b"@new  note\nA\n+\n!\n"),
        ] {
            let parts = FastqParts::new("new", description, "A", "", "!");
            let record = FastqRecord::try_from(parts).unwrap();
            let parsed = read_record(encoded);
            assert_eq!(record, parsed);
            assert_eq!(record.seqid(), b"new");
            assert_eq!(record.desc(), description.as_bytes());
        }
    }

    #[test]
    fn encode_into_vec_normalizes_line_endings_and_preserves_header_spacing() {
        for (input, expected) in [
            (
                b"@r \r\nA\r\n+\r\n!\r\n".as_slice(),
                b"@r \nA\n+\n!\n".as_slice(),
            ),
            (
                b"@read1\r\nA\xff\r\n++read1\r\n12".as_slice(),
                b"@read1\nA\xff\n++read1\n12\n".as_slice(),
            ),
            (
                b"@read1\tnote\r\nA\xff\r\n++read1\r\n12\r\n",
                b"@read1\tnote\nA\xff\n++read1\n12\n",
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
    fn write_normalizes_line_endings_and_preserves_header_spacing() {
        let record = read_record(b"@read1\tnote\r\nA\xff\r\n++read1\r\n12");
        let mut output = b"prefix".to_vec();
        let writer: &mut dyn io::Write = &mut output;
        record.write(writer).unwrap();
        assert_eq!(output, b"prefix@read1\tnote\nA\xff\n++read1\n12\n");
    }

    #[test]
    fn encoders_preserve_field_bytes_for_mixed_and_missing_line_endings() {
        let endings = [b"\n".as_slice(), b"\r\n"];
        let expected = b"@r  note\nA\xff\n++r\n12\n";
        for header in endings {
            for sequence in endings {
                for separator in endings {
                    for quality in [b"\n".as_slice(), b"\r\n", b""] {
                        let input = [
                            b"@r  note".as_slice(),
                            header,
                            b"A\xff",
                            sequence,
                            b"++r",
                            separator,
                            b"12",
                            quality,
                        ]
                        .concat();
                        let record = read_record(&input);
                        let mut output = Vec::new();
                        record.write(&mut output).unwrap();
                        assert_eq!(output, expected);
                        output.clear();
                        record.encode_into_vec(&mut output);
                        assert_eq!(output, expected);
                        #[cfg(feature = "bytes")]
                        {
                            let mut buf = BytesMut::new();
                            record.encode_into_buf(&mut buf);
                            assert_eq!(buf.as_ref(), expected);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn encoders_append_lf_after_a_trailing_carriage_return_in_quality() {
        let record = read_record(b"@r\r\nAC\n+\n!\r");
        let expected = b"@r\nAC\n+\n!\r\n";
        let mut output = Vec::new();
        record.write(&mut output).unwrap();
        assert_eq!(output, expected);
        output.clear();
        record.encode_into_vec(&mut output);
        assert_eq!(output, expected);
        #[cfg(feature = "bytes")]
        {
            let mut output = BytesMut::new();
            record.encode_into_buf(&mut output);
            assert_eq!(output.as_ref(), expected);
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_appends_to_growable_buffers() {
        let record = read_record(DATA);
        let mut vector = b"prefix".to_vec();
        record.encode_into_buf(&mut vector);
        assert_eq!(vector, b"prefix@read1\tnote\nAC\n+read1\n12\n");
        let mut bytes = BytesMut::from(b"prefix".as_slice());
        record.encode_into_buf(&mut bytes);
        assert_eq!(bytes.as_ref(), b"prefix@read1\tnote\nAC\n+read1\n12\n");
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_keeps_the_header_when_a_fixed_buffer_ends_after_it() {
        let record = read_record(b"@r\nAC\n+\n12\n");
        let mut bytes = [0; 3];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            record.encode_into_buf(&mut bytes.as_mut_slice());
        }));
        assert!(result.is_err());
        assert_eq!(&bytes, b"@r\n");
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

    #[expect(
        clippy::redundant_allocation,
        reason = "these tests exercise nested StringBytes storage"
    )]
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
        FastqReader::new(input).vec_record().unwrap().unwrap()
    }

    fn ranges() -> RecordLayout {
        RecordLayout {
            header: 1..11,
            sequence: 13..15,
            separator: 18..23,
            quality: 25..27,
        }
    }
}
