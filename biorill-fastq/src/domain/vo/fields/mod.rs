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
/// Readers keep the entire header. Use [`Self::parts`] to edit the sequence ID or description separately.
///
/// # Examples
///
/// ```
/// use biorill_fastq::FastqFields;
///
/// let mut fields = FastqFields::new("read1", "AC", "", "12");
/// fields.header = "read1 UMI:AC";
/// fields.seq = "C";
/// fields.qual = "2";
/// fields.check_format()?;
/// assert_eq!(fields.to_string(), "@read1 UMI:AC\nC\n+\n2\n");
/// # Ok::<(), biorill_fastq::error::FastqError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqFields<T> {
    /// The complete header after the leading `@`.
    pub header: T,
    /// The sequence on the second line.
    pub seq: T,
    /// The separator text after the leading `+`. A bare `+` gives an empty field.
    pub sep: T,
    /// Quality scores in the order of the sequence.
    pub qual: T,
}

impl<T> FastqFields<T> {
    /// Takes the four fields as supplied. `header` is the text after `@`,
    /// `seq` the sequence, `sep` the separator text after `+`, and `qual` the
    /// quality scores.
    #[inline]
    pub fn new(header: T, seq: T, sep: T, qual: T) -> Self {
        Self {
            header,
            seq,
            sep,
            qual,
        }
    }

    /// Borrows each field, returning `FastqFields<&T>`.
    ///
    /// ```
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new(
    ///     String::from("read1 note"),
    ///     String::from("AC"),
    ///     String::from(""),
    ///     String::from("12"),
    /// );
    /// let borrowed: FastqFields<&String> = fields.as_ref();
    /// assert_eq!(borrowed.seqid(), b"read1");
    /// ```
    #[inline]
    pub fn as_ref(&self) -> FastqFields<&T> {
        FastqFields {
            header: &self.header,
            seq: &self.seq,
            sep: &self.sep,
            qual: &self.qual,
        }
    }

    #[inline(always)]
    fn map_fields<U>(self, map: impl Fn(T) -> U) -> FastqFields<U> {
        FastqFields {
            // Allocate the sequence and quality buffers consecutively when copying to Vec.
            seq: map(self.seq),
            qual: map(self.qual),
            header: map(self.header),
            sep: map(self.sep),
        }
    }
}

impl<T: StringBytes> FastqFields<T> {
    /// Splits the header at the first ASCII space and borrows all five fields.
    /// Changing a component of the result leaves the source unchanged.
    #[inline]
    pub fn parts(&self) -> FastqParts<&[u8]> {
        let (seqid, description) = self.header_components();
        FastqParts::new(
            seqid,
            description,
            self.seq.as_bytes(),
            self.sep.as_bytes(),
            self.qual.as_bytes(),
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
    /// use biorill_fastq::error::FastqError;
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new("r", "AZ", "", "! ");
    /// assert!(fields.check_format().is_ok());
    /// assert_eq!(fields.check_sequence(), Err(FastqError::Sequence { index: 1, byte: b'Z' }));
    /// assert_eq!(fields.check_quality(), Err(FastqError::Quality { index: 1, byte: b' ' }));
    /// ```
    pub fn check_format(&self) -> Result<(), FastqError> {
        self.check_header()?;
        self.check_seq()?;
        self.check_sep()?;
        self.check_qual()?;
        self.check_equal_seq_and_qual()
    }

    /// Rejects a line feed or trailing carriage return in the complete header.
    pub fn check_header(&self) -> Result<(), FastqError> {
        check_single_line("header", self.header.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the sequence.
    pub fn check_seq(&self) -> Result<(), FastqError> {
        check_single_line("seq", self.seq.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return after the separator marker.
    pub fn check_sep(&self) -> Result<(), FastqError> {
        check_single_line("sep", self.sep.as_bytes()).map_err(FastqError::from)
    }

    /// Rejects a line feed or trailing carriage return in the quality scores.
    pub fn check_qual(&self) -> Result<(), FastqError> {
        check_single_line("qual", self.qual.as_bytes()).map_err(FastqError::from)
    }

    /// Checks that the sequence and quality have the same byte length.
    /// A mismatch reports both lengths.
    #[inline]
    pub fn check_equal_seq_and_qual(&self) -> Result<(), FastqError> {
        check_equal_seq_and_qual(self.seq.as_bytes().len(), self.qual.as_bytes().len())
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
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new("r1", "AcUn", "", "!I~I");
    /// fields.check_sequence()?;
    /// # Ok::<(), biorill_fastq::error::FastqError>(())
    /// ```
    #[inline]
    pub fn check_sequence(&self) -> Result<(), FastqError> {
        check_fastq_sequence(self.seq.as_bytes())
    }

    /// Checks that quality bytes are in the Phred+33 range `!` through `~` (33–126).
    /// Scans the quality scores without allocating. Empty quality scores are accepted.
    ///
    /// # Errors
    /// Returns [`FastqError::Quality`] with the first invalid byte and its
    /// zero-based position in the quality scores.
    ///
    /// ```
    /// use biorill_fastq::error::FastqError;
    /// use biorill_fastq::FastqFields;
    ///
    /// let mut fields = FastqFields::new("r1", "ACU", "", "!I~");
    /// fields.check_quality()?;
    ///
    /// fields.qual = "! ~";
    /// let error = fields.check_quality().unwrap_err();
    /// assert_eq!(error, FastqError::Quality { index: 1, byte: b' ' });
    /// # Ok::<(), FastqError>(())
    /// ```
    #[inline]
    pub fn check_quality(&self) -> Result<(), FastqError> {
        check_quality(self.qual.as_bytes())
    }

    /// Borrows each field through [`Deref`].
    /// For example, `FastqFields<Vec<u8>>` becomes `FastqFields<&[u8]>`.
    ///
    /// ```
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new(
    ///     b"read1".to_vec(), b"AC".to_vec(), Vec::new(), b"12".to_vec(),
    /// );
    /// let slices: FastqFields<&[u8]> = fields.as_deref();
    /// assert_eq!(slices.seq, b"AC");
    /// ```
    #[inline]
    pub fn as_deref(&self) -> FastqFields<&T::Target>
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
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new("read1", "AC", "", "12");
    /// let view = fields.as_byte_slice_fields();
    /// assert_eq!(view.seq, b"AC");
    /// ```
    #[inline]
    pub fn as_byte_slice_fields(&self) -> FastqFields<&[u8]> {
        self.as_ref().map_fields(T::as_bytes)
    }

    /// Converts all fields to owned byte vectors, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// ```
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new("r1", "AC", "", "12");
    /// let bytes: FastqFields<Vec<u8>> = fields.into_byte_vec_fields();
    /// assert_eq!(bytes.seq, b"AC");
    /// ```
    #[inline]
    pub fn into_byte_vec_fields(self) -> FastqFields<Vec<u8>> {
        self.map_fields(StringBytes::into_bytes)
    }

    /// Converts the fields to boxed byte slices, consuming `self`.
    /// Reuses storage where possible and copies otherwise. Allocations with
    /// spare capacity may be shrunk to fit the fields.
    ///
    /// ```
    /// use biorill_fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.borrowed_record()?.unwrap();
    /// let fields = record.fields().into_boxed_slice_fields();
    /// assert_eq!(fields.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn into_boxed_slice_fields(self) -> FastqFields<Box<[u8]>> {
        self.map_fields(|value| value.into_bytes().into_boxed_slice())
    }

    /// Converts all fields to [`Bytes`], consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    /// Use [`FastqFields::freeze`] to convert `BytesMut` fields without copying.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new("r", "AC", "", "12");
    /// let fields = fields.into_bytes_fields();
    /// assert_eq!(fields.seq.as_ref(), b"AC");
    /// ```
    #[inline]
    #[cfg(feature = "bytes")]
    pub fn into_bytes_fields(self) -> FastqFields<Bytes> {
        self.map_fields(|value| Bytes::from(value.into_bytes()))
    }

    /// Converts the fields to owned mutable byte buffers, consuming `self`.
    /// Reuses storage where possible and copies otherwise.
    /// See [`StringBytes::into_bytes`] for the costs of each storage type.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.borrowed_record()?.unwrap();
    /// let fields = record.fields().into_bytes_mut_fields();
    /// assert_eq!(fields.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    #[cfg(feature = "bytes")]
    pub fn into_bytes_mut_fields(self) -> FastqFields<BytesMut> {
        // Bytes takes ownership of the vector; converting that unique Bytes
        // into BytesMut transfers the allocation without copying its data.
        self.map_fields(|value| BytesMut::from(Bytes::from(value.into_bytes())))
    }

    /// Borrows all fields as UTF-8 text.
    /// Scans fields for UTF-8 validity where needed, without allocating or copying.
    ///
    /// # Errors
    /// [`FieldUtf8Error`] identifies the first invalid field in record order
    /// and the byte offset of the invalid UTF-8 within that field.
    ///
    /// ```
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new(
    ///     b"r1".to_vec(), b"AC".to_vec(), Vec::new(), b"12".to_vec(),
    /// );
    /// let text = fields.try_str_fields()?;
    /// assert_eq!(text.seq, "AC");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub fn try_str_fields(&self) -> Result<FastqFields<&str>, FieldUtf8Error> {
        fn try_borrow_str<'a, T: StringBytes>(
            field: &'static str,
            value: &'a T,
        ) -> Result<&'a str, FieldUtf8Error> {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        }
        Ok(FastqFields {
            header: try_borrow_str("header", &self.header)?,
            seq: try_borrow_str("seq", &self.seq)?,
            sep: try_borrow_str("sep", &self.sep)?,
            qual: try_borrow_str("qual", &self.qual)?,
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
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new(
    ///     b"r1".as_slice(), b"AC", b"", b"12",
    /// );
    /// let text: FastqFields<String> = fields.try_into_string_fields()?;
    /// assert_eq!(text.seq, "AC");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub fn try_into_string_fields(self) -> Result<FastqFields<String>, FieldFromUtf8Error<T>> {
        let try_into_string = |field, value: T| {
            value
                .try_into_string()
                .map_err(|source| FieldFromUtf8Error { field, source })
        };
        Ok(FastqFields {
            header: try_into_string("header", self.header)?,
            seq: try_into_string("seq", self.seq)?,
            sep: try_into_string("sep", self.sep)?,
            qual: try_into_string("qual", self.qual)?,
        })
    }

    /// Writes the supplied fields with FASTQ markers and LF endings.
    /// Writes all field bytes verbatim, including the complete header.
    /// To validate the fields before writing, call [`Self::check_format`].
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
        encode::write(
            self.header.as_bytes(),
            b"",
            self.seq.as_bytes(),
            self.sep.as_bytes(),
            self.qual.as_bytes(),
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
            self.seq.as_bytes(),
            self.sep.as_bytes(),
            self.qual.as_bytes(),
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
            self.seq.as_bytes(),
            self.sep.as_bytes(),
            self.qual.as_bytes(),
            buf,
        )
    }
}

impl<'a, T: StringBytes> From<&'a FastqFields<T>> for FastqFields<&'a [u8]> {
    /// Borrows the fields as byte slices without allocating or copying.
    /// Replacing fields in the result does not change `field`.
    ///
    /// ```
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new("r", "AC", "", "12");
    /// let view: FastqFields<&[u8]> = (&fields).into();
    /// assert_eq!(view.seq, b"AC");
    /// assert_eq!(view.seq.as_ptr(), fields.seq.as_ptr());
    /// ```
    fn from(fields: &'a FastqFields<T>) -> Self {
        fields.as_byte_slice_fields()
    }
}

#[cfg(feature = "bytes")]
impl FastqFields<BytesMut> {
    /// Converts each field to [`Bytes`], consuming `self` without copying field
    /// bytes or revalidating them.
    ///
    /// Available with the `bytes` feature.
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqReader};
    /// use bytes::BytesMut;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let fields: FastqFields<BytesMut> = reader.bytes_mut_record()?.unwrap().into();
    /// let fields = fields.freeze();
    /// assert_eq!(fields.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn freeze(self) -> FastqFields<Bytes> {
        self.map_fields(BytesMut::freeze)
    }
}

#[cfg(feature = "bytes")]
impl From<FastqFields<BytesMut>> for FastqFields<Bytes> {
    /// Converts each field to `Bytes` without copying its bytes.
    /// Equivalent to [`FastqFields::freeze`].
    fn from(fields: FastqFields<BytesMut>) -> Self {
        fields.freeze()
    }
}

impl<T: StringBytes + fmt::Display> fmt::Display for FastqFields<T> {
    /// Formats the supplied fields with FASTQ markers and LF endings.
    /// Keeps the full header verbatim.
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "@{}", self.header)?;
        write!(formatter, "\n{}\n+{}\n{}\n", self.seq, self.sep, self.qual,)
    }
}

impl<'a> FastqFields<&'a [u8]> {
    /// Splits the header without copying. The parts borrow the original slices.
    #[inline]
    pub fn into_parts(self) -> FastqParts<&'a [u8]> {
        let (seqid, description) = header::components(self.header);
        FastqParts::new(seqid, description, self.seq, self.sep, self.qual)
    }
}

impl FastqFields<Vec<u8>> {
    /// With an empty description, the sequence ID becomes the header through
    /// [`StringBytes::into_bytes`]. Otherwise, copies the ID and description
    /// into a new header with a space between them. The other fields also use
    /// [`StringBytes::into_bytes`].
    pub fn from_parts<T: StringBytes>(parts: FastqParts<T>) -> Self {
        Self::new(
            Self::join_header(parts.seqid, parts.description.as_bytes()),
            parts.seq.into_bytes(),
            parts.sep.into_bytes(),
            parts.qual.into_bytes(),
        )
    }

    #[inline(always)]
    fn join_header(seqid: impl StringBytes, description: &[u8]) -> Vec<u8> {
        if description.is_empty() {
            return seqid.into_bytes();
        }
        let seqid = seqid.as_bytes();
        let mut header = Vec::with_capacity(seqid.len() + 1 + description.len());
        header.extend_from_slice(seqid);
        header.push(b' ');
        header.extend_from_slice(description);
        header
    }

    /// Splits the header into owned fields. The sequence ID keeps the original
    /// vector, and a nonempty description is copied into a new vector. Other fields
    /// keep their allocations.
    pub fn into_parts(self) -> FastqParts<Vec<u8>> {
        let mut seqid = self.header;
        let description = match memchr::memchr(b' ', &seqid) {
            Some(space) => {
                let description = seqid.split_off(space + 1);
                seqid.truncate(space);
                description
            }
            None => Vec::new(),
        };
        FastqParts::new(seqid, description, self.seq, self.sep, self.qual)
    }
}

impl<T: StringBytes> TryFrom<FastqParts<T>> for FastqFields<Vec<u8>> {
    type Error = FastqError;

    /// Checks the parts, then joins them as in [`Self::from_parts`].
    fn try_from(parts: FastqParts<T>) -> Result<Self, Self::Error> {
        parts.check_format()?;
        Ok(Self::from_parts(parts))
    }
}

#[cfg(feature = "bytes")]
impl FastqFields<BytesMut> {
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
        FastqParts::new(seqid, description, self.seq, self.sep, self.qual)
    }
}

#[cfg(feature = "bytes")]
impl FastqFields<Bytes> {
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
        FastqParts::new(seqid, description, self.seq, self.sep, self.qual)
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

    use super::{FastqError, FastqFields, FieldFromUtf8Error};
    use crate::error::FormatError;
    use crate::{FastqParts, FastqReader};

    #[test]
    fn from_parts_reuses_the_sequence_id_buffer_for_an_empty_description() {
        let seqid = b"read1".to_vec();
        let ptr = seqid.as_ptr();
        let parts = FastqParts::new(seqid, Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let fields = FastqFields::from_parts(parts);
        assert_eq!(fields.header, b"read1");
        assert_eq!(fields.header.as_ptr(), ptr);
    }

    #[test]
    fn into_parts_reuses_the_sequence_id_and_body_allocations() {
        let fields = FastqFields::new(
            b"old  note".to_vec(),
            b"AC".to_vec(),
            b"+id".to_vec(),
            b"!!".to_vec(),
        );
        let seqid_pointer = fields.header.as_ptr();
        let sequence_pointer = fields.seq.as_ptr();
        let mut parts = fields.into_parts();
        assert_eq!(parts.seqid, b"old");
        assert_eq!(parts.description, b" note");
        assert_eq!(parts.seqid.as_ptr(), seqid_pointer);
        parts.description = b"new".to_vec();
        let joined = FastqFields::from_parts(parts);
        assert_eq!(joined.header, b"old new");
        assert_eq!(joined.seq.as_ptr(), sequence_pointer);
    }

    #[test]
    fn into_boxed_slice_fields_reuses_exact_capacity_vectors() {
        let fields = vectors(0);
        let pointers = field_pointers(&fields);
        let boxed = fields.into_boxed_slice_fields();
        assert_eq!(field_pointers(&boxed), pointers);
        assert_eq!(boxed.as_byte_slice_fields(), sample_fields());
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn into_bytes_fields_reuses_vectors_with_or_without_spare_capacity() {
        for spare in [0, 32] {
            let fields = vectors(spare);
            let pointers = field_pointers(&fields);
            let shared = fields.into_bytes_fields();
            assert_eq!(field_pointers(&shared), pointers);
            assert_eq!(
                shared.as_byte_slice_fields(),
                FastqFields::new(b"read1 note".as_slice(), b"A\xff", b"read1", b"12")
            );
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn into_bytes_mut_fields_reuses_vectors_with_or_without_spare_capacity() {
        for spare in [0, 32] {
            let fields = vectors(spare);
            let pointers = field_pointers(&fields);
            let capacity = fields.seq.capacity();
            let mutable = fields.into_bytes_mut_fields();
            assert_eq!(field_pointers(&mutable), pointers);
            assert_eq!(mutable.seq.capacity(), capacity);
            assert_eq!(mutable.as_byte_slice_fields(), sample_fields());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn freeze_reuses_split_field_storage() {
        let input = b"@read1 note\r\nA\xff\r\n+read1\r\n12";
        let mut reader = crate::FastqReader::new(input.as_slice());
        let record = reader.bytes_mut_record().unwrap().unwrap();
        let fields: FastqFields<BytesMut> = record.into();
        let pointers = field_pointers(&fields);
        let frozen: FastqFields<Bytes> = fields.into();
        drop(reader);
        assert_eq!(field_pointers(&frozen), pointers);
        assert_eq!(
            frozen.as_byte_slice_fields(),
            FastqFields::new(b"read1 note".as_slice(), b"A\xff", b"read1", b"12")
        );
    }

    #[test]
    fn check_sequence_reports_the_first_invalid_base_without_checking_quality() {
        let fields = FastqFields::new([255u8].as_slice(), b"AU?X", &[255], b"! I~");
        let error = fields.check_sequence().unwrap_err();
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
        let fields = FastqFields::new(
            [255u8].as_slice(),
            b"AU?X",
            &[255],
            &[b'!', b' ', 127, b'~'],
        );
        let error = fields.check_quality().unwrap_err();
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
        let fields = FastqFields::new("r", "AC", "", "I\r");
        assert!(matches!(
            fields.check_qual(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "qual",
                index: 1
            }))
        ));
        let error = fields.check_quality().unwrap_err();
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
        let fields = FastqFields::new(
            String::from("read1 note"),
            String::from("AC"),
            String::new(),
            String::from("12"),
        );
        let borrowed: FastqFields<&String> = fields.as_ref();
        assert!(std::ptr::eq(borrowed.seqid(), fields.seqid()));
        assert!(std::ptr::eq(borrowed.desc(), fields.desc()));
        assert!(std::ptr::eq(borrowed.seq, &fields.seq));
        assert!(std::ptr::eq(borrowed.sep, &fields.sep));
        assert!(std::ptr::eq(borrowed.qual, &fields.qual));
    }

    #[test]
    fn as_deref_follows_exactly_one_level() {
        let wrap = |text: &str| Rc::new(String::from(text));
        let fields = FastqFields::new(wrap("read1"), wrap("AC"), wrap(""), wrap("12"));
        let references = fields.as_ref();
        let borrowed: FastqFields<&Rc<String>> = references.as_deref();
        assert!(std::ptr::eq(borrowed.seq, &fields.seq));
        let dereferenced: FastqFields<&String> = fields.as_deref();
        assert!(std::ptr::eq(dereferenced.seq, fields.seq.as_ref()));
        assert_eq!(dereferenced.seqid(), b"read1");
        assert!(dereferenced.desc().is_empty());
        assert_eq!(dereferenced.seq, "AC");
        assert_eq!(dereferenced.sep, "");
        assert_eq!(dereferenced.qual, "12");
    }

    #[test]
    fn as_byte_slice_fields_borrows_binary_fields_through_nested_storage() {
        let wrap = |bytes: &'static [u8]| Rc::new(Arc::new(Box::<[u8]>::from(bytes)));
        for header in [b"read1".as_slice(), b"read1 \xff".as_slice()] {
            let expected = FastqFields {
                header,
                ..sample_fields()
            };
            let source = FastqFields::new(
                wrap(header),
                wrap(expected.seq),
                wrap(expected.sep),
                wrap(expected.qual),
            );
            let bytes = source.as_byte_slice_fields();
            assert_eq!(bytes, expected);
            for (original, borrowed) in [
                (source.seqid(), bytes.seqid()),
                (source.seq.as_bytes(), bytes.seq),
                (source.sep.as_bytes(), bytes.sep),
                (source.qual.as_bytes(), bytes.qual),
            ] {
                assert_eq!(original.as_ptr(), borrowed.as_ptr());
            }
            assert_eq!(source.desc().as_ptr(), bytes.desc().as_ptr());
        }
    }

    #[test]
    fn into_byte_vec_fields_copies_borrowed_storage_and_preserves_descriptions() {
        for header in [b"read1".as_slice(), b"read1 \xff".as_slice()] {
            let fields = {
                let mut source = vectors(0);
                source.header = header.to_vec();
                let fields = source.as_deref().into_byte_vec_fields();
                assert_eq!(fields.as_deref(), source.as_deref());
                assert_ne!(fields.seqid().as_ptr(), source.seqid().as_ptr());
                fields
            };
            assert_eq!(
                fields.as_deref(),
                FastqFields {
                    header,
                    ..sample_fields()
                },
            );
        }
    }

    #[test]
    fn try_into_string_fields_retains_the_rejected_buffer() {
        let fields = vectors(32);
        let pointer = fields.seq.as_ptr();
        let capacity = fields.seq.capacity();
        let error = fields.try_into_string_fields().unwrap_err();
        let FieldFromUtf8Error { field, source } = error;
        assert_eq!(field, "seq");
        let bytes: Vec<u8> = source.into_inner();
        assert_eq!(bytes, b"A\xff");
        assert_eq!(bytes.as_ptr(), pointer);
        assert_eq!(bytes.capacity(), capacity);
    }

    #[test]
    fn try_into_string_fields_retains_a_borrowed_slice_on_utf8_error() {
        let fields = vectors(0);
        let error = fields
            .as_byte_slice_fields()
            .try_into_string_fields()
            .unwrap_err();
        let details = error.source().unwrap().downcast_ref::<Utf8Error>().unwrap();
        assert_eq!(details.valid_up_to(), 1);
        assert_eq!(details.error_len(), Some(1));
        let FieldFromUtf8Error {
            field: name,
            source,
        } = error;
        assert_eq!(name, "seq");
        let bytes: &[u8] = source.into_inner();
        assert!(std::ptr::eq(bytes, fields.seq.as_slice()));
    }

    #[test]
    fn try_into_string_fields_retains_shared_nested_storage_on_utf8_error() {
        let wrap = |bytes: &[u8]| Rc::new(Arc::new(bytes.to_vec()));
        let original = wrap(&[255]);
        let fields = FastqFields::new(original.clone(), wrap(b"AC"), wrap(b""), wrap(b"12"));
        let error = fields.try_into_string_fields().unwrap_err();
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
    fn try_str_fields_borrows_byte_storage_and_preserves_field_contents() {
        let wrap = |text: &str| text.as_bytes().to_vec();
        for header in ["读1", "读1 说明"] {
            for (seq, qual) in [("AC", "12"), ("", "")] {
                let bytes = FastqFields {
                    header: wrap(header),
                    seq: wrap(seq),
                    sep: wrap("read1"),
                    qual: wrap(qual),
                };
                let borrowed = bytes.try_str_fields().unwrap();
                let slices = bytes.as_byte_slice_fields();
                let from_slices = slices.try_str_fields().unwrap();
                assert_eq!(borrowed, from_slices);
                assert_eq!(borrowed.as_byte_slice_fields(), slices.clone());
                for text in [&borrowed, &from_slices] {
                    for (text, data) in [
                        (text.seqid(), bytes.seqid()),
                        (text.seq.as_bytes(), bytes.seq.as_slice()),
                        (text.sep.as_bytes(), bytes.sep.as_slice()),
                        (text.qual.as_bytes(), bytes.qual.as_slice()),
                    ] {
                        assert_eq!(text.as_ptr(), data.as_ptr());
                    }
                    assert_eq!(text.desc().as_ptr(), bytes.desc().as_ptr());
                }
            }
        }
    }

    #[test]
    fn try_into_string_fields_copies_nonstatic_slices_and_outlives_the_source() {
        for header in ["读1", "读1 说明"] {
            for (seq, qual) in [("AC", "12"), ("", ""), ("é", "12")] {
                let expected = FastqFields {
                    header: String::from(header),
                    seq: String::from(seq),
                    sep: String::from("read1"),
                    qual: String::from(qual),
                };
                let owned = {
                    let source = expected.clone();
                    let slices = source.as_byte_slice_fields();
                    let owned = slices.try_into_string_fields().unwrap();
                    assert_eq!(owned.as_byte_slice_fields(), source.as_byte_slice_fields());
                    for (copied, original) in [
                        (owned.seqid(), source.seqid()),
                        (owned.seq.as_bytes(), source.seq.as_bytes()),
                        (owned.sep.as_bytes(), source.sep.as_bytes()),
                        (owned.qual.as_bytes(), source.qual.as_bytes()),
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
    fn try_into_string_fields_reuses_uniquely_owned_nested_buffers() {
        let wrap = |text: &str| Rc::new(Arc::new(text.as_bytes().to_vec()));
        let fields = FastqFields::new(wrap("read1 note"), wrap("AC"), wrap("read1"), wrap("12"));
        let original = field_pointers(&fields);
        let strings = fields.try_into_string_fields().unwrap();
        assert_eq!(
            strings.as_deref(),
            FastqFields::new("read1 note", "AC", "read1", "12")
        );
        assert_eq!(field_pointers(&strings), original);
    }

    #[test]
    fn text_conversions_report_the_field_containing_invalid_utf8() {
        for (name, invalid, offset) in [
            ("header", b"\xff".as_slice(), 0),
            ("seq", b"A\xff", 1),
            ("sep", b"\xff", 0),
            ("qual", b"1\xff", 1),
        ] {
            let mut fields = valid_fields();
            match name {
                "header" => fields.header = invalid,
                "seq" => fields.seq = invalid,
                "sep" => fields.sep = invalid,
                "qual" => fields.qual = invalid,
                _ => unreachable!(),
            }
            let fields = fields.into_byte_vec_fields();
            let borrowed = fields.try_str_fields().unwrap_err();
            assert_eq!(borrowed.field, name);
            assert_eq!(borrowed.source.valid_up_to(), offset);

            let owned = fields.try_into_string_fields().unwrap_err();
            assert_eq!(owned.field, name);
            assert_eq!(owned.source.utf8_error().valid_up_to(), offset);
            assert_eq!(owned.source.into_inner(), invalid);
        }
    }

    #[test]
    fn to_parts_borrows_the_header_components_and_sequence() {
        let fields = FastqFields::new(
            "read1 note".to_owned(),
            "AC".to_owned(),
            String::new(),
            "12".to_owned(),
        );
        let parts = fields.parts();
        assert_eq!(parts.seqid.as_ptr(), fields.header.as_ptr());
        assert_eq!(
            parts.description.as_ptr(),
            fields.header.as_bytes()[6..].as_ptr()
        );
        assert_eq!(parts.seq.as_ptr(), fields.seq.as_ptr());
    }

    #[test]
    fn encode_into_vec_reads_shared_str_storage() {
        let wrap = Rc::<str>::from;
        let fields = FastqFields::new(wrap("read1 note"), wrap("AC"), wrap(""), wrap("12"));
        let mut encoded = Vec::new();
        fields.encode_into_vec(&mut encoded);
        assert_eq!(encoded, b"@read1 note\nAC\n+\n12\n");
    }

    #[test]
    fn check_header_accepts_a_title_even_when_the_sequence_spans_two_lines() {
        let fields = FastqFields::new("r note", "A\nC", "", "!!");
        fields.check_header().unwrap();
    }

    #[test]
    fn check_format_reports_a_newline_in_the_header() {
        let fields = FastqFields::new("r\nnote", "A", "", "!");
        assert!(matches!(
            fields.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "header",
                index: 1
            }))
        ));
    }

    #[test]
    fn check_format_rejects_line_feeds_in_sequence_separator_and_quality() {
        let seq = FastqFields::new("r", "AC\n", "", "12");
        assert!(matches!(
            seq.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "seq",
                index: 2
            }))
        ));
        let sep = FastqFields::new("r", "AC", "+\n", "12");
        assert!(matches!(
            sep.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "sep",
                index: 1
            }))
        ));
        let qual = FastqFields::new("r", "AC", "", "1\n");
        assert!(matches!(
            qual.check_format(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "qual",
                index: 1
            }))
        ));
    }

    #[test]
    fn check_format_reports_a_trailing_carriage_return_in_each_line() {
        let header = FastqFields::new("id\r", "A", "", "!");
        assert!(matches!(
            header.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "header",
                index: 2
            }))
        ));
        let seq = FastqFields::new("id", "A\r", "", "!!");
        assert!(matches!(
            seq.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "seq",
                index: 1
            }))
        ));
        let sep = FastqFields::new("id", "A", "\r", "!");
        assert!(matches!(
            sep.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "sep",
                index: 0
            }))
        ));
        let qual = FastqFields::new("id", "A", "", "\r");
        assert!(matches!(
            qual.check_format(),
            Err(FastqError::Format(FormatError::TrailingCarriageReturn {
                field: "qual",
                index: 0
            }))
        ));
    }

    #[test]
    fn check_format_accepts_interior_carriage_returns() {
        let fields = FastqFields::new("a\rb", "A\rC", "x\ry", "!\r!");
        fields.check_format().unwrap();
    }

    #[test]
    fn check_format_rejects_unequal_sequence_and_quality_lengths() {
        let mut input = valid_fields();
        input.qual = b"1";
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
        let mut fields = FastqFields::new(*b"read", *b"ACGT", *b"read", *b"1234");
        fields.header = *b"r\t x";
        let mut parts = fields.parts();
        parts.seqid = b"next";
        assert_eq!(parts.description, b"x");
        assert_eq!(fields.header, *b"r\t x");
    }

    #[test]
    fn encoding_parts_after_replacing_the_seqid_keeps_the_original_description() {
        let mut reader = FastqReader::new(b"@old  original\nAC\n+\n!!\n".as_slice());
        let mut parts = reader.owned_fields().unwrap().unwrap().into_parts();
        parts.seqid = b"new".to_vec();
        let expected = b"@new  original\nAC\n+\n!!\n";
        let mut encoded = Vec::new();
        parts.encode_into_vec(&mut encoded);
        assert_eq!(encoded, expected);
        encoded.clear();
        parts.write(&mut encoded).unwrap();
        assert_eq!(encoded, expected);
        #[cfg(feature = "bytes")]
        {
            encoded.clear();
            parts.encode_into_buf(&mut encoded);
            assert_eq!(encoded, expected);
        }
    }

    #[test]
    fn full_header_validation_keeps_the_original_utf8_error_storage() {
        let fields = FastqFields::new(b"r\t\xff".to_vec(), vec![b'A'], vec![], vec![b'!']);
        let err = fields.try_into_string_fields().unwrap_err();
        let FieldFromUtf8Error { field, source } = err;
        assert_eq!(field, "header");
        assert_eq!(source.into_inner(), b"r\t\xff");
    }

    #[test]
    fn lengths_can_be_checked_after_editing_the_fields_independently() {
        let mut fields = valid_fields();
        fields.seq = b"A";
        let mismatch = fields.check_equal_seq_and_qual().unwrap_err();
        assert_eq!(
            mismatch,
            FastqError::Format(FormatError::LengthMismatch {
                sequence_len: 1,
                quality_len: 2
            })
        );
        fields.qual = b"!";
        assert!(fields.check_format().is_ok());
    }

    #[test]
    fn writing_edited_fields_preserves_embedded_line_feeds() {
        let mut fields = valid_fields();
        fields.seq = b"A\nC";
        fields.qual = b"!\n!";
        fields.sep = b"r\nnote";
        assert!(matches!(
            fields.check_seq(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "seq",
                index: 1
            }))
        ));
        assert!(matches!(
            fields.check_sep(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "sep",
                index: 1
            }))
        ));
        assert!(matches!(
            fields.check_qual(),
            Err(FastqError::Format(FormatError::UnexpectedLineFeed {
                field: "qual",
                index: 1
            }))
        ));
        let mut output = Vec::new();
        fields.write(&mut output).unwrap();
        assert_eq!(output, b"@read1 description\nA\nC\n+r\nnote\n!\n!\n");
    }

    #[test]
    fn separator_content_is_retained_without_trimming_or_inserting_a_marker() {
        for sep in [b"".as_slice(), b"read1", b"+read1", b"++", b" \tread1 \t"] {
            let input = FastqFields::new(b"read1".as_slice(), b"AC", sep, b"12");
            assert_eq!(input.sep, sep);
            let fields = input.clone();
            assert_eq!(fields.sep, sep);
            assert_eq!(fields.sep.as_ptr(), sep.as_ptr());
            assert_eq!(fields, input);

            let mut fields = valid_fields();
            fields.sep = sep;
            assert_eq!(fields.sep, sep);
            assert_eq!(fields.sep.as_ptr(), sep.as_ptr());
        }
    }

    #[test]
    fn display_formats_descriptions_and_empty_fields() {
        for (input, expected) in [
            (FastqFields::new("r", "AC", "", "12"), "@r\nAC\n+\n12\n"),
            (FastqFields::new("r  ", "AC", "", "12"), "@r  \nAC\n+\n12\n"),
            (
                FastqFields::new("r 说明", "AC", "r", "12"),
                "@r 说明\nAC\n+r\n12\n",
            ),
            (FastqFields::new("", "", "", ""), "@\n\n+\n\n"),
            (FastqFields::new("  ", "", "", ""), "@  \n\n+\n\n"),
        ] {
            let fields = input;
            assert_eq!(fields.to_string(), expected);
            assert_eq!(format!("{fields:#}"), expected);
            let owned = fields.try_into_string_fields().unwrap();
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

        let fields = FastqFields {
            header: "read1 说明",
            seq: "AC",
            sep: "read1",
            qual: "12",
        };
        let owned = fields.clone().try_into_string_fields().unwrap();
        for value in [&fields as &dyn fmt::Display, &owned] {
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
        assert_eq!(fields.to_string(), "@read1 说明\nAC\n+read1\n12\n");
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
            let fields = FastqFields::new(header, b"A\xff", b"+read1", b"12");
            let mut encoded = Vec::new();
            fields.encode_into_vec(&mut encoded);
            assert_eq!(encoded, expected);
        }
    }

    #[test]
    fn encode_into_vec_appends_without_reallocating_when_capacity_is_available() {
        let fields = FastqFields::new("r", "AC", "", "12");
        let mut encoded = Vec::with_capacity(64);
        encoded.extend_from_slice(b"prefix");
        let pointer = encoded.as_ptr();
        fields.encode_into_vec(&mut encoded);
        fields.encode_into_vec(&mut encoded);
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
            let fields = FastqFields::new(header, b"A\xff", b"+read1", b"12");
            let mut output = b"prefix".to_vec();
            let writer: &mut dyn io::Write = &mut output;
            fields.write(writer).unwrap();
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
            let fields = FastqFields::new(header, b"A\xff", b"+read1", b"12");
            let mut vector = b"prefix".to_vec();
            fields.encode_into_buf(&mut vector);
            assert_eq!(vector, [b"prefix".as_slice(), expected].concat());
            let mut bytes = BytesMut::from(b"prefix".as_slice());
            fields.encode_into_buf(&mut bytes);
            assert_eq!(bytes.as_ref(), [b"prefix".as_slice(), expected].concat());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_fills_fixed_and_chained_buffers() {
        let fields = FastqFields::new("r", "AC", "", "12");
        let expected = b"@r\nAC\n+\n12\n";
        let mut storage = [0; 11];
        let mut target = storage.as_mut_slice();
        fields.encode_into_buf(&mut target);
        assert!(target.is_empty());
        assert_eq!(&storage, expected);
        for split in 0..=expected.len() {
            let (first, second) = storage.split_at_mut(split);
            first.fill(0);
            second.fill(0);
            fields.encode_into_buf(&mut first.chain_mut(second));
            assert_eq!(&storage, expected);
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn encode_into_buf_panics_when_a_fixed_buffer_is_too_small() {
        let fields = FastqFields::new("r", "AC", "", "12");
        let expected = b"@r\nAC\n+\n12\n";
        for capacity in 0..expected.len() {
            let mut storage = vec![0; capacity];
            let mut target = storage.as_mut_slice();
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                fields.encode_into_buf(&mut target);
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
        let fields = FastqFields::new("r", "AC", "", "12");
        let mut writer = ShortWriter {
            output: Vec::new(),
            interrupted: false,
        };
        fields.write(&mut writer).unwrap();
        assert_eq!(writer.output, b"@r\nAC\n+\n12\n");
        assert!(writer.interrupted);
    }

    #[test]
    fn write_reports_a_full_output_buffer_and_keeps_the_written_prefix() {
        let fields = FastqFields::new("r", "AC", "", "12");
        let expected = b"@r\nAC\n+\n12\n";
        for capacity in 0..expected.len() {
            let mut storage = vec![0; capacity];
            let mut writer = storage.as_mut_slice();
            let error = fields.write(&mut writer).unwrap_err();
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

        let fields = FastqFields::new("r note", "AC", "r", "12");
        let expected = b"@r note\nAC\n+r\n12\n";
        for limit in 0..expected.len() {
            let mut writer = LimitedWriter {
                output: Vec::new(),
                limit,
                interrupted: false,
                failed: false,
                calls_after_failure: 0,
            };
            let result = fields.write(&mut writer);
            assert_eq!(result.unwrap_err().kind(), io::ErrorKind::Other);
            assert_eq!(writer.output, expected[..limit]);
            assert!(writer.failed);
            assert_eq!(writer.calls_after_failure, 0);
        }
    }

    #[test]
    fn write_leaves_flushing_to_the_caller() {
        let fields = FastqFields::new("r", "AC", "", "12");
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
        fields.write(&mut writer).unwrap();
        assert!(writer.get_ref().0.is_empty());
        assert_eq!(writer.flush().unwrap_err().kind(), io::ErrorKind::Other);
        assert_eq!(&writer.get_ref().0, expected);
    }

    #[test]
    fn into_byte_vec_fields_reuses_uniquely_owned_nested_buffers() {
        let wrap = |bytes: &[u8]| Rc::new(Arc::new(bytes.to_vec()));
        let fields = FastqFields::new(
            wrap(b"read1 note"),
            wrap(b"A\xff"),
            wrap(b"read1"),
            wrap(b"12"),
        );
        let pointers = field_pointers(&fields);
        let owned = fields.into_byte_vec_fields();
        assert_eq!(field_pointers(&owned), pointers);
        assert_eq!(
            owned.as_byte_slice_fields(),
            FastqFields::new(b"read1 note".as_slice(), b"A\xff", b"read1", b"12",)
        );
    }

    fn field_pointers<T: StringBytes>(fields: &FastqFields<T>) -> FastqFields<*const u8> {
        FastqFields {
            header: fields.header.as_bytes().as_ptr(),
            seq: fields.seq.as_bytes().as_ptr(),
            sep: fields.sep.as_bytes().as_ptr(),
            qual: fields.qual.as_bytes().as_ptr(),
        }
    }

    fn valid_fields() -> FastqFields<&'static [u8]> {
        FastqFields {
            header: b"read1 description".as_slice(),
            seq: b"AC",
            sep: b"read1",
            qual: b"12",
        }
    }

    fn vectors(spare: usize) -> FastqFields<Vec<u8>> {
        let allocate = |bytes: &[u8]| {
            let mut data = Vec::with_capacity(bytes.len() + spare);
            data.extend_from_slice(bytes);
            data
        };
        FastqFields {
            header: allocate(b"read1 note"),
            seq: allocate(b"A\xff"),
            sep: allocate(b"read1"),
            qual: allocate(b"12"),
        }
    }

    fn sample_fields() -> FastqFields<&'static [u8]> {
        FastqFields {
            header: b"read1 note".as_slice(),
            seq: b"A\xff",
            sep: b"read1",
            qual: b"12",
        }
    }
}
