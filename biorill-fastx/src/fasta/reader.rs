use std::io::{BufRead, Read};

#[cfg(feature = "bytes")]
use bytes::BytesMut;
use bytesreader::policy::DefaultPolicy;
use bytesreader::BytesReader;
use stringbytes::StringBytes;

use super::domain::parser::{FastaParser, ParsingStep};
use crate::error::FastaReadError;
use crate::fasta::{FastaField, FastaRecord};

/// A buffered FASTA reader for single-line and wrapped sequences.
///
/// A `>` at the beginning of a line starts a record. Whitespace-only lines before
/// the first header are skipped. Sequence bytes, including spaces, are retained.
/// Consecutive headers produce an empty sequence. Both LF and CRLF are accepted,
/// and the final line can end at EOF. Reading leaves the sequence alphabet unchecked.
///
/// ```
/// use biorill_fastx::fasta::FastaReader;
///
/// let mut reader = FastaReader::new(b">r1 sample\r\nAC\r\nGU\n>r2\nMELK".as_slice());
/// let record = reader.slice_record()?.unwrap();
/// assert_eq!(record.desc(), b"sample");
/// record.check_sequence()?;
/// let protein = reader.vec_field()?.unwrap();
/// assert!(protein.sequence().eq([b"MELK"]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct FastaReader<R: Read> {
    reader: BytesReader<R, DefaultPolicy>,
    parser: FastaParser,
    offset: u64,
}

impl<R: Read> FastaReader<R> {
    /// Creates a reader with the default buffer capacity.
    pub fn new(source: R) -> Self {
        Self::with_capacity(8 << 10, source)
    }

    /// Creates a reader with room for at least `capacity` bytes.
    /// The buffer grows to fit the longest record. Zero defers the first allocation.
    pub fn with_capacity(capacity: usize, source: R) -> Self {
        Self {
            reader: BytesReader::with_capacity(capacity, source),
            parser: FastaParser::default(),
            offset: 0,
        }
    }

    /// Returns the zero-based byte offset in the input.
    /// It advances past each returned record and each skipped blank line, including their line endings.
    ///
    /// ```
    /// use biorill_fastx::fasta::FastaReader;
    ///
    /// let mut reader = FastaReader::new(b">a\r\nAC\r\n>b\n".as_slice());
    /// assert_eq!(reader.offset(), 0);
    /// assert_eq!(reader.slice_record()?.unwrap().header(), b"a");
    /// assert_eq!(reader.offset(), 8);
    /// # Ok::<(), biorill_fastx::error::FastaReadError>(())
    /// ```
    pub fn offset(&self) -> u64 {
        self.offset
    }

    /// Borrows the next complete record, or returns `None` at EOF.
    /// Buffer growth can allocate and copy while reading a record.
    ///
    /// # Errors
    /// Returns [`FastaReadError::Read`] for input errors, or [`FastaReadError::Parse`]
    /// if the first nonblank line lacks a `>` marker.
    /// Returns [`FastaReadError::OffsetOverflow`] if the byte count would exceed `u64::MAX`.
    /// Reading again after a parse error retries that same line.
    pub fn slice_record(&mut self) -> Result<Option<FastaRecord<&[u8]>>, FastaReadError> {
        self.read_with(|reader, len| reader.take_view(..len, None))
    }

    /// Copies the next complete record into its own vector. Returns `None` at EOF.
    pub fn vec_record(&mut self) -> Result<Option<FastaRecord<Vec<u8>>>, FastaReadError> {
        self.read_with(|reader, len| reader.take_view(..len, None).to_vec())
    }

    /// Takes ownership of the next record without copying its completed bytes.
    /// Returns `None` at EOF. Reading may allocate or move buffered data.
    #[cfg(feature = "bytes")]
    pub fn bytes_mut_record(&mut self) -> Result<Option<FastaRecord<BytesMut>>, FastaReadError> {
        self.read_with(|reader, len| reader.take_bytes(..len, None))
    }

    /// Borrows the next header and sequence with its original wrapping.
    pub fn slice_field(&mut self) -> Result<Option<FastaField<&[u8]>>, FastaReadError> {
        Ok(self.slice_record()?.map(FastaField::from))
    }

    /// Copies the next header and joins its sequence lines into one byte vector.
    /// Both fields can outlive the reader. Returns `None` at EOF.
    pub fn vec_field(&mut self) -> Result<Option<FastaField<Vec<u8>>>, FastaReadError> {
        Ok(self.slice_record()?.map(FastaField::<Vec<u8>>::from_record))
    }

    fn read_with<'a, T: StringBytes>(
        &'a mut self,
        take: impl FnOnce(&'a mut BytesReader<R, DefaultPolicy>, usize) -> T,
    ) -> Result<Option<FastaRecord<T>>, FastaReadError> {
        let mut eof = false;
        loop {
            let buf = if eof {
                self.reader.buffer()
            } else {
                self.reader.fill_buf()?
            };
            if buf.is_empty() {
                return Ok(None);
            }
            match self.parser.parse(buf, eof, self.offset)? {
                ParsingStep::Complete {
                    len,
                    header_end,
                    sequence_start,
                } => {
                    self.advance_offset(len)?;
                    // SAFETY: each caller takes exactly this prefix of the buffer just parsed.
                    return Ok(Some(unsafe {
                        FastaRecord::from_parsed(
                            take(&mut self.reader, len),
                            header_end,
                            sequence_start,
                        )
                    }));
                }
                ParsingStep::Skip(len) => {
                    self.advance_offset(len)?;
                    self.reader.consume(len);
                }
                ParsingStep::NeedMore => eof = self.reader.read_more()? == 0,
            }
        }
    }

    fn advance_offset(&mut self, len: usize) -> Result<(), FastaReadError> {
        self.offset = self
            .offset
            .checked_add(len as u64)
            .ok_or(FastaReadError::OffsetOverflow)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::io::{self, Read};

    use super::FastaReader;
    use crate::error::FastaReadError;

    #[test]
    fn short_reads_preserve_wrapping_and_leave_the_next_marker_in_place() {
        let first = b">a  note\r\nAC\r\n\nG>T\n";
        let input = [b" \t\n".as_slice(), first, b">b\n>last"].concat();
        struct ShortReads<'a> {
            bytes: &'a [u8],
            limit: usize,
        }
        impl Read for ShortReads<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let count = buf.len().min(self.limit);
                self.bytes.read(&mut buf[..count])
            }
        }
        for limit in 1..=input.len() {
            let mut reader = FastaReader::with_capacity(
                0,
                ShortReads {
                    bytes: &input,
                    limit,
                },
            );
            let record = reader.slice_record().unwrap().unwrap();
            assert_eq!(record.seqid(), b"a");
            assert_eq!(record.desc(), b" note");
            assert!(record.sequence().eq([b"AC".as_slice(), b"", b"G>T"]));
            assert_eq!(record.into_parts().0, first);
            assert_eq!(reader.offset(), 22);
            assert_eq!(
                reader.vec_record().unwrap().unwrap().into_parts().0,
                b">b\n"
            );
            assert_eq!(reader.offset(), 25);
            assert_eq!(
                reader.vec_record().unwrap().unwrap().into_parts().0,
                b">last"
            );
            assert_eq!(reader.offset(), 30);
            assert!(reader.slice_record().unwrap().is_none());
        }
    }

    #[test]
    fn invalid_first_line_can_be_retried_with_the_same_position() {
        let mut reader = FastaReader::with_capacity(1, b" \t\r\nno header".as_slice());
        for _ in 0..2 {
            let Err(FastaReadError::Parse { source }) = reader.slice_record() else {
                panic!("expected an invalid FASTA header");
            };
            assert_eq!(source.offset(), 4);
            assert_eq!(source.text(), "no header");
            assert_eq!(reader.offset(), 4);
        }
    }

    #[test]
    fn blank_input_has_no_records() {
        let mut reader = FastaReader::new(b"\n\r\n \t".as_slice());
        assert!(reader.slice_record().unwrap().is_none());
        assert_eq!(reader.offset(), 5);
        assert!(reader.vec_field().unwrap().is_none());
    }

    #[test]
    fn a_refill_error_preserves_the_partial_sequence_line() {
        struct Source(u8);
        impl Read for Source {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                self.0 += 1;
                let bytes = match self.0 {
                    1 => b">r\nAC".as_slice(),
                    2 => return Err(io::ErrorKind::Interrupted.into()),
                    3 => b"GT\n",
                    _ => b"",
                };
                buf[..bytes.len()].copy_from_slice(bytes);
                Ok(bytes.len())
            }
        }
        let mut reader = FastaReader::new(Source(0));
        assert!(
            matches!(reader.slice_record(), Err(FastaReadError::Read(e)) if e.kind() == io::ErrorKind::Interrupted)
        );
        assert_eq!(reader.offset(), 0);
        let field = reader.vec_field().unwrap().unwrap();
        assert!(field.sequence().eq([b"ACGT"]));
        assert_eq!(reader.offset(), 8);
    }

    #[test]
    fn a_record_beyond_the_maximum_offset_can_be_retried_without_wrapping() {
        let mut reader = FastaReader::new(b">a\n>b\n".as_slice());
        reader.offset = u64::MAX - 3;
        assert_eq!(reader.slice_record().unwrap().unwrap().header(), b"a");
        assert_eq!(reader.offset(), u64::MAX);
        for _ in 0..2 {
            assert!(matches!(
                reader.slice_record(),
                Err(FastaReadError::OffsetOverflow)
            ));
            assert_eq!(reader.offset(), u64::MAX);
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn frozen_records_outlive_the_reader() {
        let mut reader = FastaReader::new(b">first\r\nAA\n>second\nTT".as_slice());
        let first = reader.bytes_mut_record().unwrap().unwrap().freeze();
        let second = reader.bytes_mut_record().unwrap().unwrap();
        drop(reader);
        assert_eq!(&first.into_parts().0[..], b">first\r\nAA\n");
        assert_eq!(&second.into_parts().0[..], b">second\nTT");
    }
}
