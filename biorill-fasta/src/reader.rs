use std::io::{BufRead, Read};

use bytes::BytesMut;
use bytesreader::policy::DefaultPolicy;
use bytesreader::BytesReader;
use stringbytes::StringBytes;

use super::domain::parser::{FastaParser, ParsingStep, ReadingState};
use crate::error::FastaReadError;
use crate::{FastaEntry, FastaFields, FastaParts, RecordLayout};

/// A buffered FASTA reader for single-line and wrapped sequences.
///
/// A `>` at the beginning of a line starts a record. Whitespace-only lines before
/// the first header are skipped. Sequence bytes, including spaces, are retained.
/// Consecutive headers produce an empty sequence. Both LF and CRLF are accepted,
/// and the final line can end at EOF. Reading leaves the sequence alphabet unchecked.
///
/// ```
/// use biorill_fasta::FastaReader;
///
/// let mut reader = FastaReader::new(b">r1 sample\r\nAC\r\nGU\n>r2\nMELK".as_slice());
/// let record = reader.borrowed_entry()?.unwrap();
/// assert_eq!(record.desc(), b"sample");
/// record.check_sequence()?;
/// let protein = reader.owned_fields()?.unwrap();
/// assert!(protein.seq_lines().eq([b"MELK"]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct FastaReader<R: Read> {
    reader: BytesReader<R, DefaultPolicy>,
    parser: FastaParser,
    state: ReadingState,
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
            parser: FastaParser,
            state: ReadingState::default(),
        }
    }

    /// Returns the zero-based byte offset in the input.
    /// It advances past each returned record and each skipped blank line, including their line endings.
    /// A leading blank line without a final newline is retained at EOF.
    ///
    /// ```
    /// use biorill_fasta::FastaReader;
    ///
    /// let mut reader = FastaReader::new(b">a\r\nAC\r\n>b\n".as_slice());
    /// assert_eq!(reader.offset(), 0);
    /// assert_eq!(reader.borrowed_entry()?.unwrap().header(), b"a");
    /// assert_eq!(reader.offset(), 8);
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    #[inline]
    pub fn offset(&self) -> u64 {
        self.state.offset()
    }

    /// Borrows the next complete record, or returns `None` at EOF.
    /// Buffer growth can allocate and copy while reading a record.
    ///
    /// # Errors
    /// Returns [`FastaReadError::Read`] for input errors, or [`FastaReadError::Parse`]
    /// if the first nonblank line lacks a `>` marker.
    /// Returns [`FastaReadError::OffsetOverflow`] if the byte count would exceed `u64::MAX`.
    /// Reading again after a parse error retries that same line.
    #[inline]
    pub fn borrowed_entry(&mut self) -> Result<Option<FastaEntry<&[u8]>>, FastaReadError> {
        self.read_with(|reader, len| reader.take_view(..len, None))
    }

    /// Copies the next complete record into its own vector. Returns `None` at EOF.
    #[inline]
    pub fn owned_entry(&mut self) -> Result<Option<FastaEntry<Vec<u8>>>, FastaReadError> {
        self.read_with(|reader, len| reader.take_view(..len, None).to_vec())
    }

    /// Takes ownership of the next record without copying its completed bytes.
    /// Returns `None` at EOF. Reading may allocate or move buffered data.
    #[inline]
    pub fn bytes_mut_entry(&mut self) -> Result<Option<FastaEntry<BytesMut>>, FastaReadError> {
        self.read_with(|reader, len| reader.take_bytes(..len, None))
    }

    /// Borrows the next header and sequence with its original wrapping.
    #[inline]
    pub fn borrowed_fields(&mut self) -> Result<Option<FastaFields<&[u8]>>, FastaReadError> {
        Ok(self.borrowed_entry()?.map(FastaFields::from))
    }

    /// Copies the next header text and sequence body into separate vectors.
    /// The sequence keeps its original line endings. Returns `None` at EOF.
    #[inline]
    pub fn owned_fields(&mut self) -> Result<Option<FastaFields<Vec<u8>>>, FastaReadError> {
        Ok(self
            .borrowed_fields()?
            .map(FastaFields::into_byte_vec_fields))
    }

    /// Borrows the next sequence ID, description, and wrapped sequence.
    /// Returns `None` at EOF. The first ASCII space separates the ID and description.
    #[inline]
    pub fn borrowed_parts(&mut self) -> Result<Option<FastaParts<&[u8]>>, FastaReadError> {
        Ok(self.borrowed_entry()?.map(FastaParts::from))
    }

    /// Copies the three components returned by [`Self::borrowed_parts`] into
    /// independent vectors. They can outlive the reader. Returns `None` at EOF.
    #[inline]
    pub fn owned_parts(&mut self) -> Result<Option<FastaParts<Vec<u8>>>, FastaReadError> {
        Ok(self.borrowed_entry()?.map(FastaParts::from))
    }

    #[inline(always)]
    fn read_with<'a, T: StringBytes>(
        &'a mut self,
        take: impl FnOnce(&'a mut BytesReader<R, DefaultPolicy>, usize) -> T,
    ) -> Result<Option<FastaEntry<T>>, FastaReadError> {
        let finish = |this: &'a mut Self, len, header_end, sequence_start| {
            this.state.consume(len)?;
            let buf = take(&mut this.reader, len);
            // SAFETY: take extracts exactly the prefix whose header and sequence were parsed.
            Ok(Some(unsafe {
                FastaEntry::from_parsed(
                    buf,
                    RecordLayout {
                        header_end,
                        sequence_start,
                    },
                )
            }))
        };
        loop {
            let buf = self.reader.fill_buf()?;
            if buf.is_empty() {
                return Ok(None);
            }
            match self.parser.parse(buf, &mut self.state)? {
                ParsingStep::Complete {
                    len,
                    header_end,
                    sequence_start,
                } => return finish(self, len, header_end, sequence_start),
                ParsingStep::NeedMore => {
                    if self.reader.read_more()? == 0 {
                        return match self.parser.parse_eof(self.reader.buffer(), &self.state)? {
                            ParsingStep::Complete {
                                len,
                                header_end,
                                sequence_start,
                            } => finish(self, len, header_end, sequence_start),
                            ParsingStep::Eof => Ok(None),
                            _ => unreachable!("EOF cannot request more input or skip a line"),
                        };
                    }
                }
                ParsingStep::Skip(len) => {
                    self.state.consume(len)?;
                    self.reader.consume(len);
                }
                ParsingStep::Eof => return Ok(None),
            }
        }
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
            let record = reader.borrowed_entry().unwrap().unwrap();
            assert_eq!(record.seqid(), b"a");
            assert_eq!(record.desc(), b" note");
            assert!(record.seq_lines().eq([b"AC".as_slice(), b"", b"G>T"]));
            assert_eq!(record.into_parts().0, first);
            assert_eq!(reader.offset(), 22);
            assert_eq!(
                reader.owned_entry().unwrap().unwrap().into_parts().0,
                b">b\n"
            );
            assert_eq!(reader.offset(), 25);
            assert_eq!(
                reader.owned_entry().unwrap().unwrap().into_parts().0,
                b">last"
            );
            assert_eq!(reader.offset(), 30);
            assert!(reader.borrowed_entry().unwrap().is_none());
        }
    }

    #[test]
    fn owned_fields_keeps_original_sequence_bytes_after_the_reader_is_dropped() {
        let input = b">r note\r\nAC\r\n\nGU\n>next";
        let mut reader = FastaReader::with_capacity(2, input.as_slice());
        let fields = reader.owned_fields().unwrap().unwrap();
        drop(reader);
        assert_eq!(fields.header, b"r note");
        assert_eq!(fields.seq, b"AC\r\n\nGU\n");
    }

    #[test]
    fn invalid_first_line_can_be_retried_with_the_same_position() {
        for rejected in [b"no header".as_slice(), b"no header\r\n"] {
            let input = [b" \t\r\n".as_slice(), rejected].concat();
            for capacity in [1, input.len()] {
                let mut reader = FastaReader::with_capacity(capacity, input.as_slice());
                let first = reader.owned_entry().unwrap_err();
                assert_eq!(reader.offset(), 4);
                let retry = reader.borrowed_entry().unwrap_err();
                for error in [first, retry] {
                    let FastaReadError::Parse { source } = error else {
                        panic!("expected an invalid FASTA header");
                    };
                    assert_eq!(source.offset(), 4);
                    assert_eq!(source.text(), "no header");
                }
                assert_eq!(reader.offset(), 4);
                assert_eq!(reader.reader.buffer(), rejected);
            }
        }
    }

    #[test]
    fn blank_input_has_no_records() {
        let mut reader = FastaReader::new(b"\n\r\n \t".as_slice());
        assert!(reader.borrowed_entry().unwrap().is_none());
        assert_eq!(reader.offset(), 3);
        assert!(reader.owned_fields().unwrap().is_none());
    }

    #[test]
    fn whitespace_at_eof_leaves_later_input_for_the_next_call() {
        struct Source(std::array::IntoIter<&'static [u8], 3>);
        impl Read for Source {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                self.0.next().unwrap_or_default().read(buf)
            }
        }
        let input = [b" \t".as_slice(), b"", b"\n>next\nAC\n"];
        let mut reader = FastaReader::new(Source(input.into_iter()));
        assert!(reader.borrowed_entry().unwrap().is_none());
        assert_eq!(reader.offset(), 0);
        assert_eq!(reader.borrowed_entry().unwrap().unwrap().header(), b"next");
        assert_eq!(reader.offset(), 12);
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
            matches!(reader.borrowed_entry(), Err(FastaReadError::Read(e)) if e.kind() == io::ErrorKind::Interrupted)
        );
        assert_eq!(reader.offset(), 0);
        let fields = reader.owned_fields().unwrap().unwrap();
        assert!(fields.seq_lines().eq([b"ACGT"]));
        assert_eq!(reader.offset(), 8);
    }

    #[test]
    fn shared_entries_outlive_the_reader() {
        let mut reader = FastaReader::new(b">first\r\nAA\n>second\nTT".as_slice());
        let first: crate::FastaEntry<bytes::Bytes> =
            reader.bytes_mut_entry().unwrap().unwrap().into();
        let second = reader.bytes_mut_entry().unwrap().unwrap();
        drop(reader);
        assert_eq!(&first.into_parts().0[..], b">first\r\nAA\n");
        assert_eq!(&second.into_parts().0[..], b">second\nTT");
    }

    #[test]
    fn parts_readers_preserve_wrapping_and_handle_an_unterminated_empty_entry() {
        let input = b">r  note\r\nAC\r\n\nGU\n>";
        let mut reader = FastaReader::with_capacity(1, input.as_slice());
        let first = reader.owned_parts().unwrap().unwrap();
        let last = reader.borrowed_parts().unwrap().unwrap();
        assert_eq!(last, crate::FastaParts::new(b"".as_slice(), b"", b""));
        assert!(reader.borrowed_parts().unwrap().is_none());
        assert_eq!(reader.offset(), input.len() as u64);
        assert_eq!(first.seqid, b"r");
        assert_eq!(first.description, b" note");
        assert_eq!(first.seq, b"AC\r\n\nGU\n");
    }
}
