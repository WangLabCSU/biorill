use std::io::{BufRead, Read};

use bytes::BytesMut;
use bytesreader::policy::DefaultPolicy;
use bytesreader::BytesReader;
use stringbytes::AsBytes;

use super::domain::parser::{FastqParser, ParsingStep, ReadingState};
use crate::error::FastqReadError;
use crate::{FastqEntry, FastqFields, FastqParts};

/// A buffered reader for four-line FASTQ records.
///
/// Handles both LF and CRLF line endings and skips whitespace-only lines
/// between records. Sequence and quality each occupy a single line; a
/// non-empty quality line at EOF may omit its trailing newline, while an empty
/// quality line must end with a newline. Returned entries preserve the original
/// bytes verbatim. See [Validation](crate#validation) for the checks available
/// after reading.
///
/// Use [`Self::borrowed_entry`] to borrow records, or [`Self::owned_entry`] to copy
/// them into owned storage that can outlive the reader.
/// [`Self::bytes_mut_entry`] returns an owned [`BytesMut`] record
/// without copying the completed record's bytes.
/// To keep the header whole, use [`Self::borrowed_fields`] or [`Self::owned_fields`].
/// To get the sequence ID and description separately, use [`Self::borrowed_parts`]
/// or [`Self::owned_parts`].
///
/// Calling a read method again after a parse error retries the same input
/// without skipping it. If more bytes arrive after EOF, reading can resume
/// with a new record and the byte offset keeps advancing.
///
/// ```
/// use biorill_fastq::FastqReader;
///
/// let input = b"@r note\r\nAC\r\n+r\r\n12\r\n";
/// let mut reader = FastqReader::new(input.as_slice());
/// let record = reader.borrowed_entry()?.unwrap();
/// assert_eq!(record.seqid(), b"r");
/// assert_eq!(record.seq(), b"AC");
/// assert_eq!(record.into_parts().0, input);
/// assert!(reader.borrowed_entry()?.is_none());
/// # Ok::<(), biorill_fastq::error::FastqReadError>(())
/// ```
pub struct FastqReader<R: Read> {
    reader: BytesReader<R, DefaultPolicy>,
    parser: FastqParser,
    state: ReadingState,
}

impl<R: Read> FastqReader<R> {
    /// Creates a reader with the default buffer capacity.
    pub fn new(source: R) -> Self {
        Self::with_capacity(8 << 10, source)
    }

    /// Creates a reader with a buffer of at least `capacity` bytes.
    ///
    /// With a capacity of zero, the buffer is allocated on the first read.
    /// Individual records may exceed `capacity`.
    pub fn with_capacity(capacity: usize, source: R) -> Self {
        Self {
            reader: BytesReader::with_capacity(capacity, source),
            parser: FastqParser::new(),
            state: ReadingState::new(),
        }
    }

    /// Returns the zero-based byte offset in the input.
    ///
    /// Each returned record and each skipped blank line advances the offset by its
    /// full byte length, including line endings. On a parse error, this points
    /// to the start of the rejected record. [`crate::error::FastqParseError::offset`]
    /// gives the position of the invalid or missing line.
    #[inline]
    pub fn offset(&self) -> u64 {
        self.state.offset()
    }

    /// Borrows the next record from the reader, returning `None` at EOF.
    ///
    /// The returned entry borrows from the reader and must be dropped
    /// before reading again.
    ///
    /// # Errors
    /// Returns an I/O error (including `ErrorKind::Interrupted`), a parse error
    /// for an invalid or incomplete record, or [`FastqReadError::OffsetOverflow`]
    /// if an input position would exceed `u64::MAX`. A parse error leaves the
    /// input at the rejected record so the caller can retry without skipping it.
    #[inline]
    pub fn borrowed_entry(&mut self) -> Result<Option<FastqEntry<&[u8]>>, FastqReadError> {
        self.read_with(|reader, consumed| reader.take_view(..consumed, None))
    }

    /// Copies the next record into its own `Vec<u8>`, returning `None` at EOF.
    ///
    /// The returned entry can outlive the reader.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::borrowed_entry`].
    #[inline]
    pub fn owned_entry(&mut self) -> Result<Option<FastqEntry<Vec<u8>>>, FastqReadError> {
        self.read_with(|reader, consumed| reader.take_view(..consumed, None).to_vec())
    }

    /// Reads the next record into an owned [`BytesMut`] without copying its bytes,
    /// returning `None` at EOF.
    ///
    /// The returned entry can outlive the reader.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::borrowed_entry`].
    ///
    /// ```
    /// use biorill_fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.bytes_mut_entry()?.unwrap();
    /// drop(reader);
    /// assert_eq!(record.seq(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn bytes_mut_entry(&mut self) -> Result<Option<FastqEntry<BytesMut>>, FastqReadError> {
        self.read_with(|reader, consumed| reader.take_bytes(..consumed, None))
    }

    /// Borrows the next record's fields as byte slices, returning `None` at EOF.
    ///
    /// Fields exclude FASTQ markers (`@`, `+`) and line endings. The returned
    /// view borrows from the reader and must be dropped before reading again.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::borrowed_entry`].
    ///
    /// ```
    /// use biorill_fastq::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let fields = reader.borrowed_fields()?.unwrap();
    /// assert_eq!(fields.header_components(), (b"r".as_slice(), b"note".as_slice()));
    /// assert_eq!(fields.sep, b"r");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn borrowed_fields(&mut self) -> Result<Option<FastqFields<&[u8]>>, FastqReadError> {
        Ok(self.borrowed_entry()?.map(FastqFields::from))
    }

    /// Copies the next record into separate `Vec<u8>` fields, returning `None` at EOF.
    ///
    /// Fields exclude FASTQ markers (`@`, `+`) and line endings, and can
    /// outlive the reader.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::borrowed_entry`].
    ///
    /// ```
    /// use biorill_fastq::FastqReader;
    ///
    /// let fields = {
    ///     let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    ///     reader.owned_fields()?.unwrap()
    /// };
    /// assert_eq!(fields.seqid(), b"r");
    /// assert_eq!(fields.seq, b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    pub fn owned_fields(&mut self) -> Result<Option<FastqFields<Vec<u8>>>, FastqReadError> {
        Ok(self
            .borrowed_fields()?
            .map(FastqFields::into_byte_vec_fields))
    }

    /// Borrows the next record's five split components, returning `None` at EOF.
    ///
    /// The first ASCII space in the header separates the sequence ID from the
    /// description. The slices borrow from the reader and must be dropped
    /// before reading again.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::borrowed_entry`].
    #[inline]
    pub fn borrowed_parts(&mut self) -> Result<Option<FastqParts<&[u8]>>, FastqReadError> {
        Ok(self.borrowed_entry()?.map(FastqParts::from))
    }

    /// Copies the next record's five split components into separate `Vec<u8>` buffers, returning `None` at EOF.
    ///
    /// Splits the header at its first ASCII space like [`Self::borrowed_parts`].
    /// The returned parts can outlive the reader.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::borrowed_entry`].
    #[inline]
    pub fn owned_parts(&mut self) -> Result<Option<FastqParts<Vec<u8>>>, FastqReadError> {
        Ok(self.borrowed_entry()?.map(FastqParts::from))
    }

    // Drive the parser loop: consume skipped blank lines, refill the buffer
    // when a record is incomplete, and call `take` with the record's total
    // byte length once all four lines are found.
    #[inline(always)]
    fn read_with<'a, T: AsBytes>(
        &'a mut self,
        take: impl FnOnce(&'a mut BytesReader<R, DefaultPolicy>, usize) -> T,
    ) -> Result<Option<FastqEntry<T>>, FastqReadError> {
        let record = loop {
            if self.reader.buffer().is_empty() && self.read_more_cold()? == 0 {
                // Underlying source reached EOF with no buffered bytes left.
                return Ok(None);
            }
            match self.parser.parse(self.reader.buffer(), &mut self.state)? {
                ParsingStep::Complete(record) => break record,
                ParsingStep::NeedMore => {
                    // Record (or blank line) is incomplete; pull more bytes into
                    // the buffer while keeping the pending prefix intact.
                    if self.read_more_cold()? == 0 {
                        // Source reached EOF with bytes still pending: let `parse_eof`
                        // classify them as a final record, trailing whitespace, or truncation.
                        match self
                            .parser
                            .parse_eof(self.reader.buffer(), &mut self.state)?
                        {
                            ParsingStep::Complete(record) => break record,
                            ParsingStep::Eof => return Ok(None),
                            _ => unreachable!("EOF cannot request more input or skip a line"),
                        }
                    }
                }
                // Discard a completed whitespace-only line between records and keep scanning.
                ParsingStep::Skip { consumed } => self.reader.consume(consumed),
                ParsingStep::Eof => return Ok(None),
            }
        };
        let buf = take(&mut self.reader, record.len());
        // SAFETY: `take` extracts the first `record.len()` bytes
        // (`0..record.len()`) from the same buffer passed to `self.parser`,
        // preserving their exact bytes and order so all layout ranges stay
        // in bounds.
        Ok(Some(unsafe { record.into_entry(buf) }))
    }

    // Kept out-of-line instead of calling `fill_buf()` / `read_more()` directly in `read_with`:
    // `BytesReader::read_more` and `DefaultPolicy::make_room` are `#[inline(always)]`, so calling
    // them inline bloats the per-record loop with compaction, growth, and initialization paths.
    #[cold]
    #[inline(never)]
    fn read_more_cold(&mut self) -> Result<usize, FastqReadError> {
        Ok(self.reader.read_more()?)
    }
}

#[cfg(test)]
mod tests {
    use std::cell::Cell;
    use std::collections::VecDeque;
    use std::io::{self, Cursor, Read};
    use std::rc::Rc;

    use super::FastqReader;
    use crate::error::{FastqParseErrorKind, FastqReadError};
    use crate::{FastqFields, FastqParts};

    #[test]
    fn owned_fields_keeps_copied_fields_after_refills_and_reader_drop() {
        let input = b"@r note\r\nAC\r\n+r\r\n12\r\n@next\nG\n+\n3";
        let mut reader = FastqReader::with_capacity(5, input.as_slice());
        let fields = reader.owned_fields().unwrap().unwrap();
        let next = reader.borrowed_entry().unwrap().unwrap();
        assert_eq!(next.header(), b"next");
        assert_eq!(next.seq(), b"G");
        assert!(reader.owned_fields().unwrap().is_none());
        drop(reader);
        assert_eq!(
            fields,
            FastqFields::new(
                b"r note".to_vec(),
                b"AC".to_vec(),
                b"r".to_vec(),
                b"12".to_vec()
            )
        );
    }

    #[test]
    fn borrowed_fields_borrows_the_buffer_and_advances_to_the_next_record() {
        let input = b"@r note\r\nAC\r\n+r\r\n12\r\n@next\nG\n+\n3";
        let mut reader = FastqReader::with_capacity(input.len(), input.as_slice());
        reader.reader.read_more().unwrap();
        let pointer = reader.reader.buffer().as_ptr();
        let fields = reader.borrowed_fields().unwrap().unwrap();
        assert_eq!(fields.seqid().as_ptr(), pointer.wrapping_add(1));
        assert_eq!(fields.seq.as_ptr(), pointer.wrapping_add(9));
        assert_eq!(
            fields,
            FastqFields::new(b"r note".as_slice(), b"AC", b"r", b"12")
        );
        assert_eq!(reader.offset(), 21);
        let record = reader.borrowed_entry().unwrap().unwrap();
        assert_eq!(record.into_parts().0, b"@next\nG\n+\n3");
        assert_eq!(reader.offset(), input.len() as u64);
        assert!(reader.borrowed_fields().unwrap().is_none());
    }

    #[test]
    fn borrowed_parts_points_into_the_reader_buffer() {
        let input = b"@r  note\nAX\n+r\n!\n";
        let mut reader = FastqReader::with_capacity(input.len(), input.as_slice());
        reader.reader.read_more().unwrap();
        let start = reader.reader.buffer().as_ptr();
        let parts = reader.borrowed_parts().unwrap().unwrap();
        assert_eq!(
            parts,
            FastqParts::new(b"r".as_slice(), b" note", b"AX", b"r", b"!")
        );
        assert_eq!(parts.seqid.as_ptr(), start.wrapping_add(1));
        assert_eq!(parts.description.as_ptr(), start.wrapping_add(3));
        assert_eq!(parts.seq.as_ptr(), start.wrapping_add(9));
        assert_eq!(reader.offset(), input.len() as u64);
        assert!(reader.borrowed_parts().unwrap().is_none());
    }

    #[test]
    fn owned_parts_survive_reading_the_next_record_and_dropping_the_reader() {
        let mut reader = FastqReader::with_capacity(
            2,
            b"@first note\r\nAC\r\n+first\r\n!!\r\n@next\nG\n+\n#".as_slice(),
        );
        let first = reader.owned_parts().unwrap().unwrap();
        let next = reader.borrowed_parts().unwrap().unwrap();
        assert_eq!(next.seqid, b"next");
        assert!(next.description.is_empty());
        assert!(reader.owned_parts().unwrap().is_none());
        drop(reader);
        assert_eq!(
            first.as_byte_slice_parts(),
            FastqParts::new(b"first".as_slice(), b"note", b"AC", b"first", b"!!")
        );
    }

    #[test]
    fn empty_input_returns_no_record() {
        let mut reader = FastqReader::new(b"".as_slice());
        assert!(reader.owned_entry().unwrap().is_none());
        assert_eq!(reader.offset(), 0);
    }

    #[test]
    fn eof_keeps_the_unfinished_whitespace_tail_without_counting_it() {
        let input = b" \t\r";
        for capacity in 1..=input.len() + 1 {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            for _ in 0..2 {
                assert!(reader.borrowed_entry().unwrap().is_none());
                assert_eq!(reader.offset(), 0);
            }
            assert_eq!(reader.reader.buffer(), input);
        }
    }

    #[test]
    fn resumed_whitespace_tail_is_counted_when_lf_arrives() {
        for capacity in [1, 7, 64] {
            let source = Cursor::new(b" \t".to_vec());
            let mut reader = FastqReader::with_capacity(capacity, source);
            assert!(reader.owned_entry().unwrap().is_none());
            assert_eq!(reader.offset(), 0);

            reader.reader.get_mut().get_mut().extend_from_slice(b" \r");
            assert!(reader.owned_entry().unwrap().is_none());
            assert_eq!(reader.offset(), 0);

            reader
                .reader
                .get_mut()
                .get_mut()
                .extend_from_slice(b"\n@r\nA\n+\n1");
            let record = reader.borrowed_entry().unwrap().unwrap();
            assert_eq!(record.into_parts().0, b"@r\nA\n+\n1");
            assert_eq!(reader.offset(), 13);
            assert!(reader.owned_entry().unwrap().is_none());
            assert_eq!(reader.offset(), 13);
        }
    }

    #[test]
    fn retry_keeps_the_rejected_record_after_skipping_a_blank_line() {
        for (input, kind, error_offset, record) in [
            (
                b"\n@r\nAC\n+\n".as_slice(),
                FastqParseErrorKind::MissingQuality,
                9,
                "@r\nAC\n+",
            ),
            (
                b"\n@r\nAC\n-\n",
                FastqParseErrorKind::InvalidSeparator,
                7,
                "@r\nAC\n-",
            ),
        ] {
            for capacity in [1, input.len()] {
                let mut reader = FastqReader::with_capacity(capacity, input);
                let first = reader.owned_entry().unwrap_err();
                assert_eq!(reader.offset(), 1);
                let retry = reader.borrowed_entry().unwrap_err();
                for error in [first, retry] {
                    let FastqReadError::Parse { source } = error else {
                        panic!("expected a parse error");
                    };
                    assert_eq!(source.kind(), &kind);
                    assert_eq!(source.offset(), error_offset);
                    assert_eq!(source.record(), record);
                }
                assert_eq!(reader.offset(), 1);
                assert_eq!(reader.reader.buffer(), &input[1..]);
            }
        }
    }

    #[test]
    fn unequal_lengths_preserve_each_field_and_the_next_record_boundary() {
        let input = b"@short\r\nAC\r\n+\r\n\r\n@long\nA\n+\n!!";
        for capacity in [1, input.len()] {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let short = reader.borrowed_entry().unwrap().unwrap();
            assert_eq!(short.seq(), b"AC");
            assert_eq!(short.qual(), b"");
            let long = reader.owned_entry().unwrap().unwrap();
            assert_eq!(long.header(), b"long");
            assert_eq!(long.seq(), b"A");
            assert_eq!(long.qual(), b"!!");
            assert_eq!(reader.offset(), input.len() as u64);
            assert!(reader.borrowed_entry().unwrap().is_none());
        }
    }

    #[test]
    fn empty_quality_line_completes_an_empty_sequence() {
        for input in [b"@r\n\n+\n\n".as_slice(), b"@r\r\n\r\n+\r\n\r\n"] {
            let mut reader = FastqReader::with_capacity(1, input);
            let record = reader.owned_entry().unwrap().unwrap();
            assert!(record.seq().is_empty());
            assert!(record.qual().is_empty());
            assert_eq!(reader.offset(), input.len() as u64);
        }
    }

    #[test]
    fn skips_whitespace_only_lines_and_preserves_field_whitespace() {
        let prefix = b" \t\r\n\x0c \t\r\n";
        let first = b"@first note \t\r\n \t\r\n+ first \t\r\n \x0c\r\n";
        let between = b"\x0c\t \n";
        let second = b"@second\nAC\n+\n12\n";
        let suffix = b" \t\r\n\x0c \r";
        let input = [prefix.as_slice(), first, between, second, suffix].concat();
        for capacity in 0..=input.len() + 1 {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let record = reader.owned_entry().unwrap().unwrap();
            assert_eq!(
                (record.seqid(), record.desc()),
                (b"first".as_slice(), b"note \t".as_slice())
            );
            assert_eq!(record.seq(), b" \t");
            assert_eq!(record.sep(), b" first \t");
            assert_eq!(record.qual(), b" \x0c");
            assert_eq!(record.into_parts().0, first.as_slice());
            assert_eq!(reader.offset(), (prefix.len() + first.len()) as u64);
            let record = reader.owned_entry().unwrap().unwrap();
            assert_eq!(record.into_parts().0, second.as_slice());
            assert_eq!(reader.offset(), (input.len() - suffix.len()) as u64);
            for _ in 0..2 {
                assert!(reader.owned_entry().unwrap().is_none());
                assert_eq!(reader.offset(), (input.len() - 3) as u64);
            }
        }
    }

    #[test]
    fn a_spanning_record_does_not_copy_the_following_buffered_record() {
        let first = b"@long\r\nACGTACGTACGTACGT\r\n+\r\n1234567890123456\r\n";
        let second = b"@r\nAC\n+\n12\n";
        let input = [first.as_slice(), second].concat();
        let mut reader = FastqReader::with_capacity(first.len() - 1, input.as_slice());
        let record = reader.borrowed_entry().unwrap().unwrap();
        assert_eq!(record.into_parts().0, first);
        let buffered_pointer = reader.reader.buffer().as_ptr();
        let record = reader.borrowed_entry().unwrap().unwrap();
        let (raw, _) = record.into_parts();
        assert_eq!(raw, second);
        assert_eq!(raw.as_ptr(), buffered_pointer);
        assert!(reader.borrowed_entry().unwrap().is_none());
    }

    #[test]
    fn views_borrow_records_directly_from_the_read_destination() {
        struct TrackedInput<'a> {
            data: &'a [u8],
            destination: Rc<Cell<usize>>,
            reads: Rc<Cell<usize>>,
        }

        impl Read for TrackedInput<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if self.reads.get() == 0 {
                    self.destination.set(buf.as_ptr() as usize);
                }
                self.reads.set(self.reads.get() + 1);
                self.data.read(buf)
            }
        }

        let prefix = b" \t\r\n";
        let first = b"@first\tnote\r\nAC\r\n+first\r\n12\r\n";
        let second = b"@second\nTG\n+\n34\n";
        let input = [prefix.as_slice(), first, second].concat();
        let destination = Rc::new(Cell::new(0));
        let reads = Rc::new(Cell::new(0));
        let mut reader = FastqReader::with_capacity(
            input.len() + 16,
            TrackedInput {
                data: &input,
                destination: Rc::clone(&destination),
                reads: Rc::clone(&reads),
            },
        );
        let record1 = reader.borrowed_entry().unwrap().unwrap();
        let (raw1, _) = record1.into_parts();
        assert_eq!(raw1.as_ptr() as usize, destination.get() + prefix.len());
        assert_eq!(raw1, first.as_slice());
        let record2 = reader.borrowed_entry().unwrap().unwrap();
        let (raw2, _) = record2.into_parts();
        assert_eq!(
            raw2.as_ptr() as usize,
            destination.get() + prefix.len() + first.len()
        );
        assert_eq!(raw2, second.as_slice());
        assert_eq!(reads.get(), 1);
        for _ in 0..3 {
            assert!(reader.borrowed_entry().unwrap().is_none());
        }
    }

    #[test]
    fn large_records_span_many_reads_without_changing_retained_records() {
        let first = b"@first\nAC\n+\n12\n";
        let last = b"@last\nTG\n+\n34\n";
        let seq = vec![b'A'; 8192];
        let qual = vec![b'!'; seq.len()];
        let middle = [
            b"@large\r\n".as_slice(),
            &seq,
            b"\r\n+large\r\n",
            &qual,
            b"\r\n",
        ]
        .concat();
        let input = [first.as_slice(), &middle, last].concat();
        for capacity in [1, 7, 128] {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let record1 = reader.owned_entry().unwrap().unwrap();
            let record2 = reader.owned_entry().unwrap().unwrap();
            let record3 = reader.owned_entry().unwrap().unwrap();
            assert!(reader.owned_entry().unwrap().is_none());
            assert_eq!(record2.seq(), seq);
            assert_eq!(record2.qual(), qual);
            assert_eq!(record1.into_parts().0, first.as_slice());
            assert_eq!(record2.into_parts().0, middle);
            assert_eq!(record3.into_parts().0, last.as_slice());
        }
    }

    #[test]
    fn invalid_header_and_separator_are_reported_before_a_later_read_failure() {
        struct FailsNext<'a>(&'a [u8]);

        impl Read for FailsNext<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if self.0.is_empty() {
                    Err(io::ErrorKind::Other.into())
                } else {
                    self.0.read(buf)
                }
            }
        }

        for (input, kind) in [
            (b"read\n".as_slice(), FastqParseErrorKind::InvalidHeader),
            (b"@read\nAC\nwrong\n", FastqParseErrorKind::InvalidSeparator),
        ] {
            for capacity in [1, input.len()] {
                let mut reader = FastqReader::with_capacity(capacity, FailsNext(input));
                let FastqReadError::Parse { source } = reader.borrowed_entry().unwrap_err() else {
                    panic!("expected the invalid line to be rejected before another read");
                };
                assert_eq!(source.kind(), &kind);
            }
        }
    }

    #[test]
    fn final_record_without_newline_does_not_read_again_after_eof() {
        struct FailsAfterEof<'a> {
            data: &'a [u8],
            eof: bool,
        }

        impl Read for FailsAfterEof<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if !self.data.is_empty() {
                    self.data.read(buf)
                } else if self.eof {
                    Err(io::ErrorKind::Other.into())
                } else {
                    self.eof = true;
                    Ok(0)
                }
            }
        }

        let input = b"@r note\r\nAC\r\n+r\r\n12";
        for capacity in 0..=input.len() + 1 {
            for borrowed in [false, true] {
                let mut reader = FastqReader::with_capacity(
                    capacity,
                    FailsAfterEof {
                        data: input,
                        eof: false,
                    },
                );
                if borrowed {
                    let record = reader.borrowed_entry().unwrap().unwrap();
                    assert_eq!(record.into_parts().0, input);
                } else {
                    let record = reader.owned_entry().unwrap().unwrap();
                    assert_eq!(record.into_parts().0, input);
                }
                assert_eq!(reader.offset(), input.len() as u64);
                let FastqReadError::Read { source } = reader.owned_entry().unwrap_err() else {
                    panic!("the read after EOF must be left to the next call");
                };
                assert_eq!(source.kind(), io::ErrorKind::Other);
            }
        }
    }

    #[test]
    fn parse_error_preserves_multibyte_record_text_across_refills() {
        let input = "@réad 描述\r\nAC\r\n错误\r\n";
        let mut reader = FastqReader::with_capacity(1, input.as_bytes());
        let FastqReadError::Parse { source } = reader.borrowed_entry().unwrap_err() else {
            panic!("expected a parse error");
        };
        assert_eq!(source.record(), "@réad 描述\nAC\n错误");
    }

    #[test]
    fn input_failures_inside_each_record_line_remain_io_errors() {
        struct FailsAfter<'a>(&'a [u8]);
        impl Read for FailsAfter<'_> {
            fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
                if self.0.is_empty() {
                    Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated input",
                    ))
                } else {
                    self.0.read(out)
                }
            }
        }
        let input = b"@read1 description\nAC\n+read1\n12\n";
        for split in 0..input.len() {
            let mut reader = FastqReader::with_capacity(3, FailsAfter(&input[..split]));
            let error = reader.owned_entry().unwrap_err();
            let FastqReadError::Read { source } = error else {
                panic!("I/O failures must not become EOF or parse failures: {error}");
            };
            assert_eq!(reader.offset(), 0);
            assert_eq!(source.kind(), io::ErrorKind::UnexpectedEof);
            assert_eq!(source.to_string(), "truncated input");
        }
    }

    #[test]
    fn retry_after_interruption_preserves_the_pending_record() {
        struct InterruptedOnce<'a> {
            prefix: &'a [u8],
            suffix: &'a [u8],
            interrupted: bool,
        }

        impl Read for InterruptedOnce<'_> {
            fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
                if !self.prefix.is_empty() {
                    self.prefix.read(out)
                } else if !self.interrupted {
                    self.interrupted = true;
                    Err(io::ErrorKind::Interrupted.into())
                } else {
                    self.suffix.read(out)
                }
            }
        }

        let first = b"@first\nA\n+\n1\n";
        let second = b"@second\r\nACGT\r\n+second\r\n1234\r\n";
        let prefix = [first.as_slice(), &second[..11]].concat();
        for capacity in [1, 4, 16, 32, 128] {
            let mut reader = FastqReader::with_capacity(
                capacity,
                InterruptedOnce {
                    prefix: &prefix,
                    suffix: &second[11..],
                    interrupted: false,
                },
            );
            let owned = reader.owned_entry().unwrap().unwrap();
            assert_eq!(reader.offset(), first.len() as u64);
            let Err(FastqReadError::Read { source }) = reader.borrowed_entry() else {
                panic!("the interruption must reach the caller");
            };
            assert_eq!(source.kind(), io::ErrorKind::Interrupted);
            assert_eq!(reader.offset(), first.len() as u64);
            assert_eq!(
                reader.borrowed_entry().unwrap().unwrap().into_parts().0,
                second
            );
            assert_eq!(reader.offset(), (first.len() + second.len()) as u64);
            assert!(reader.owned_entry().unwrap().is_none());
            assert_eq!(owned.into_parts().0, first);
        }
    }

    #[test]
    fn reading_modes_can_alternate_and_owned_entries_survive_later_reads() {
        let first = b"@first\tnote\r\nA\xff\r\n++first\r\n12\r\n";
        let second = b"@second\nTG\n+\n34\n";
        let third = b"@third\n\n+third\n\n";
        let last = b"@last\nAC\n+\n56";
        let input = [b" \t\n".as_slice(), first, second, third, last].concat();
        for capacity in 0..=input.len() + 1 {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let record = reader.borrowed_entry().unwrap().unwrap();
            let fields = record.fields();
            assert_eq!(
                fields,
                FastqFields::new(b"first\tnote".as_slice(), b"A\xff", b"+first", b"12",),
            );

            let owned = reader.owned_entry().unwrap().unwrap();
            let record = reader.borrowed_entry().unwrap().unwrap();
            let empty = record.fields();
            assert_eq!(
                empty,
                FastqFields::new(b"third".as_slice(), b"", b"third", b""),
            );
            assert_eq!(
                reader.borrowed_entry().unwrap().unwrap().into_parts().0,
                last
            );
            assert!(reader.borrowed_entry().unwrap().is_none());
            assert!(reader.owned_entry().unwrap().is_none());
            assert_eq!(reader.offset(), input.len() as u64);
            drop(reader);
            assert_eq!(owned.into_parts().0, second.as_slice());
        }
    }

    #[test]
    fn bytes_records_survive_refills_and_dropping_the_reader() {
        let first = b"@first note\r\nAC\r\n+first\r\n12\r\n";
        let seq = vec![b'A'; 8192];
        let qual = vec![b'!'; seq.len()];
        let large = [b"@large\n".as_slice(), &seq, b"\n+\n", &qual, b"\n"].concat();
        let last = b"@last\nTG\n+\n34";
        let input = [first.as_slice(), &large, last].concat();

        for capacity in [1, 17, 4096] {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let first_record = reader.bytes_mut_entry().unwrap().unwrap();
            let large_record = reader.bytes_mut_entry().unwrap().unwrap();
            let last_record = reader.bytes_mut_entry().unwrap().unwrap();
            assert!(reader.borrowed_entry().unwrap().is_none());
            assert_eq!(reader.offset(), input.len() as u64);
            drop(reader);

            assert_eq!(
                first_record.header_components(),
                (b"first".as_slice(), b"note".as_slice())
            );
            assert_eq!(first_record.sep(), b"first");
            assert_eq!(first_record.into_parts().0.as_ref(), first);
            assert_eq!(large_record.seq(), seq);
            assert_eq!(large_record.qual(), qual);
            assert_eq!(large_record.into_parts().0.as_ref(), large);
            assert_eq!(last_record.into_parts().0.as_ref(), last);
        }
    }

    #[test]
    fn input_can_resume_between_records_after_eof_with_a_partial_header() {
        struct Chunks<'a>(VecDeque<Option<&'a [u8]>>);

        impl Read for Chunks<'_> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                loop {
                    match self.0.front_mut() {
                        None => return Ok(0),
                        Some(None) => {
                            self.0.pop_front();
                            return Ok(0);
                        }
                        Some(Some([])) => {
                            self.0.pop_front();
                        }
                        Some(Some(bytes)) => return bytes.read(buf),
                    }
                }
            }
        }

        for capacity in [0, 1, 7, 64] {
            let source = Chunks(VecDeque::from([
                Some(b"@first\nA\n+\n1".as_slice()),
                None,
                None,
                Some(b"@sec"),
                Some(b"ond\nTG\n+\n23\n"),
            ]));
            let mut reader = FastqReader::with_capacity(capacity, source);
            let first = reader.owned_entry().unwrap().unwrap();
            assert!(reader.owned_entry().unwrap().is_none());
            assert_eq!(reader.offset(), 12);
            let second = reader.borrowed_entry().unwrap().unwrap();
            assert_eq!(second.seqid(), b"second");
            assert_eq!(second.seq(), b"TG");
            assert_eq!(second.qual(), b"23");
            assert_eq!(reader.offset(), 28);
            assert!(reader.owned_entry().unwrap().is_none());
            assert_eq!(first.into_parts().0, b"@first\nA\n+\n1".as_slice());
        }
    }

    #[test]
    fn retained_records_keep_their_fields_and_original_bytes_across_buffer_sizes() {
        let input = b" \t\r\n@r1\tMIRE{UMI:AC}\r\nA\xff\r\n+r1\r\n!~\r\n\n@r2\nTG\n+\n12";
        for capacity in 0..=input.len() + 1 {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let first = reader.owned_entry().unwrap().unwrap();
            let second = reader.owned_entry().unwrap().unwrap();
            for _ in 0..3 {
                assert!(reader.owned_entry().unwrap().is_none());
                assert_eq!(reader.offset(), input.len() as u64);
            }
            assert_eq!(
                first.parts(),
                FastqParts::new(
                    b"r1\tMIRE{UMI:AC}".as_slice(),
                    b"".as_slice(),
                    b"A\xff",
                    b"r1",
                    b"!~",
                )
            );
            assert_eq!(
                second.parts(),
                FastqParts::new(b"r2".as_slice(), b"".as_slice(), b"TG", b"", b"12")
            );
            assert_eq!(
                first.into_parts().0,
                b"@r1\tMIRE{UMI:AC}\r\nA\xff\r\n+r1\r\n!~\r\n".as_slice()
            );
            assert_eq!(second.into_parts().0, b"@r2\nTG\n+\n12".as_slice());
        }
    }
}
