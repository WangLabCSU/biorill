use std::io::{BufRead, Read};

#[cfg(feature = "bytes")]
use bytes::BytesMut;
use bytesreader::policy::DefaultPolicy;
use bytesreader::BytesReader;
use stringbytes::StringBytes;

use crate::domain::parser::{ParsedRecord, ParsingStep, ReadingState, RecordParser};
use crate::{Error, FastqField, FastqRecord};

/// A buffered reader for four-line FASTQ records.
///
/// Handles LF and CRLF and skips whitespace-only lines between records.
/// Wrapped sequences and qualities are not supported. A nonempty final quality
/// line may omit its newline; an empty quality line requires its own line ending.
/// Records preserve the original bytes and line endings.
///
/// Use [`Self::slice_record`] to borrow records, or [`Self::vec_record`] to copy
/// them into owned storage that can outlive the reader.
/// With the `bytes` feature, `bytes_mut_record` returns an owned `BytesMut` record
/// without copying the completed record's bytes.
/// Use [`Self::slice_field`] to borrow fields directly, or [`Self::vec_field`]
/// to copy them into independent byte vectors. [`FastqRecord::field`] borrows
/// fields from a record.
/// Reading again after a parse error retries the same input. Input may resume
/// with a new record after EOF; the physical line count continues.
///
/// ```
/// use biorill_fastx::FastqReader;
///
/// let input = b"@r note\r\nAC\r\n+r\r\n12\r\n";
/// let mut reader = FastqReader::new(input.as_slice());
/// let record = reader.slice_record()?.unwrap();
/// let header = record.header();
/// assert_eq!(header.id(), b"r");
/// assert_eq!(record.sequence(), b"AC");
/// assert_eq!(record.into_parts().0, input);
/// assert!(reader.slice_record()?.is_none());
/// # Ok::<(), biorill_fastx::Error>(())
/// ```
pub struct FastqReader<R: Read> {
    reader: BytesReader<R, DefaultPolicy>,
    parser: RecordParser,
    state: ReadingState,
}

impl<R: Read> FastqReader<R> {
    /// Creates a reader with the default buffer capacity.
    pub fn new(source: R) -> Self {
        Self::with_capacity(8 << 10, source)
    }

    /// Creates a reader with a buffer of at least `capacity` bytes.
    /// With a capacity of zero, the buffer is allocated on the first read.
    /// Records may exceed this size.
    pub fn with_capacity(capacity: usize, source: R) -> Self {
        Self {
            reader: BytesReader::with_capacity(capacity, source),
            parser: RecordParser::new(),
            state: ReadingState::new(),
        }
    }

    /// Returns the number of completed physical lines, including skipped blank lines.
    /// A final quality line without a newline counts when its record is accepted.
    /// Other tails without a newline are not counted, including on errors.
    /// After a parse error this count stays at its value before the failed
    /// attempt. [`crate::ParseError::line`] counts complete lines up to the failure.
    pub fn offset(&self) -> usize {
        self.state.offset()
    }

    /// Reads and validates the next record, borrowing it from the reader.
    /// Returns `None` at EOF. The record must be released before reading again.
    ///
    /// Reading may allocate and copy data.
    ///
    /// # Errors
    /// Returns input errors, including interruptions, or a parse error for an
    /// invalid or incomplete record. A parse error leaves the input available
    /// for retry without skipping the record.
    #[inline(always)]
    pub fn slice_record(&mut self) -> Result<Option<FastqRecord<&[u8]>>, Error> {
        self.read_with(|reader, consumed| reader.take_view(..consumed, None))
    }

    /// Reads and validates the next record, copying it into owned storage.
    /// The record can outlive the reader. Returns `None` at EOF.
    ///
    /// # Errors
    /// Returns the same input and parse errors as [`Self::slice_record`].
    #[inline(always)]
    pub fn vec_record(&mut self) -> Result<Option<FastqRecord<Vec<u8>>>, Error> {
        self.read_with(|reader, consumed| reader.take_view(..consumed, None).to_vec())
    }

    /// Reads and validates the next record into [`BytesMut`].
    /// The record can outlive the reader. Returns `None` at EOF.
    ///
    /// Taking the completed record does not copy its bytes, but may allocate.
    /// Reading may allocate and copy data.
    ///
    /// Available with the `bytes` feature.
    ///
    /// # Errors
    /// Returns the same input and parse errors as [`Self::slice_record`].
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let record = reader.bytes_mut_record()?.unwrap();
    /// drop(reader);
    /// assert_eq!(record.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    #[cfg(feature = "bytes")]
    #[inline(always)]
    pub fn bytes_mut_record(&mut self) -> Result<Option<FastqRecord<BytesMut>>, Error> {
        self.read_with(|reader, consumed| reader.take_bytes(..consumed, None))
    }

    /// Reads and validates the next record, borrowing its fields as byte slices.
    /// Fields exclude FASTQ markers and line endings. Returns `None` at EOF.
    /// The fields must be released before reading again.
    ///
    /// Reading may allocate and copy data; borrowing the completed fields does not.
    ///
    /// # Errors
    /// Returns the same input and parse errors as [`Self::slice_record`].
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    /// let field = reader.slice_field()?.unwrap();
    /// assert_eq!(field.header_components(), (b"r".as_slice(), b"note".as_slice()));
    /// assert_eq!(*field.separator(), b"r");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    #[inline(always)]
    pub fn slice_field(&mut self) -> Result<Option<FastqField<&[u8]>>, Error> {
        Ok(self.slice_record()?.map(FastqField::from))
    }

    /// Reads the next record into separate vectors for the full header, sequence, separator, and quality.
    /// Fields exclude FASTQ markers and line endings. Returns `None` at EOF.
    /// The fields can outlive the reader.
    ///
    /// # Errors
    /// Returns the same input and parse errors as [`Self::slice_record`].
    ///
    /// ```
    /// use biorill_fastx::FastqReader;
    ///
    /// let field = {
    ///     let mut reader = FastqReader::new(b"@r note\nAC\n+r\n12\n".as_slice());
    ///     reader.vec_field()?.unwrap()
    /// };
    /// assert_eq!(field.id(), b"r");
    /// assert_eq!(field.sequence(), b"AC");
    /// # Ok::<(), biorill_fastx::Error>(())
    /// ```
    #[inline(always)]
    pub fn vec_field(&mut self) -> Result<Option<FastqField<Vec<u8>>>, Error> {
        Ok(self.slice_field()?.map(FastqField::into_vec_field))
    }

    // Retain incomplete input, refill on request, and consume skipped lines.
    // The parser chooses its path and owns record validation and construction.
    // Each caller selects how to take exactly the completed record's bytes.
    #[inline(always)]
    fn read_with<'a, T: StringBytes>(
        &'a mut self,
        take: impl FnOnce(&'a mut BytesReader<R, DefaultPolicy>, usize) -> T,
    ) -> Result<Option<FastqRecord<T>>, Error> {
        let finish = |reader: &'a mut BytesReader<R, DefaultPolicy>, record: ParsedRecord| {
            let buf = take(reader, record.len());
            // SAFETY: each caller extracts exactly this many bytes from the same
            // buffer passed to the parser, preserving their contents and order.
            unsafe { record.into_record(buf) }
        };
        let state = &mut self.state;
        loop {
            let buf = self.reader.fill_buf()?;
            if buf.is_empty() {
                return Ok(None);
            }
            match self.parser.parse(buf, state)? {
                ParsingStep::NeedMore => {
                    if self.reader.read_more()? == 0 {
                        match self.parser.parse_eof(self.reader.buffer(), state)? {
                            ParsingStep::Complete(record) => {
                                return Ok(Some(finish(&mut self.reader, record)));
                            }
                            ParsingStep::Eof => return Ok(None),
                            _ => unreachable!("EOF cannot request more input or skip a line"),
                        }
                    }
                }
                ParsingStep::Skip { consumed } => self.reader.consume(consumed),
                ParsingStep::Complete(record) => {
                    return Ok(Some(finish(&mut self.reader, record)));
                }
                ParsingStep::Eof => return Ok(None),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::cell::Cell;
    use std::collections::VecDeque;
    use std::io::{self, Cursor, Read};
    use std::rc::Rc;

    use super::FastqReader;
    use crate::{Error, FastqParts, HeaderParts, ParseErrorKind};

    type Result<T> = std::result::Result<T, Error>;

    #[test]
    fn vec_field_keeps_copied_fields_after_refills_and_reader_drop() {
        let input = b"@r note\r\nAC\r\n+r\r\n12\r\n@next\nG\n+\n3";
        let mut reader = FastqReader::with_capacity(5, input.as_slice());
        let field = reader.vec_field().unwrap().unwrap();
        let next = reader.slice_record().unwrap().unwrap();
        let header = next.header();
        assert_eq!(header.id(), b"next");
        assert_eq!(next.sequence(), b"G");
        assert!(reader.vec_field().unwrap().is_none());
        drop(reader);
        assert_eq!(
            field.into_parts(),
            FastqParts::new(
                HeaderParts::Full(b"r note".to_vec()),
                b"AC".to_vec(),
                b"r".to_vec(),
                b"12".to_vec()
            )
        );
    }

    #[test]
    fn slice_field_borrows_the_buffer_and_advances_to_the_next_record() {
        let input = b"@r note\r\nAC\r\n+r\r\n12\r\n@next\nG\n+\n3";
        let mut reader = FastqReader::with_capacity(input.len(), input.as_slice());
        reader.reader.read_more().unwrap();
        let pointer = reader.reader.buffer().as_ptr();
        let field = reader.slice_field().unwrap().unwrap();
        assert_eq!(field.id().as_ptr(), pointer.wrapping_add(1));
        assert_eq!(field.sequence().as_ptr(), pointer.wrapping_add(9));
        assert_eq!(
            field.into_parts(),
            FastqParts::new(HeaderParts::Full(b"r note".as_slice()), b"AC", b"r", b"12")
        );
        assert_eq!(reader.offset(), 4);
        let record = reader.slice_record().unwrap().unwrap();
        assert_eq!(record.into_parts().0, b"@next\nG\n+\n3");
        assert_eq!(reader.offset(), 8);
        assert!(reader.slice_field().unwrap().is_none());
    }

    #[test]
    fn reads_consecutive_records_with_and_without_descriptions() -> Result<()> {
        let fastq_data = "@seq1 description\nATGC\n+\n!!!!\n@seq2\nGCGT\n+\n$$$$\n";

        let mut reader = create_reader(fastq_data);

        let record = reader.vec_record()?.expect("Should have a record");

        let header = record.header();
        assert_eq!(
            header.components(),
            (b"seq1".as_slice(), b"description".as_slice())
        );
        assert_eq!(record.sequence(), b"ATGC");
        assert_eq!(record.separator(), b"");
        assert_eq!(record.quality(), b"!!!!");

        let record = reader.vec_record()?.expect("Should have a second record");
        let header = record.header();
        assert_eq!(header.components(), (b"seq2".as_slice(), b"".as_slice()));
        assert!(reader.vec_record()?.is_none());

        Ok(())
    }

    #[test]
    fn only_a_space_separates_id_and_description() -> Result<()> {
        for (header, id, description) in [
            ("seq1\tnote", "seq1\tnote", ""),
            ("seq1 ", "seq1", ""),
            ("seq1\tx  text\tmore", "seq1\tx", " text\tmore"),
        ] {
            for newline in ["\n", "\r\n"] {
                let data = format!("@{header}{newline}ACGT{newline}+{newline}IIII{newline}");
                let mut reader = create_reader(&data);
                let record = reader.vec_record()?.unwrap();
                let header = record.header();
                assert_eq!(header.components(), (id.as_bytes(), description.as_bytes()));
            }
        }
        Ok(())
    }

    #[test]
    fn empty_input_returns_no_record() {
        let mut reader = create_reader("");
        assert!(reader.vec_record().unwrap().is_none());
        assert_eq!(reader.offset(), 0);
    }

    #[test]
    fn eof_keeps_the_unfinished_whitespace_tail_without_counting_it() {
        let input = b" \t\r";
        for capacity in 1..=input.len() + 1 {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            for _ in 0..2 {
                assert!(reader.slice_record().unwrap().is_none());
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
            assert!(reader.vec_record().unwrap().is_none());
            assert_eq!(reader.offset(), 0);

            reader.reader.get_mut().get_mut().extend_from_slice(b" \r");
            assert!(reader.vec_record().unwrap().is_none());
            assert_eq!(reader.offset(), 0);

            reader
                .reader
                .get_mut()
                .get_mut()
                .extend_from_slice(b"\n@r\nA\n+\n1");
            let record = reader.slice_record().unwrap().unwrap();
            assert_eq!(record.into_parts().0, b"@r\nA\n+\n1");
            assert_eq!(reader.offset(), 5);
            assert!(reader.vec_record().unwrap().is_none());
            assert_eq!(reader.offset(), 5);
        }
    }

    #[test]
    fn incomplete_eof_keeps_the_saved_bytes() {
        let input = b"@r\nAC\n+\n";
        for capacity in 1..=input.len() + 1 {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            assert!(matches!(
                reader.vec_record(),
                Err(Error::Parse { source }) if source.kind() == &ParseErrorKind::MissingQuality && source.line() == 3
            ));
            assert_eq!(reader.reader.buffer(), input);
        }
    }

    #[test]
    fn fastq_eof_distinguishes_missing_and_empty_quality_lines() -> Result<()> {
        for newline in ["\n", "\r\n"] {
            let incomplete = format!("@read1{newline}{newline}+{newline}");
            let complete = format!("{incomplete}{newline}");
            for capacity in 1..=complete.len() + 1 {
                let mut reader = FastqReader::with_capacity(capacity, Cursor::new(&incomplete));
                let error = reader
                    .vec_record()
                    .expect_err("missing quality line must fail");
                assert!(matches!(
                    error,
                    Error::Parse { source } if source.kind() == &ParseErrorKind::MissingQuality && source.line() == 3
                ));
                assert_eq!(reader.offset(), 3);

                let mut reader = FastqReader::with_capacity(capacity, Cursor::new(&complete));
                let record = reader.vec_record()?.expect("empty quality line is present");
                let header = record.header();
                assert_eq!(header.id(), b"read1");
                assert!(record.sequence().is_empty());
                assert!(record.quality().is_empty());
                assert!(reader.vec_record()?.is_none());
                assert_eq!(reader.offset(), 4);
            }
        }
        Ok(())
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
            let record = reader.vec_record().unwrap().unwrap();
            let header = record.header();
            assert_eq!(
                header.components(),
                (b"first".as_slice(), b"note \t".as_slice())
            );
            assert_eq!(record.sequence(), b" \t");
            assert_eq!(record.separator(), b" first \t");
            assert_eq!(record.quality(), b" \x0c");
            assert_eq!(record.into_parts().0, first.as_slice());
            assert_eq!(reader.offset(), 6);
            let record = reader.vec_record().unwrap().unwrap();
            assert_eq!(record.into_parts().0, second.as_slice());
            assert_eq!(reader.offset(), 11);
            for _ in 0..2 {
                assert!(reader.vec_record().unwrap().is_none());
                assert_eq!(reader.offset(), 12);
            }
        }
    }

    #[test]
    fn a_spanning_record_does_not_copy_the_following_buffered_record() {
        let first = b"@long\r\nACGTACGTACGTACGT\r\n+\r\n1234567890123456\r\n";
        let second = b"@r\nAC\n+\n12\n";
        let input = [first.as_slice(), second].concat();
        let mut reader = FastqReader::with_capacity(first.len() - 1, input.as_slice());
        let record = reader.slice_record().unwrap().unwrap();
        assert_eq!(record.into_parts().0, first);
        let buffered_pointer = reader.reader.buffer().as_ptr();
        let record = reader.slice_record().unwrap().unwrap();
        let (raw, _) = record.into_parts();
        assert_eq!(raw, second);
        assert_eq!(raw.as_ptr(), buffered_pointer);
        assert!(reader.slice_record().unwrap().is_none());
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
        let record1 = reader.slice_record().unwrap().unwrap();
        let (raw1, _) = record1.into_parts();
        assert_eq!(raw1.as_ptr() as usize, destination.get() + prefix.len());
        assert_eq!(raw1, first.as_slice());
        let record2 = reader.slice_record().unwrap().unwrap();
        let (raw2, _) = record2.into_parts();
        assert_eq!(
            raw2.as_ptr() as usize,
            destination.get() + prefix.len() + first.len()
        );
        assert_eq!(raw2, second.as_slice());
        assert_eq!(reads.get(), 1);
        for _ in 0..3 {
            assert!(reader.slice_record().unwrap().is_none());
        }
    }

    #[test]
    fn large_records_span_many_reads_without_changing_retained_records() {
        let first = b"@first\nAC\n+\n12\n";
        let last = b"@last\nTG\n+\n34\n";
        let sequence = vec![b'A'; 8192];
        let quality = vec![b'!'; sequence.len()];
        let middle = [
            b"@large\r\n".as_slice(),
            &sequence,
            b"\r\n+large\r\n",
            &quality,
            b"\r\n",
        ]
        .concat();
        let input = [first.as_slice(), &middle, last].concat();
        for capacity in [1, 7, 128] {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let record1 = reader.vec_record().unwrap().unwrap();
            let record2 = reader.vec_record().unwrap().unwrap();
            let record3 = reader.vec_record().unwrap().unwrap();
            assert!(reader.vec_record().unwrap().is_none());
            assert_eq!(record2.sequence(), sequence);
            assert_eq!(record2.quality(), quality);
            assert_eq!(record1.into_parts().0, first.as_slice());
            assert_eq!(record2.into_parts().0, middle);
            assert_eq!(record3.into_parts().0, last.as_slice());
        }
    }

    #[test]
    fn final_cr_is_content_and_line_markers_in_quality_are_not_record_boundaries() {
        for (input, sequence, quality) in [
            (
                b"@read\nAC\n+\n1\r".as_slice(),
                b"AC".as_slice(),
                b"1\r".as_slice(),
            ),
            (b"@read\r\nAC\r\n+\r\n@+\r\n", b"AC", b"@+"),
        ] {
            for capacity in 1..=input.len() {
                let mut reader = FastqReader::with_capacity(capacity, input);
                let record = reader.vec_record().unwrap().unwrap();
                assert_eq!(record.sequence(), sequence);
                assert_eq!(record.quality(), quality);
                assert_eq!(record.into_parts().0, input);
                assert!(reader.vec_record().unwrap().is_none());
            }
        }
    }

    #[test]
    fn carriage_returns_in_a_saved_prefix_do_not_trim_unrelated_bytes() {
        for (input, id) in [
            (b"@r\rx\nAC\n+\n12\n".as_slice(), b"r\rx".as_slice()),
            (b"@long_identifier\r\nAC\n+\n12\n", b"long_identifier"),
        ] {
            for capacity in 0..=input.len() + 1 {
                let mut reader = FastqReader::with_capacity(capacity, input);
                let record = reader.slice_record().unwrap().unwrap();
                let header = record.header();
                assert_eq!(header.id(), id, "capacity {capacity}");
                assert_eq!(record.sequence(), b"AC");
                assert_eq!(record.quality(), b"12");
                assert_eq!(record.into_parts().0, input);
                assert_eq!(reader.offset(), 4);
                assert!(reader.slice_record().unwrap().is_none());
            }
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

        for (input, expected_line) in [(b"read\n".as_slice(), 1), (b"@read\nAC\nwrong\n", 3)] {
            for capacity in 0..=input.len() + 1 {
                for borrowed in [false, true] {
                    let mut reader = FastqReader::with_capacity(capacity, FailsNext(input));
                    let error = if borrowed {
                        reader.slice_record().unwrap_err()
                    } else {
                        reader.vec_record().unwrap_err()
                    };
                    let Error::Parse { source } = error else {
                        panic!("invalid input must be rejected before requesting more bytes");
                    };
                    assert_eq!(source.line(), expected_line);
                    assert!(matches!(
                        source.kind(),
                        ParseErrorKind::InvalidHeader | ParseErrorKind::InvalidSeparator
                    ));
                }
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
                    let record = reader.slice_record().unwrap().unwrap();
                    assert_eq!(record.into_parts().0, input);
                } else {
                    let record = reader.vec_record().unwrap().unwrap();
                    assert_eq!(record.into_parts().0, input);
                }
                assert_eq!(reader.offset(), 4);
                let Error::Read { source } = reader.vec_record().unwrap_err() else {
                    panic!("the read after EOF must be left to the next call");
                };
                assert_eq!(source.kind(), io::ErrorKind::Other);
            }
        }
    }

    #[test]
    fn error_messages_preserve_utf8_across_chunk_boundaries() {
        for (input, expected, expected_line) in [
            (
                "réad\n",
                "expected a FASTQ header starting with '@' (lines read: 1)\nréad",
                1,
            ),
            (
                "@réad 描述\nAC\n错误\n",
                "FASTQ record (lines read: 3): expected a separator starting with '+'\n@réad 描述\nAC\n错误",
                3,
            ),
            (
                "@réad 描述\nAC\n+réad\n1\n",
                "FASTQ record (lines read: 4): sequence and quality must have the same byte length (sequence: 2, quality: 1)\n@réad 描述\nAC\n+réad\n1",
                4,
            ),
            (
                "@réad 描述",
                "FASTQ record (lines read: 0): input ended before the sequence line\n@réad 描述",
                0,
            ),
            (
                "@réad 描述\nAC\n+\n",
                "FASTQ record (lines read: 3): input ended before the quality line\n@réad 描述\nAC\n+",
                3,
            ),
        ] {
            for capacity in 0..=input.len() + 1 {
                let mut reader = FastqReader::with_capacity(capacity, input.as_bytes());
                let Error::Parse { source } = reader.slice_record().unwrap_err() else {
                    panic!("expected a parse error");
                };
                assert_eq!(source.line(), expected_line);
                assert_eq!(source.to_string(), expected, "capacity {capacity}");
            }
        }
    }

    #[test]
    fn failures_identify_the_kind_and_physical_line_across_buffer_sizes() {
        let cases: &[(&[u8], &ParseErrorKind, usize)] = &[
            (b"read1", &ParseErrorKind::InvalidHeader, 0),
            (b"\nread1\nAC\n+\n12\n", &ParseErrorKind::InvalidHeader, 2),
            (b"@read1\n", &ParseErrorKind::MissingSequence, 1),
            (b"@read1\nAC", &ParseErrorKind::MissingSeparator, 1),
            (b"@read1\nAC\n", &ParseErrorKind::MissingSeparator, 2),
            (b"@read1\nAC\n+", &ParseErrorKind::MissingQuality, 2),
            (b"@read1\nAC\n+\n", &ParseErrorKind::MissingQuality, 3),
            (
                b"@read1\nAC\nwrong\n12\n",
                &ParseErrorKind::InvalidSeparator,
                3,
            ),
            (b"@read1\nAC\n\n12\n", &ParseErrorKind::InvalidSeparator, 3),
        ];
        for &(input, expected_kind, expected_line) in cases {
            for capacity in 0..=input.len() + 1 {
                let mut reader = FastqReader::with_capacity(capacity, input);
                let error = reader.vec_record().unwrap_err();
                let Error::Parse { source: parse } = error else {
                    panic!("expected a parse error: {error}");
                };
                assert_eq!(parse.kind(), expected_kind);
                assert_eq!(parse.line(), expected_line);
                let diagnostic = parse.to_string();
                let offset = reader.offset();
                let Error::Parse { source } = reader.slice_record().unwrap_err() else {
                    panic!("retry must return the same parse error");
                };
                assert_eq!(
                    (source.line(), source.to_string()),
                    (expected_line, diagnostic)
                );
                assert_eq!(reader.offset(), offset);
            }
        }
    }

    #[test]
    fn length_mismatch_reports_both_lengths_across_buffer_sizes() {
        for (input, expected_line) in [
            (b"\r\n@read1\r\nAC\r\n+\r\n1\r\n".as_slice(), 5),
            (b"@read1\nAC\n+\n1", 3),
        ] {
            for capacity in 0..=input.len() + 1 {
                let mut reader = FastqReader::with_capacity(capacity, input);
                let owned = reader.vec_record().unwrap_err();
                let offset = reader.offset();
                let retry = reader.slice_record().unwrap_err();
                assert_eq!(reader.offset(), offset);
                assert_eq!(owned.to_string(), retry.to_string());
                for error in [owned, retry] {
                    let Error::Parse { source } = error else {
                        panic!("expected a parse error");
                    };
                    let ParseErrorKind::LengthMismatch(lengths) = source.kind() else {
                        panic!("expected unequal sequence and quality lengths");
                    };
                    assert_eq!(lengths.sequence_len(), 2);
                    assert_eq!(lengths.quality_len(), 1);
                    assert_eq!(source.line(), expected_line);
                }
            }
        }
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
            let error = reader.vec_record().unwrap_err();
            let Error::Read { source } = error else {
                panic!("I/O failures must not become EOF or parse failures: {error}");
            };
            assert_eq!(
                reader.offset() + 1,
                input[..split].iter().filter(|&&byte| byte == b'\n').count() + 1
            );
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
            let owned = reader.vec_record().unwrap().unwrap();
            assert_eq!(reader.offset(), 4);
            let Err(Error::Read { source }) = reader.slice_record() else {
                panic!("the interruption must reach the caller");
            };
            assert_eq!(source.kind(), io::ErrorKind::Interrupted);
            assert_eq!(reader.offset(), 5);
            assert_eq!(
                reader.slice_record().unwrap().unwrap().into_parts().0,
                second
            );
            assert_eq!(reader.offset(), 8);
            assert!(reader.vec_record().unwrap().is_none());
            assert_eq!(owned.into_parts().0, first);
        }
    }

    #[test]
    fn reading_modes_can_alternate_and_owned_records_survive_later_reads() {
        let first = b"@first\tnote\r\nA\xff\r\n++first\r\n12\r\n";
        let second = b"@second\nTG\n+\n34\n";
        let third = b"@third\n\n+third\n\n";
        let last = b"@last\nAC\n+\n56";
        let input = [b" \t\n".as_slice(), first, second, third, last].concat();
        for capacity in 0..=input.len() + 1 {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let record = reader.slice_record().unwrap().unwrap();
            let field = record.field();
            assert_eq!(
                field.into_parts(),
                FastqParts::new(
                    HeaderParts::Full(b"first\tnote".as_slice()),
                    b"A\xff",
                    b"+first",
                    b"12",
                ),
            );

            let owned = reader.vec_record().unwrap().unwrap();
            let record = reader.slice_record().unwrap().unwrap();
            let empty = record.field();
            assert_eq!(
                empty.into_parts(),
                FastqParts::new(HeaderParts::Full(b"third".as_slice()), b"", b"third", b""),
            );
            assert_eq!(reader.slice_record().unwrap().unwrap().into_parts().0, last);
            assert!(reader.slice_record().unwrap().is_none());
            assert!(reader.vec_record().unwrap().is_none());
            assert_eq!(reader.offset(), 17);
            drop(reader);
            assert_eq!(owned.into_parts().0, second.as_slice());
        }
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn bytes_records_survive_refills_and_dropping_the_reader() {
        let first = b"@first note\r\nAC\r\n+first\r\n12\r\n";
        let sequence = vec![b'A'; 8192];
        let quality = vec![b'!'; sequence.len()];
        let large = [b"@large\n".as_slice(), &sequence, b"\n+\n", &quality, b"\n"].concat();
        let last = b"@last\nTG\n+\n34";
        let input = [first.as_slice(), &large, last].concat();

        for capacity in [1, 17, 4096] {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let first_record = reader.bytes_mut_record().unwrap().unwrap();
            let large_record = reader.bytes_mut_record().unwrap().unwrap();
            let last_record = reader.bytes_mut_record().unwrap().unwrap();
            assert!(reader.slice_record().unwrap().is_none());
            assert_eq!(reader.offset(), 12);
            drop(reader);

            let header = first_record.header();
            assert_eq!(
                header.components(),
                (b"first".as_slice(), b"note".as_slice())
            );
            assert_eq!(first_record.separator(), b"first");
            assert_eq!(first_record.into_parts().0.as_ref(), first);
            assert_eq!(large_record.sequence(), sequence);
            assert_eq!(large_record.quality(), quality);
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
            let first = reader.vec_record().unwrap().unwrap();
            assert!(reader.vec_record().unwrap().is_none());
            assert_eq!(reader.offset(), 4);
            let second = reader.slice_record().unwrap().unwrap();
            let header = second.header();
            assert_eq!(header.id(), b"second");
            assert_eq!(second.sequence(), b"TG");
            assert_eq!(second.quality(), b"23");
            assert_eq!(reader.offset(), 8);
            assert!(reader.vec_record().unwrap().is_none());
            assert_eq!(first.into_parts().0, b"@first\nA\n+\n1".as_slice());
        }
    }

    #[test]
    fn retained_records_keep_their_fields_and_original_bytes_across_buffer_sizes() {
        let input = b" \t\r\n@r1\tMIRE{UMI:AC}\r\nA\xff\r\n+r1\r\n!~\r\n\n@r2\nTG\n+\n12";
        for capacity in 0..=input.len() + 1 {
            let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
            let first = reader.vec_record().unwrap().unwrap();
            let second = reader.vec_record().unwrap().unwrap();
            for _ in 0..3 {
                assert!(reader.vec_record().unwrap().is_none());
                assert_eq!(reader.offset(), 10);
            }
            assert_eq!(
                first.parts(),
                FastqParts::new(
                    HeaderParts::Full(b"r1\tMIRE{UMI:AC}".as_slice()),
                    b"A\xff",
                    b"r1",
                    b"!~",
                )
            );
            assert_eq!(
                second.parts(),
                FastqParts::new(HeaderParts::Full(b"r2".as_slice()), b"TG", b"", b"12")
            );
            assert_eq!(
                first.into_parts().0,
                b"@r1\tMIRE{UMI:AC}\r\nA\xff\r\n+r1\r\n!~\r\n".as_slice()
            );
            assert_eq!(second.into_parts().0, b"@r2\nTG\n+\n12".as_slice());
        }
    }

    #[test]
    fn separator_ranges_exclude_exactly_one_marker() {
        for content in [
            b"".as_slice(),
            b"read1",
            b"+read1",
            b"++",
            b" \tread1 \t",
            b"\xff",
        ] {
            for newline in [b"\n".as_slice(), b"\r\n"] {
                let input = [
                    b"@read1".as_slice(),
                    newline,
                    b"AC",
                    newline,
                    b"+",
                    content,
                    newline,
                    b"12",
                    newline,
                ]
                .concat();
                for capacity in 0..=input.len() + 1 {
                    let mut reader = FastqReader::with_capacity(capacity, input.as_slice());
                    let record = reader.vec_record().unwrap().unwrap();
                    assert_eq!(record.separator(), content);
                    assert_eq!(record.parts().separator, content);
                    assert_eq!(*record.field().separator(), content);
                    assert_eq!(record.as_slice_record().into_parts().0, input.as_slice());
                    let (data, ranges) = record.into_parts();
                    let separator_start =
                        b"@read1".len() + newline.len() + b"AC".len() + newline.len() + 1;
                    assert_eq!(
                        ranges.separator,
                        separator_start..separator_start + content.len()
                    );
                    assert_eq!(data[ranges.separator.start - 1], b'+');
                    assert_eq!(&data[ranges.separator], content);
                    assert!(reader.vec_record().unwrap().is_none());
                }
            }
        }
    }

    fn create_reader(data: &str) -> FastqReader<Cursor<&[u8]>> {
        let reader = Cursor::new(data.as_bytes());
        FastqReader::new(reader)
    }
}
