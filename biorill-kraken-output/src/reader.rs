use std::io::{BufRead, Read};

use bytesreader::policy::DefaultPolicy;
use bytesreader::BytesReader;
use stringbytes::StringBytes;

use crate::domain::parser::{KrakenOutputParser, ParsingStep, ReadingState};
use crate::error::KrakenOutputReadError;
use crate::{KrakenOutputFields, KrakenOutputRecord};

/// Reads one classification per read or read pair from standard Kraken output.
///
/// Both classified and unclassified records are returned in input order, including
/// repeated sequence IDs. Lines containing only ASCII whitespace are skipped.
/// LF, CRLF, and a final record without a newline are accepted.
///
/// ```
/// use biorill_kraken_output::{Ends, KrakenOutputReader, ReadEvidence, ReadLength};
///
/// let input = b"C\tr1\tBacteria (taxid 2)\t98|94\t2:64 |:| 0:10\nU\tr2\t0\t50\t0:16\n";
/// let mut reader = KrakenOutputReader::new(input.as_slice());
/// let pair = reader.borrowed_record()?.unwrap();
/// assert_eq!(pair.seqid(), b"r1");
/// assert_eq!(pair.taxid(), "2");
/// assert_eq!(pair.term(), Some(b"Bacteria".as_slice()));
/// assert_eq!(pair.read_length(), &ReadLength::Paired(98, 94));
/// let ReadEvidence::Hits(Ends::Paired(first, second)) = pair.parse_hits()? else {
///     panic!("expected hits for both mates");
/// };
/// assert_eq!(first.length(), 98);
/// assert_eq!(second.lcas().next().unwrap()?.kmer_count(), 10);
/// assert!(!reader.borrowed_record()?.unwrap().is_classified());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct KrakenOutputReader<R: Read + ?Sized> {
    parser: KrakenOutputParser,
    state: ReadingState,
    reader: BytesReader<R, DefaultPolicy>,
}

impl<R: Read> KrakenOutputReader<R> {
    /// Creates a reader with the default buffer capacity.
    pub fn new(source: R) -> Self {
        Self::with_capacity(8 << 10, source)
    }

    /// Creates a reader with the requested buffer size in bytes. Zero uses one byte.
    /// Records may exceed the buffer size.
    pub fn with_capacity(capacity: usize, source: R) -> Self {
        Self {
            parser: KrakenOutputParser,
            state: ReadingState::default(),
            reader: BytesReader::with_capacity(capacity.max(1), source),
        }
    }
}

impl<R: Read + ?Sized> KrakenOutputReader<R> {
    /// Returns the number of lines consumed, including skipped blank lines.
    /// A whitespace-only tail at EOF is counted once its newline is read.
    #[inline]
    pub fn offset(&self) -> usize {
        self.state.offset()
    }

    /// Borrows the next record, or returns `None` at EOF.
    /// A record spanning input buffers may require allocation and copying.
    ///
    /// # Errors
    /// Invalid columns, classification, taxon, or read lengths return a parse error with the
    /// one-based line number. Reading again retries the same line.
    /// After an I/O error, reading can resume on the interrupted line. Hit-list
    /// errors are reported when you parse the hits or iterate over the mappings.
    pub fn borrowed_record(
        &mut self,
    ) -> Result<Option<KrakenOutputRecord<&[u8]>>, KrakenOutputReadError> {
        self.read_with(|line| line)
    }

    /// Copies the next record into its own vector, or returns `None` at EOF.
    /// Returns the same errors as [`Self::borrowed_record`].
    #[inline]
    pub fn owned_record(
        &mut self,
    ) -> Result<Option<KrakenOutputRecord<Vec<u8>>>, KrakenOutputReadError> {
        self.read_with(<[u8]>::to_vec)
    }

    /// Borrows the parsed fields of the next classification, or returns `None` at EOF.
    /// Returns the same errors as [`Self::borrowed_record`].
    #[inline]
    pub fn borrowed_fields(
        &mut self,
    ) -> Result<Option<KrakenOutputFields<&[u8]>>, KrakenOutputReadError> {
        Ok(self.borrowed_record()?.map(KrakenOutputRecord::into_fields))
    }

    /// Reads the next classification, copying its text fields into owned byte vectors.
    /// Returns the same errors as [`Self::borrowed_record`].
    #[inline]
    pub fn owned_fields(
        &mut self,
    ) -> Result<Option<KrakenOutputFields<Vec<u8>>>, KrakenOutputReadError> {
        Ok(self
            .borrowed_fields()?
            .map(KrakenOutputFields::into_byte_vec_fields))
    }

    fn read_with<'a, T: StringBytes>(
        &'a mut self,
        take: impl FnOnce(&'a [u8]) -> T,
    ) -> Result<Option<KrakenOutputRecord<T>>, KrakenOutputReadError> {
        let finish = |reader: &'a mut BytesReader<R, DefaultPolicy>, consumed, layout| {
            let buf = take(reader.take_view(..consumed, None));
            // SAFETY: take borrows or copies the same bytes the parser used for layout.
            Ok(Some(unsafe {
                KrakenOutputRecord::from_parsed(buf, layout)
            }))
        };
        loop {
            let line = self.state.offset() + 1;
            let read_error = |source| KrakenOutputReadError::Read { line, source };
            let buf = self.reader.fill_buf().map_err(read_error)?;
            if buf.is_empty() {
                return Ok(None);
            }
            match self.parser.parse(buf, &mut self.state)? {
                ParsingStep::Complete { consumed, layout } => {
                    return finish(&mut self.reader, consumed, layout);
                }
                ParsingStep::NeedMore => {
                    if self.reader.read_more().map_err(read_error)? == 0 {
                        return match self
                            .parser
                            .parse_eof(self.reader.buffer(), &mut self.state)?
                        {
                            ParsingStep::Complete { consumed, layout } => {
                                finish(&mut self.reader, consumed, layout)
                            }
                            ParsingStep::Eof => Ok(None),
                            ParsingStep::NeedMore | ParsingStep::Skip(_) => {
                                unreachable!(
                                    "EOF cannot request more input or skip a terminated line"
                                )
                            }
                        };
                    }
                }
                ParsingStep::Skip(consumed) => self.reader.consume(consumed),
                ParsingStep::Eof => return Ok(None),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::{self, Read};

    use super::{KrakenOutputReadError, KrakenOutputReader};
    use crate::error::KrakenOutputParseError;
    use crate::ReadLength;

    #[test]
    fn buffer_boundaries_preserve_records_and_an_unterminated_final_line() {
        let input = b"C\tsame\t2\t7\t2:1\r\nU\tsame\tunclassified (taxid 0)\t0\t0:0\r";
        for capacity in 0..=input.len() {
            let mut reader = KrakenOutputReader::with_capacity(capacity, input.as_slice());
            let owned = reader.owned_record().unwrap().unwrap();
            let last = reader.borrowed_record().unwrap().unwrap();
            assert_eq!(last.seqid(), b"same");
            assert_eq!(last.term(), Some(b"unclassified".as_slice()));
            assert_eq!(last.hitlist(), b"0:0\r");
            assert!(reader.borrowed_record().unwrap().is_none());
            assert!(reader.borrowed_record().unwrap().is_none());
            assert_eq!(reader.offset(), 2);
            assert_eq!(owned.seqid(), b"same");
            assert_eq!(owned.hitlist(), b"2:1");
        }
    }

    #[test]
    fn blank_lines_are_skipped_between_records_and_at_the_end() {
        let input = b"\n \t\r\nU\ta\t0\t1\t\r\n\r\nC\tb\t2\t2\t2:1\n\t\n ";
        for capacity in [1, 4, input.len()] {
            let mut reader = KrakenOutputReader::with_capacity(capacity, input.as_slice());
            assert_eq!(reader.borrowed_record().unwrap().unwrap().seqid(), b"a");
            assert_eq!(reader.offset(), 3);
            assert_eq!(reader.owned_fields().unwrap().unwrap().seqid(), b"b");
            assert_eq!(reader.offset(), 5);
            assert!(reader.borrowed_record().unwrap().is_none());
            assert!(reader.borrowed_record().unwrap().is_none());
            assert_eq!(reader.offset(), 6);
        }
    }

    #[test]
    fn optional_hit_errors_leave_following_records_readable() {
        use crate::error::HitListError;
        use crate::{Ends, Mapping, ReadEvidence};

        let input =
            b"C\ta\t2\t12\t2:1 |:| 0:1\nC\tb\t2\t12|10\t2:3 2:x |:| A:4\nU\tc\t0\t12\t0:Q\n";
        for capacity in [1, input.len()] {
            let mut reader = KrakenOutputReader::with_capacity(capacity, input.as_slice());
            let first = reader.borrowed_record().unwrap().unwrap();
            assert_eq!(first.taxid(), "2");
            assert_eq!(
                first.parse_hits(),
                Err(HitListError::UnexpectedMateSeparator)
            );
            let second = reader.owned_fields().unwrap().unwrap();
            let last = reader.borrowed_fields().unwrap().unwrap();
            assert_eq!(last.parse_hits(), Ok(ReadEvidence::Quick(Ends::Single(12))));
            let ReadEvidence::Hits(Ends::Paired(first, second)) = second.parse_hits().unwrap()
            else {
                panic!("expected per-mate hits");
            };
            assert_eq!(first.length(), 12);
            assert_eq!(second.length(), 10);
            let mut mappings = first.lcas();
            assert_eq!(mappings.next().unwrap().unwrap().kmer_count(), 3);
            assert_eq!(
                mappings.next(),
                Some(Err(HitListError::InvalidLca { offset: 4 }))
            );
            assert_eq!(
                second.lcas().next().unwrap().unwrap().mapping(),
                &Mapping::Ambiguous
            );
        }
    }

    #[test]
    fn retrying_a_malformed_line_leaves_the_following_record_in_place() {
        for invalid in [b" \t?\n".as_slice(), b"missing columns\r\n"] {
            let input = [b"\t\r\n".as_slice(), invalid, b"C\tok\t2\t5\t0:0\n"].concat();
            for capacity in [2, input.len()] {
                let mut reader = KrakenOutputReader::with_capacity(capacity, input.as_slice());
                let first = reader.owned_record().unwrap_err();
                let retry = reader.borrowed_record().unwrap_err();
                for error in [first, retry] {
                    assert!(matches!(
                        error,
                        KrakenOutputReadError::Parse {
                            line: 2,
                            source: KrakenOutputParseError::FieldCount
                        }
                    ));
                }
                assert_eq!(reader.offset(), 1);
            }
        }
    }

    #[test]
    fn borrowed_record_borrows_a_complete_line_from_the_input_buffer() {
        let input = b"C\ta\t2\t7\t2:Q\nU\tb\t0\t4\t0:Q\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let reader: &mut KrakenOutputReader<dyn Read + '_> = &mut reader;
        reader.reader.read_more().unwrap();
        let start = reader.reader.buffer().as_ptr();
        let line = reader.borrowed_record().unwrap().unwrap().into_inner();
        assert_eq!(line, b"C\ta\t2\t7\t2:Q\n");
        assert_eq!(line.as_ptr(), start);
    }

    #[test]
    fn an_unterminated_line_is_returned_before_the_source_is_polled_again() {
        struct Source(u8);
        impl Read for Source {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                self.0 += 1;
                match self.0 {
                    1 => b"U\tr\t0\t1\t0:Q".as_slice().read(buf),
                    2 => Ok(0),
                    3 => Err(io::ErrorKind::WouldBlock.into()),
                    4 => b"C\ts\t2\t1\t2:Q\n".as_slice().read(buf),
                    _ => Ok(0),
                }
            }
        }
        let mut reader = KrakenOutputReader::new(Source(0));
        assert_eq!(
            reader.borrowed_record().unwrap().unwrap().into_inner(),
            b"U\tr\t0\t1\t0:Q"
        );
        assert!(
            matches!(reader.borrowed_record(), Err(KrakenOutputReadError::Read { line: 2, source }) if source.kind() == io::ErrorKind::WouldBlock)
        );
        assert_eq!(reader.borrowed_record().unwrap().unwrap().seqid(), b"s");
    }

    #[test]
    fn retrying_an_unterminated_malformed_line_reports_the_same_line_number() {
        let mut reader =
            KrakenOutputReader::with_capacity(2, b"U\tr\t0\t1\t0:Q\nno tabs".as_slice());
        assert_eq!(reader.borrowed_record().unwrap().unwrap().seqid(), b"r");
        for _ in 0..2 {
            assert!(matches!(
                reader.borrowed_record(),
                Err(KrakenOutputReadError::Parse {
                    line: 2,
                    source: KrakenOutputParseError::FieldCount
                })
            ));
            assert_eq!(reader.offset(), 1);
        }
    }

    #[test]
    fn owned_columns_outlive_the_reader() {
        let mut reader = KrakenOutputReader::with_capacity(
            4,
            b"C\tfirst\t2\t75|72\t2:Q\r\nU\tsecond\t0\t0\t0:0".as_slice(),
        );
        let first = reader.owned_fields().unwrap().unwrap();
        let second = reader.borrowed_fields().unwrap().unwrap();
        assert_eq!(second.seqid(), b"second");
        drop(reader);
        assert_eq!(first.seqid(), b"first");
        assert_eq!(first.read_length(), &ReadLength::Paired(75, 72));
        assert_eq!(first.hitlist(), b"2:Q");
    }

    #[test]
    fn io_error_preserves_the_partial_record() {
        struct Source(u8);
        impl Read for Source {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                self.0 += 1;
                let data = match self.0 {
                    1 => b"\nC\tread".as_slice(),
                    2 => return Err(io::ErrorKind::WouldBlock.into()),
                    3 => b"1\t2\t5\t0:0\n",
                    _ => b"",
                };
                buf[..data.len()].copy_from_slice(data);
                Ok(data.len())
            }
        }
        let mut reader = KrakenOutputReader::new(Source(0));
        assert!(matches!(
            reader.borrowed_record(),
            Err(KrakenOutputReadError::Read { line: 2, .. })
        ));
        assert_eq!(reader.offset(), 1);
        assert_eq!(reader.owned_record().unwrap().unwrap().seqid(), b"read1");
        assert_eq!(reader.offset(), 2);
    }
}
