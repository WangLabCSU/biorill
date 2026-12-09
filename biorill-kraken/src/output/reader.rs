use std::io::{BufRead, Read};

use bytes::BytesMut;
use bytesreader::policy::DefaultPolicy;
use bytesreader::BytesReader;
use stringbytes::AsBytes;

use super::domain::parser::{KrakenOutputParser, ParsingStep, ReadingState};
use super::error::KrakenOutputReadError;
use super::{KrakenOutputEntry, KrakenOutputFields};

/// Reads one classification per read or read pair from standard Kraken output.
///
/// Both classified and unclassified records are returned in input order, including
/// repeated sequence IDs. Lines containing only ASCII whitespace are skipped.
/// LF, CRLF, and a final record without a newline are accepted.
///
/// Use [`Self::borrowed_entry`] or [`Self::borrowed_fields`] to borrow from the
/// reader without parsing complex columns. Use [`Self::owned_entry`],
/// [`Self::owned_fields`], or [`Self::bytes_mut_entry`] to retain records across reads.
///
/// ```
/// use biorill_kraken::output::{FragmentHits, KrakenOutputReader, Lca, Status};
/// use biorill_kraken::Taxid;
///
/// let input = b"C\tr1\tBacteria (taxid 2)\t98|94\t2:64 |:| 0:10\nU\tr2\t0\t50\t0:16\n";
/// let mut reader = KrakenOutputReader::new(input.as_slice());
/// let pair = reader.borrowed_entry()?.unwrap();
/// assert_eq!(pair.seqid(), b"r1");
/// let taxon = pair.parse_taxon()?;
/// assert_eq!(taxon.taxid(), Taxid::new(2));
/// assert_eq!(taxon.term(), Some(b"Bacteria".as_slice()));
/// let FragmentHits::Paired(first, second) = pair.parse_hits()? else {
///     panic!("expected hits for both mates");
/// };
/// assert_eq!(first.length(), 98);
/// assert_eq!(second.hitlist()[0], Lca::no_hit(10).unwrap());
/// assert_eq!(reader.borrowed_entry()?.unwrap().parse_status()?, Status::Unclassified);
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
    /// Returns the zero-based byte offset of the next record in the input.
    /// Records and skipped blank lines include their line endings in this count.
    /// After a parse error, the offset points to the start of the rejected record.
    #[inline]
    pub fn offset(&self) -> u64 {
        self.state.offset()
    }

    /// Borrows the next five-column entry, or returns `None` at EOF.
    /// A line spanning input buffers may require allocation and copying.
    ///
    /// # Errors
    /// Returns an I/O error or a column-count error with the rejected record and its
    /// byte offset. Reading again retries the interrupted or malformed line.
    /// Returns [`KrakenOutputReadError::OffsetOverflow`] if consuming the next line
    /// would exceed the largest 64-bit byte offset.
    #[inline]
    pub fn borrowed_entry(
        &mut self,
    ) -> Result<Option<KrakenOutputEntry<&[u8]>>, KrakenOutputReadError> {
        self.read_with(|reader, len| reader.take_view(..len, None))
    }

    /// Copies the next complete line into its own vector, or returns `None` at EOF.
    #[inline]
    pub fn owned_entry(
        &mut self,
    ) -> Result<Option<KrakenOutputEntry<Vec<u8>>>, KrakenOutputReadError> {
        self.read_with(|reader, len| reader.take_view(..len, None).to_vec())
    }

    /// Takes the next complete line as an owned [`BytesMut`], or returns `None` at EOF.
    /// Taking the line does not copy its bytes. Refilling the input buffer may allocate or copy.
    #[inline]
    pub fn bytes_mut_entry(
        &mut self,
    ) -> Result<Option<KrakenOutputEntry<BytesMut>>, KrakenOutputReadError> {
        self.read_with(|reader, len| reader.take_bytes(..len, None))
    }

    /// Borrows the next record's five columns as editable [`KrakenOutputFields`] without
    /// parsing complex fields or allocating. Returns `None` at EOF.
    #[inline]
    pub fn borrowed_fields(
        &mut self,
    ) -> Result<Option<KrakenOutputFields<&[u8]>>, KrakenOutputReadError> {
        Ok(self.borrowed_entry()?.map(KrakenOutputFields::from))
    }

    /// Copies the next record's five columns into independent vectors without parsing
    /// complex fields. Returns `None` at EOF.
    #[inline]
    pub fn owned_fields(
        &mut self,
    ) -> Result<Option<KrakenOutputFields<Vec<u8>>>, KrakenOutputReadError> {
        Ok(self
            .borrowed_fields()?
            .map(KrakenOutputFields::into_byte_vec_fields))
    }

    #[inline(always)]
    fn read_with<'a, T: AsBytes>(
        &'a mut self,
        take: impl FnOnce(&'a mut BytesReader<R, DefaultPolicy>, usize) -> T,
    ) -> Result<Option<KrakenOutputEntry<T>>, KrakenOutputReadError> {
        let record = loop {
            let buf = self.reader.fill_buf()?;
            if buf.is_empty() {
                return Ok(None);
            }
            match self.parser.parse(buf, &mut self.state)? {
                ParsingStep::Complete(record) => break record,
                ParsingStep::NeedMore => {
                    if self.reader.read_more()? > 0 {
                        continue;
                    }
                    match self.parser.parse_eof(self.reader.buffer(), &self.state)? {
                        ParsingStep::Complete(record) => break record,
                        ParsingStep::Eof => return Ok(None),
                        _ => {
                            unreachable!("EOF cannot request more input or skip a terminated line")
                        }
                    }
                }
                ParsingStep::Skip(consumed) => {
                    self.state = self.state.advanced(consumed)?;
                    self.reader.consume(consumed);
                }
                ParsingStep::Eof => return Ok(None),
            }
        };
        // Advance offset (and check for `u64` overflow) before removing bytes from `self.reader`,
        // so an overflow error leaves the pending record intact for retries.
        let consumed = record.len();
        let next = self.state.advanced(consumed)?;
        let line = take(&mut self.reader, consumed);
        // SAFETY: `record` was parsed from `self.reader.buffer()[..consumed]`
        // (`consumed <= buffer.len()`), and `take` extracts those exact `0..consumed` bytes.
        let entry = unsafe { record.into_entry(line) };
        self.state = next;
        Ok(Some(entry))
    }
}

#[cfg(test)]
mod tests {
    use std::io::{self, Read};

    use super::{KrakenOutputReadError, KrakenOutputReader};
    use crate::output::error::HitListError;
    use crate::output::{FragmentHits, Lca};
    use crate::Taxid;

    #[test]
    fn buffer_boundaries_preserve_records_and_an_unterminated_final_line() {
        let input = b"C\tsame\t2\t7\t2:1\r\nU\tsame\tunclassified (taxid 0)\t0\t0:0\r";
        for capacity in 0..=input.len() {
            let mut reader = KrakenOutputReader::with_capacity(capacity, input.as_slice());
            let owned = reader.owned_entry().unwrap().unwrap();
            let last = reader.borrowed_entry().unwrap().unwrap();
            assert_eq!(last.seqid(), b"same");
            assert_eq!(
                last.parse_taxon().unwrap().term(),
                Some(b"unclassified".as_slice())
            );
            assert_eq!(
                last.parse_hits(),
                Err(HitListError::InvalidLca { offset: 0 })
            );
            assert!(reader.borrowed_entry().unwrap().is_none());
            assert!(reader.borrowed_entry().unwrap().is_none());
            assert_eq!(reader.offset(), input.len() as u64);
            assert_eq!(owned.seqid(), b"same");
            let FragmentHits::Single(read) = owned.parse_hits().unwrap() else {
                panic!("expected one read");
            };
            assert_eq!(
                &read.hitlist()[..],
                &[Lca::taxon(Taxid::new(2), 1).unwrap()]
            );
        }
    }

    #[test]
    fn blank_lines_are_skipped_between_records_and_at_the_end() {
        let input = b"\n \t\r\nU\ta\t0\t1\t\r\n\r\nC\tb\t2\t2\t2:1\n\t\n ";
        for capacity in [1, 4, input.len()] {
            let mut reader = KrakenOutputReader::with_capacity(capacity, input.as_slice());
            assert_eq!(reader.borrowed_entry().unwrap().unwrap().seqid(), b"a");
            assert_eq!(reader.offset(), 15);
            assert_eq!(reader.owned_fields().unwrap().unwrap().seqid, b"b");
            assert_eq!(reader.offset(), 29);
            assert!(reader.borrowed_entry().unwrap().is_none());
            assert!(reader.borrowed_entry().unwrap().is_none());
            assert_eq!(reader.offset(), 31);
        }
    }

    #[test]
    fn optional_hit_errors_are_deferred_until_parsed() {
        let input =
            b"C\ta\t2\t12\t2:1 |:| 0:1\nC\tb\t2\t12|10\t2:3 2:x |:| A:4\nU\tc\t0\t12\t0:Q\n";
        for capacity in [1, input.len()] {
            let mut reader = KrakenOutputReader::with_capacity(capacity, input.as_slice());
            let first = reader.borrowed_entry().unwrap().unwrap();
            assert_eq!(first.parse_taxon().unwrap().taxid(), Taxid::new(2));
            assert_eq!(
                first.parse_hits(),
                Err(HitListError::UnexpectedMateSeparator)
            );
            let second = reader.owned_fields().unwrap().unwrap();
            assert_eq!(second.seqid, b"b");
            assert_eq!(
                second.parse_hits(),
                Err(HitListError::InvalidLca { offset: 4 })
            );
            let last = reader.borrowed_fields().unwrap().unwrap();
            assert_eq!(
                last.parse_hits().unwrap(),
                FragmentHits::quick_single(12, Taxid::UNCLASSIFIED)
            );
        }
    }

    #[test]
    fn retrying_a_malformed_line_leaves_the_following_record_in_place() {
        for (invalid, expected) in [
            (b" \t?\n".as_slice(), " \t?"),
            (b"missing\xffcolumns\r\n", "missing\u{FFFD}columns"),
        ] {
            let input = [b"\t\r\n".as_slice(), invalid, b"C\tok\t2\t5\t0:0\n"].concat();
            for capacity in [2, input.len()] {
                let mut reader = KrakenOutputReader::with_capacity(capacity, input.as_slice());
                let first = reader.owned_entry().unwrap_err();
                let retry = reader.borrowed_entry().unwrap_err();
                for error in [first, retry] {
                    let KrakenOutputReadError::Parse { source } = error else {
                        panic!("expected a parse error");
                    };
                    assert_eq!(source.offset(), 3);
                    assert_eq!(source.record(), expected);
                }
                assert_eq!(reader.offset(), 3);
            }
        }
    }

    #[test]
    fn borrowed_entry_borrows_a_complete_line_from_the_input_buffer() {
        let input = b"C\ta\t2\t7\t2:Q\nU\tb\t0\t4\t0:Q\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let reader: &mut KrakenOutputReader<dyn Read + '_> = &mut reader;
        reader.reader.read_more().unwrap();
        let start = reader.reader.buffer().as_ptr();
        let (line, _) = reader.borrowed_entry().unwrap().unwrap().into_parts();
        assert_eq!(line, b"C\ta\t2\t7\t2:Q\n");
        assert_eq!(line.as_ptr(), start);
    }

    #[test]
    fn borrowed_fields_borrow_the_readers_sequence_id() {
        let input = b"C\tread\t2\t7\t2:1\n";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        reader.reader.read_more().unwrap();
        let line = reader.reader.buffer();
        let seqid = line[2..6].as_ptr();

        let fields = reader.borrowed_fields().unwrap().unwrap();
        assert_eq!(fields.seqid.as_ptr(), seqid);
    }

    #[test]
    fn bytes_mut_entry_keeps_the_input_allocation_across_reads() {
        let input = b"U\ta\t0\t7\t0:Q\r\nC\tb\t2\t4\t2:1";
        let mut reader = KrakenOutputReader::with_capacity(input.len(), input.as_slice());
        reader.reader.read_more().unwrap();
        let start = reader.reader.buffer().as_ptr();
        let entry = reader.bytes_mut_entry().unwrap().unwrap();
        assert_eq!(reader.borrowed_fields().unwrap().unwrap().seqid, b"b");
        drop(reader);
        let (line, _) = entry.into_parts();
        assert_eq!(line.as_ptr(), start);
        assert_eq!(&line[..], b"U\ta\t0\t7\t0:Q\r\n");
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
            reader.borrowed_entry().unwrap().unwrap().into_parts().0,
            b"U\tr\t0\t1\t0:Q"
        );
        assert!(
            matches!(reader.borrowed_entry(), Err(KrakenOutputReadError::Read { source }) if source.kind() == io::ErrorKind::WouldBlock)
        );
        assert_eq!(reader.borrowed_entry().unwrap().unwrap().seqid(), b"s");
    }

    #[test]
    fn retrying_an_unterminated_malformed_line_reports_the_same_byte_offset() {
        let mut reader =
            KrakenOutputReader::with_capacity(2, b"U\tr\t0\t1\t0:Q\nno tabs".as_slice());
        assert_eq!(reader.borrowed_entry().unwrap().unwrap().seqid(), b"r");
        for _ in 0..2 {
            let Err(KrakenOutputReadError::Parse { source }) = reader.borrowed_entry() else {
                panic!("expected a parse error");
            };
            assert_eq!(source.record(), "no tabs");
            assert_eq!(source.offset(), 12);
            assert_eq!(reader.offset(), 12);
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
        assert_eq!(second.seqid, b"second");
        drop(reader);
        assert_eq!(first.seqid, b"first");
        assert_eq!(
            first.parse_hits().unwrap(),
            FragmentHits::quick_paired(75, 72, Taxid::new(2))
        );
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
            reader.borrowed_entry(),
            Err(KrakenOutputReadError::Read { source }) if source.kind() == io::ErrorKind::WouldBlock
        ));
        assert_eq!(reader.offset(), 1);
        assert_eq!(reader.owned_entry().unwrap().unwrap().seqid(), b"read1");
        assert_eq!(reader.offset(), 17);
    }
}
