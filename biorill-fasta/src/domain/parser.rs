use std::sync::LazyLock;

use memchr::{memchr, memmem};
use stringbytes::AsBytes;

use super::vo::{FastaEntry, RecordLayout};
use crate::error::{FastaParseError, FastaReadError};

pub(crate) struct FastaParser;

/// Input position and progress within the record retained across refills.
#[derive(Default)]
pub(crate) struct ReadingState {
    // First byte not yet scanned in the retained buffer.
    scanned: usize,
    // Absolute input offset of the first byte in the retained buffer.
    offset: u64,
    record: RecordState,
}

impl ReadingState {
    #[inline]
    pub(crate) fn offset(&self) -> u64 {
        self.offset
    }

    /// Consume a complete record or blank line and start scanning the next one.
    pub(crate) fn consume(&mut self, len: usize) -> Result<(), FastaReadError> {
        self.offset = self
            .offset
            .checked_add(len as u64)
            .ok_or(FastaReadError::OffsetOverflow)?;
        self.scanned = 0;
        self.record = RecordState::default();
        Ok(())
    }
}

// Once the header is complete, its line ending occupies header_end..sequence_start.
#[derive(Default)]
struct RecordState {
    header_end: usize,
    // Zero until the header's LF is found; even an empty title starts with '>'.
    sequence_start: usize,
}

pub(crate) enum ParsingStep {
    NeedMore,
    Skip(usize),
    Eof,
    Complete(ParsedRecord),
}

// Only the parser creates this result. Keep field boundaries and the complete
// record's extent together until the reader supplies its chosen storage.
pub(crate) struct ParsedRecord {
    consumed: usize,
    layout: RecordLayout,
}

impl FastaParser {
    // Before the first header, the buffer can also start with a blank or invalid
    // line. Refills retain that prefix and append at the saved scan position.
    pub(crate) fn parse(
        &self,
        buf: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastaParseError> {
        debug_assert!(state.scanned <= buf.len(), "pending buffer was shortened");

        if state.record.sequence_start != 0 {
            // Only a '>' in the new bytes can start another record. Leave its
            // preceding byte for parse_sequence to check, even when the refill
            // splits the LF from the '>'.
            // SAFETY: the reader retains the scanned prefix across refills.
            let tail = unsafe { buf.get_unchecked(state.scanned..) };
            let Some(pos) = memchr(b'>', tail) else {
                state.scanned = buf.len();
                return Ok(ParsingStep::NeedMore);
            };
            state.scanned += pos;
            return Ok(self.parse_sequence(buf, state));
        }

        debug_assert_eq!(state.record.header_end, 0);
        debug_assert_eq!(state.record.sequence_start, 0);
        // SAFETY: scanned starts at zero. After NeedMore, the reader retains
        // the scanned prefix, including across a failed refill.
        let tail = unsafe { buf.get_unchecked(state.scanned..) };
        let Some(pos) = memchr(b'\n', tail) else {
            state.scanned = buf.len();
            return Ok(ParsingStep::NeedMore);
        };
        let lf = state.scanned + pos;

        // SAFETY: lf is in buf, and a leading LF has no preceding byte.
        let header_end = if lf > 0 && unsafe { *buf.get_unchecked(lf - 1) } == b'\r' {
            lf - 1
        } else {
            lf
        };
        let sequence_start = lf + 1;

        // SAFETY: finding LF guarantees that buf contains at least one byte.
        if unsafe { *buf.get_unchecked(0) } != b'>' {
            // SAFETY: header_end is at or before the LF found in buf.
            let header = unsafe { buf.get_unchecked(..header_end) };
            if header.iter().all(u8::is_ascii_whitespace) {
                return Ok(ParsingStep::Skip(sequence_start));
            }
            return Err(FastaParseError::new(
                state.offset,
                String::from_utf8_lossy(header).into_owned(),
            ));
        }
        // Header validation is complete. An error above leaves the entry state intact.
        state.record = RecordState {
            header_end,
            sequence_start,
        };
        state.scanned = sequence_start;
        Ok(self.parse_sequence(buf, state))
    }

    fn parse_sequence(&self, buf: &[u8], state: &mut ReadingState) -> ParsingStep {
        static NEXT_HEADER: LazyLock<memmem::Finder<'static>> =
            LazyLock::new(|| memmem::Finder::new(b"\n>"));

        // Include the preceding byte: the header's LF can end an empty record,
        // and a refill can split the LF from the next header's '>'.
        let start = state.scanned - 1;
        // SAFETY: scanned is at least one byte past the header's LF index
        // and at most the length of the retained buffer.
        let tail = unsafe { buf.get_unchecked(start..) };
        if let Some(lf) = NEXT_HEADER.find(tail) {
            return ParsingStep::Complete(ParsedRecord {
                consumed: start + lf + 1,
                layout: RecordLayout {
                    header_end: state.record.header_end,
                    sequence_start: state.record.sequence_start,
                },
            });
        }
        state.scanned = buf.len();
        ParsingStep::NeedMore
    }

    /// Finish the retained input after a refill reaches EOF.
    pub(crate) fn parse_eof(
        &self,
        buf: &[u8],
        state: &ReadingState,
    ) -> Result<ParsingStep, FastaParseError> {
        let (header_end, sequence_start) = if state.record.sequence_start == 0 {
            // SAFETY: short-circuiting excludes an empty buffer before byte zero.
            if buf.is_empty() || unsafe { *buf.get_unchecked(0) } != b'>' {
                if buf.iter().all(u8::is_ascii_whitespace) {
                    return Ok(ParsingStep::Eof);
                }
                return Err(FastaParseError::new(
                    state.offset,
                    String::from_utf8_lossy(buf).into_owned(),
                ));
            }
            // An unterminated header at EOF has an empty sequence.
            (buf.len(), buf.len())
        } else {
            (state.record.header_end, state.record.sequence_start)
        };
        Ok(ParsingStep::Complete(ParsedRecord {
            consumed: buf.len(),
            layout: RecordLayout {
                header_end,
                sequence_start,
            },
        }))
    }
}

impl ParsedRecord {
    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.consumed
    }

    /// Attaches the parsed record's buffer without copying or revalidating it.
    ///
    /// # Safety
    /// `buf` must contain exactly the first `self.len()` bytes of the input
    /// that produced this result, in the same order.
    #[inline]
    pub(crate) unsafe fn into_entry<T: AsBytes>(self, buf: T) -> FastaEntry<T> {
        // SAFETY: the parser located the header and sequence within this record.
        // The caller supplies exactly those record bytes.
        unsafe { FastaEntry::from_parsed(buf, self.layout) }
    }
}

#[cfg(test)]
mod tests {
    use super::{FastaParser, ParsedRecord, ParsingStep, ReadingState};
    use crate::error::FastaReadError;
    use crate::RecordLayout;

    #[test]
    fn a_resumed_sequence_ends_at_the_next_line_start_marker() {
        let parser = FastaParser;
        let first = b">a\r\nAC>GT\r\n";
        let input = b">a\r\nAC>GT\r\n>b\n";
        for split in 4..=first.len() {
            let mut state = ReadingState::default();
            assert!(matches!(
                parser.parse(&input[..split], &mut state).unwrap(),
                ParsingStep::NeedMore
            ));
            assert!(
                matches!(
                    parser.parse(input, &mut state).unwrap(),
                    ParsingStep::Complete(ParsedRecord {
                        consumed,
                        layout: RecordLayout { header_end: 2, sequence_start: 4 }
                    }) if consumed == first.len()
                ),
                "split at byte {split}"
            );
        }
    }

    #[test]
    fn invalid_crlf_header_reports_the_same_text_and_offset_on_retry() {
        let parser = FastaParser;
        let input = b"bad header\r\n>next\n";
        for split in 0..=b"bad header\r".len() {
            let mut state = ReadingState::default();
            state.consume(2).unwrap();
            assert!(matches!(
                parser.parse(&input[..split], &mut state).unwrap(),
                ParsingStep::NeedMore
            ));
            for _ in 0..2 {
                let Err(error) = parser.parse(input, &mut state) else {
                    panic!("expected an invalid header at split {split}");
                };
                assert_eq!(error.text(), "bad header");
                assert_eq!(error.offset(), 2);
                assert_eq!((state.scanned, state.offset), (split, 2));
                assert_eq!(state.record.header_end, 0);
                assert_eq!(state.record.sequence_start, 0);
            }
        }
    }

    #[test]
    fn offset_overflow_preserves_the_pending_record_for_retry() {
        let mut state = ReadingState {
            offset: u64::MAX - 3,
            ..ReadingState::default()
        };
        state.consume(3).unwrap();
        assert_eq!(state.offset(), u64::MAX);

        let parser = FastaParser;
        assert!(matches!(
            parser.parse(b">a\n", &mut state).unwrap(),
            ParsingStep::NeedMore
        ));
        for _ in 0..2 {
            let ParsingStep::Complete(ParsedRecord {
                consumed,
                layout:
                    RecordLayout {
                        header_end: 2,
                        sequence_start: 3,
                    },
            }) = parser.parse_eof(b">a\n", &state).unwrap()
            else {
                panic!("expected a complete record at EOF");
            };
            assert!(matches!(
                state.consume(consumed),
                Err(FastaReadError::OffsetOverflow)
            ));
            assert_eq!((state.offset(), state.scanned), (u64::MAX, 3));
        }
    }

    #[test]
    fn one_parser_resumes_a_header_and_a_sequence_independently() {
        let parser = FastaParser;
        let mut header = ReadingState::default();
        let mut seq = ReadingState::default();
        assert!(matches!(
            parser.parse(b">a\r", &mut header).unwrap(),
            ParsingStep::NeedMore
        ));
        assert!(matches!(
            parser.parse(b">b\nA>", &mut seq).unwrap(),
            ParsingStep::NeedMore
        ));
        assert!(matches!(
            parser.parse_eof(b">a\r", &header).unwrap(),
            ParsingStep::Complete(ParsedRecord {
                consumed: 3,
                layout: RecordLayout {
                    header_end: 3,
                    sequence_start: 3
                },
            })
        ));
        assert!(matches!(
            parser.parse(b">b\nA>\n>c", &mut seq).unwrap(),
            ParsingStep::Complete(ParsedRecord {
                consumed: 6,
                layout: RecordLayout {
                    header_end: 2,
                    sequence_start: 3
                },
            })
        ));
    }
}
