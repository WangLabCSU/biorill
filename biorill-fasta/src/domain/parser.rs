use memchr::memchr;
use stringbytes::AsBytes;

use super::vo::{FastaEntry, RecordLayout};
use crate::error::{FastaParseError, FastaReadError};

pub(crate) struct FastaParser;

/// Tracks the input offset and scan progress across buffer refills for the current record.
#[derive(Default)]
pub(crate) struct ReadingState {
    // Index of the first unscanned byte in the reader's buffer (`0 <= scanned <= buf.len()`).
    scanned: usize,
    // Zero-based byte offset in the input stream where the current buffered data begins.
    offset: u64,
    record: RecordState,
}

impl ReadingState {
    #[inline]
    pub(crate) fn offset(&self) -> u64 {
        self.offset
    }

    /// Advances the input offset by `len` bytes and resets scan state for the next record or line.
    #[inline(always)]
    pub(crate) fn consume(&mut self, len: usize) -> Result<(), FastaReadError> {
        self.offset = self
            .offset
            .checked_add(len as u64)
            .ok_or(FastaReadError::OffsetOverflow)?;
        if self.scanned != 0 {
            self.scanned = 0;
            self.record = RecordState::default();
        }
        debug_assert_eq!(self.record.header_end, 0);
        debug_assert_eq!(self.record.sequence_start, 0);
        Ok(())
    }
}

// Byte offsets of the current record's header line once its '\n' has been found.
// For example, in `b">r\r\nAC"`, `header_end == 2` and `sequence_start == 4`
// (the line ending occupies `header_end..sequence_start`).
#[derive(Default)]
struct RecordState {
    header_end: usize,
    // 0 until the header's '\n' is found; afterward >= 2 because even `b">\n"` has '\n' at index 1.
    sequence_start: usize,
}

pub(crate) enum ParsingStep {
    NeedMore,
    Skip(usize),
    Eof,
    Complete(ParsedRecord),
}

// A record located by `FastaParser` before the reader wraps it in the chosen buffer type.
// Keeps the total byte length of the record (`consumed`) paired with its `RecordLayout`.
pub(crate) struct ParsedRecord {
    consumed: usize,
    layout: RecordLayout,
}

impl FastaParser {
    // Scans `buf` from `state.scanned` for a complete record, skipping leading blank lines.
    // When `NeedMore` is returned, the caller must keep the pending bytes in `buf` and append
    // new input at the end before calling `parse` again.
    #[inline(always)]
    pub(crate) fn parse(
        &self,
        buf: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastaParseError> {
        debug_assert!(state.scanned <= buf.len(), "pending buffer was shortened");

        // Fast path: `scanned == 0` implies no refill happened for this record yet,
        // so `record` is also zeroed and we can scan directly from index 0.
        let lf = if state.scanned == 0 {
            debug_assert_eq!(state.record.header_end, 0);
            debug_assert_eq!(state.record.sequence_start, 0);
            let Some(lf) = memchr(b'\n', buf) else {
                state.scanned = buf.len();
                return Ok(ParsingStep::NeedMore);
            };
            lf
        } else {
            if state.record.sequence_start != 0 {
                return Ok(self.parse_sequence(buf, state));
            }
            debug_assert_eq!(state.record.header_end, 0);
            // SAFETY: `state.scanned <= buf.len()` (starts at 0 and the reader keeps the pending
            // bytes across refills and retryable read errors, asserted above).
            let tail = unsafe { buf.get_unchecked(state.scanned..) };
            let Some(pos) = memchr(b'\n', tail) else {
                state.scanned = buf.len();
                return Ok(ParsingStep::NeedMore);
            };
            state.scanned + pos
        };

        // Strip a preceding '\r' for CRLF line endings so `header_end..sequence_start`
        // covers the full terminator (1 byte for `\n`, 2 bytes for `\r\n`).
        // SAFETY: memchr found b'\n' at `pos` in `buf[state.scanned..]`, so `lf < buf.len()`;
        // checking `lf > 0` guarantees `lf - 1 < buf.len()`.
        let header_end = if lf > 0 && unsafe { *buf.get_unchecked(lf - 1) } == b'\r' {
            lf - 1
        } else {
            lf
        };
        let sequence_start = lf + 1;

        // Before the first record, skip whitespace-only blank lines; any other line
        // that does not start with '>' is a parse error.
        // SAFETY: `lf < buf.len()`, so `buf.len() >= 1` and index 0 is in bounds.
        if unsafe { *buf.get_unchecked(0) } != b'>' {
            // SAFETY: `header_end <= lf < buf.len()`, so `..header_end` is in bounds.
            let header = unsafe { buf.get_unchecked(..header_end) };
            if header.iter().all(u8::is_ascii_whitespace) {
                return Ok(ParsingStep::Skip(sequence_start));
            }
            return Err(FastaParseError::new(
                state.offset,
                String::from_utf8_lossy(header).into_owned(),
            ));
        }

        // Fast path: scan directly from `sequence_start` without touching `state.record`
        // unless the record spans a refill.
        if let Some(consumed) = find_next_record_start(buf, sequence_start) {
            return Ok(ParsingStep::Complete(ParsedRecord {
                consumed,
                layout: RecordLayout {
                    header_end,
                    sequence_start,
                },
            }));
        }

        // Sequence continues past `buf`: save header bounds so refills resume scanning the body.
        state.record = RecordState {
            header_end,
            sequence_start,
        };
        state.scanned = buf.len();
        Ok(ParsingStep::NeedMore)
    }

    fn parse_sequence(&self, buf: &[u8], state: &mut ReadingState) -> ParsingStep {
        if let Some(consumed) = find_next_record_start(buf, state.scanned) {
            return ParsingStep::Complete(ParsedRecord {
                consumed,
                layout: RecordLayout {
                    header_end: state.record.header_end,
                    sequence_start: state.record.sequence_start,
                },
            });
        }
        // No `\n>` in the buffered sequence yet; resume after the current bytes on refill.
        state.scanned = buf.len();
        ParsingStep::NeedMore
    }

    /// Finishes parsing the remaining buffered bytes after the underlying reader hits EOF.
    #[cold]
    #[inline(never)]
    pub(crate) fn parse_eof(
        &self,
        buf: &[u8],
        state: &ReadingState,
    ) -> Result<ParsingStep, FastaParseError> {
        // Called only after `parse` returned `NeedMore` and a refill returned 0 bytes, so `buf`
        // contains no `\n>` boundary to a later record.
        let (header_end, sequence_start) = if state.record.sequence_start == 0 {
            // Still in the header phase (`sequence_start == 0`): EOF arrived before any '\n'.
            // SAFETY: `!buf.is_empty()` guarantees `0 < buf.len()`.
            if buf.is_empty() || unsafe { *buf.get_unchecked(0) } != b'>' {
                // Both an empty buffer (`all` is true on empty slices) and a trailing
                // whitespace-only line at EOF return `Eof` without consuming those bytes,
                // so any data appended to the stream later can still be read cleanly.
                if buf.iter().all(u8::is_ascii_whitespace) {
                    return Ok(ParsingStep::Eof);
                }
                // Non-whitespace bytes at EOF that do not start with '>' are an invalid header.
                return Err(FastaParseError::new(
                    state.offset,
                    String::from_utf8_lossy(buf).into_owned(),
                ));
            }
            // Valid unterminated header at EOF (e.g. `b">last"` or `b">last\r"`):
            // the sequence body is empty (`sequence_start == buf.len()`). A bare trailing '\r'
            // is kept in the header because there is no '\n' to form CRLF (`check_format` flags it).
            (buf.len(), buf.len())
        } else {
            // Header was already parsed (`sequence_start != 0`); every remaining byte in `buf`
            // belongs to this final record's sequence body.
            (state.record.header_end, state.record.sequence_start)
        };
        // Earlier `parse` calls already stopped at any `\n>`, so all `buf.len()` bytes belong
        // to this single final record.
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

    /// Wraps `buf` in a [`FastaEntry`] using the byte offsets found by the parser.
    ///
    /// # Safety
    /// `buf.as_bytes()` must equal the exact `0..self.len()` byte prefix from which
    /// this `ParsedRecord` was parsed.
    #[inline]
    pub(crate) unsafe fn into_entry<T: AsBytes>(self, buf: T) -> FastaEntry<T> {
        // SAFETY: `FastaParser` confirmed `buf[0] == b'>'` and
        // `1 <= layout.header_end <= layout.sequence_start <= self.len()`,
        // and the caller guarantees `buf.as_bytes()` holds those exact `self.len()` bytes.
        unsafe { FastaEntry::from_parsed(buf, self.layout) }
    }
}

// Finds the byte offset of the next `'>'` that begins a line (`buf[gt - 1] == b'\n'`)
// starting at `cursor >= 2`. Because `'>'` almost never appears inside sequence data,
// single-byte `memchr(b'>')` hits the next record boundary on the first match.
#[inline(always)]
fn find_next_record_start(buf: &[u8], cursor: usize) -> Option<usize> {
    debug_assert!(cursor >= 2 && cursor <= buf.len());
    // SAFETY: `cursor <= buf.len()`, so `cursor..` is in bounds.
    let pos = memchr(b'>', unsafe { buf.get_unchecked(cursor..) })?;
    let gt = cursor + pos;
    // SAFETY: `cursor >= 2` and `memchr` returns `pos < buf.len() - cursor`,
    // so `2 <= gt < buf.len()` and `gt - 1` is in bounds.
    if unsafe { *buf.get_unchecked(gt - 1) } == b'\n' {
        return Some(gt);
    }
    find_next_record_start_cold(buf, gt + 1)
}

#[cold]
#[inline(never)]
fn find_next_record_start_cold(buf: &[u8], mut cursor: usize) -> Option<usize> {
    loop {
        // SAFETY: `cursor` starts at `gt + 1 <= buf.len()` and only advances to
        // `gt + 1` after finding `gt < buf.len()`, so `cursor <= buf.len()`.
        let tail = unsafe { buf.get_unchecked(cursor..) };
        let pos = memchr(b'>', tail)?;
        let gt = cursor + pos;
        // SAFETY: `cursor >= 3` and `gt < buf.len()`, so `gt - 1` is in bounds.
        if unsafe { *buf.get_unchecked(gt - 1) } == b'\n' {
            return Some(gt);
        }
        cursor = gt + 1;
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
