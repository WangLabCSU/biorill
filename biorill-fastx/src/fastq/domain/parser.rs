use std::ops::Range;

use memchr::memchr;
use stringbytes::StringBytes;

use super::vo::{FastqRecord, RecordLayout};
use crate::error::{FastqParseError, FastqParseErrorKind, FastqReadError};
use crate::utils::check::check_equal_seq_and_qual;

/// Locate and validate FASTQ records in buffered input.
// The parser owns no input or progress. The reader supplies ReadingState and
// keeps the bytes referred to by its ranges. Parsing only inspects those bytes;
// ParsingStep tells the reader what it can consume or must retain next.
// Keep state with the same pending record and retain all its bytes between
// calls. An error leaves the record in place so the same input can be retried.
#[derive(Default)]
pub(crate) struct FastqParser;

/// Progress saved by the reader between chunks and calls.
pub(crate) struct ReadingState {
    // Which lines are complete. Advancing this stage does not move their ranges.
    state: RecordState,
    // Only ranges for completed lines may be read. Later ranges can still
    // describe a previous record; overwrite each when its line completes.
    ranges: RecordRanges,
    // Beginning of the pending line, relative to the current record's bytes.
    // Complete and Skip leave it at zero for the next record or blank line.
    line_start: usize,
    // End of the input already searched for LF. NeedMore saves input.len()
    // here, so short reads do not repeatedly scan a long unfinished line.
    scanned: usize,
    // Absolute byte offset of the first byte in the retained record.
    offset: u64,
}

impl ReadingState {
    pub(crate) fn new() -> Self {
        Self {
            state: RecordState::Empty,
            ranges: RecordRanges {
                header: 0..0,
                seq: 0..0,
                sep: 0..0,
            },
            line_start: 0,
            scanned: 0,
            offset: 0,
        }
    }

    #[inline]
    pub(crate) fn offset(&self) -> u64 {
        self.offset
    }

    #[inline]
    fn offset_at(&self, position: usize) -> Result<u64, FastqReadError> {
        self.offset
            .checked_add(position as u64)
            .ok_or(FastqReadError::OffsetOverflow)
    }
}

/// The last completed record line.
// Each variant names the LAST completed line, not the line being scanned:
//
// State       Next line       Check when that line is complete
// ----------  --------------  -----------------------------------------------
// Empty       Header          Starts with '@', unless the whole line is blank
// Header      Sequence        No character check; remember its byte range
// Sequence    Separator       Starts with '+'
// Separator   Quality         Same byte length as the saved sequence
//
// Quality completes the record immediately, so there is no Quality variant.
#[derive(Clone, Debug, PartialEq, Eq)]
enum RecordState {
    Empty,
    Header,
    Sequence,
    Separator,
}

// Completed line contents in the retained input, excluding CRLF or LF.
// Header and separator include '@' and '+' for diagnostics. Only the field
// ranges returned in Complete remove those markers. RecordState determines
// which ranges belong to the current record; Empty makes none accessible.
#[derive(Clone, Debug, PartialEq, Eq)]
struct RecordRanges {
    header: Range<usize>,
    seq: Range<usize>,
    sep: Range<usize>,
}

/// The reader's next action after one parser call.
// These steps do not invoke another parser. The reader consumes bytes or
// refills first, then calls parse again, or parse_eof when the source ends.
pub(crate) enum ParsingStep {
    /// Discard this complete whitespace-only line and continue reading.
    // The next nonempty input starts a fresh record. If the source
    // instead ends, the reader returns None at the offset following the skipped line.
    Skip { consumed: usize },
    /// Retain this input and append more bytes before resuming the record.
    // A successful refill resumes parsing; EOF calls parse_eof
    // with the same retained bytes. An input error returns from the reader.
    NeedMore,
    /// Return this complete record after extracting its buffer.
    // Its byte count includes the whole record, including previous fills.
    // The next read starts a fresh record, without rescanning these bytes.
    Complete(ParsedRecord),
    /// Return None at EOF and retain any unfinished whitespace-only line.
    // Only parse_eof produces this step. Resumed input may finish that line;
    // a complete final record instead produces Complete before returning EOF.
    Eof,
}

// Only the parser creates this result. It keeps the validated field ranges
// together with the extent of their complete record; the reader only needs
// that extent to choose borrowed, copied, or split storage.
pub(crate) struct ParsedRecord {
    layout: RecordLayout,
    consumed: usize,
}

impl FastqParser {
    /// Create a parser that can be used with independent input states.
    pub(crate) fn new() -> Self {
        Self
    }

    // Select the fresh or resumed path from the saved parsing progress. The
    // caller retains the pending record and appends input between calls.
    #[inline(always)]
    pub(crate) fn parse(
        &self,
        input: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastqReadError> {
        if state.scanned == 0 {
            self.parse_chunk(input, state)
        } else {
            self.parse_pending(input, state)
        }
    }

    // Start a fresh record and locate its four lines directly in one buffer.
    // parse selects this path only when no earlier input is pending.
    // Local ranges become output without being saved to ReadingState first.
    //
    // If a line is incomplete, retain all bytes and save both its beginning
    // (line_start) and the end already searched (scanned). For b"@r\nAC", these
    // are 3 and 5: parse_pending will include "AC" in the eventual sequence
    // but search only newly appended bytes for its LF.
    //
    // Commit progress only on successful returns. All-buffered errors leave
    // state untouched, including ranges left by a previous completed record.
    // A missing LF requests more input; only parse_eof interprets EOF tails.
    #[inline(always)]
    fn parse_chunk(
        &self,
        chunk: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastqReadError> {
        debug_assert!(matches!(state.state, RecordState::Empty));
        debug_assert_eq!(state.line_start, 0);

        let mut scanned = 0;
        let Some(header_range) = self.scan_chunk_line(chunk, &mut scanned) else {
            state.scanned = chunk.len();
            return Ok(ParsingStep::NeedMore);
        };
        let header_end = header_range.end;
        // SAFETY: LF bounds this range; trimming CR cannot cross its start.
        let header = unsafe { chunk.get_unchecked(header_range.clone()) };
        // Check the normal marker first. Only other headers need the scan
        // that distinguishes blank lines from an invalid record header.
        // SAFETY: finding LF guarantees that chunk has a first byte. An '@'
        // there also proves the header is nonempty, even after trimming CRLF.
        if unsafe { *chunk.get_unchecked(0) } != b'@' {
            if header.iter().all(u8::is_ascii_whitespace) {
                state.offset = state.offset_at(scanned)?;
                return Ok(ParsingStep::Skip { consumed: scanned });
            }
            return Err(FastqParseError::new(
                FastqParseErrorKind::InvalidHeader,
                state.offset,
                display_header(header),
            )
            .into());
        }

        // Empty sequence lines are data. A missing LF means the line needs
        // more input, even when the current tail could form a valid field.
        let Some(seq_range) = self.scan_chunk_line(chunk, &mut scanned) else {
            state.ranges.header = header_range;
            self.save_chunk(state, RecordState::Header, scanned, chunk.len());
            return Ok(ParsingStep::NeedMore);
        };

        // Most FASTQ records use a bare '+' separator. Recognize its whole
        // line directly, retaining the general search for separator contents.
        // SAFETY: scanned is just past the sequence's LF in this same chunk.
        let separator_tail = unsafe { chunk.get_unchecked(scanned..) };
        let sep_range = if separator_tail.starts_with(b"+\n") {
            let range = scanned..scanned + 1;
            scanned += 2;
            range
        } else if separator_tail.starts_with(b"+\r\n") {
            let range = scanned..scanned + 1;
            scanned += 3;
            range
        } else {
            let Some(range) = self.scan_chunk_line(chunk, &mut scanned) else {
                state.ranges.header = header_range;
                state.ranges.seq = seq_range;
                self.save_chunk(state, RecordState::Sequence, scanned, chunk.len());
                return Ok(ParsingStep::NeedMore);
            };
            // The two bare-separator cases above already checked '+'. Only
            // this general case needs marker validation before reading quality.
            // SAFETY: scan_chunk_line found this range in the unchanged chunk.
            let sep = unsafe { chunk.get_unchecked(range.clone()) };
            // SAFETY: short-circuiting excludes an empty separator before byte zero.
            if sep.is_empty() || unsafe { *sep.get_unchecked(0) } != b'+' {
                return Err(FastqParseError::new(
                    FastqParseErrorKind::InvalidSeparator,
                    state.offset_at(range.start)?,
                    // SAFETY: seq_range was located in this same chunk.
                    unsafe { display_separator(header, chunk.get_unchecked(seq_range), sep) },
                )
                .into());
            }
            range
        };

        let Some(qual_range) = self.scan_chunk_line(chunk, &mut scanned) else {
            state.ranges = RecordRanges {
                header: header_range,
                seq: seq_range,
                sep: sep_range,
            };
            self.save_chunk(state, RecordState::Separator, scanned, chunk.len());
            return Ok(ParsingStep::NeedMore);
        };
        // Both ranges are ordered and exclude CRLF or LF. Their lengths are
        // byte lengths regardless of the line ending used by each field.
        let sequence_len = seq_range.end - seq_range.start;
        let quality_len = qual_range.end - qual_range.start;
        if let Err(error) = check_equal_seq_and_qual(sequence_len, quality_len) {
            return Err(FastqParseError::new(
                error.into(),
                state.offset_at(qual_range.start)?,
                // SAFETY: sequence and quality ranges came from scan_chunk_line;
                // the separator was either scanned or matched in this same chunk.
                unsafe {
                    display_quality(
                        header,
                        chunk.get_unchecked(seq_range),
                        chunk.get_unchecked(sep_range),
                        chunk.get_unchecked(qual_range),
                    )
                },
            )
            .into());
        }

        let sep = sep_range.start + 1..sep_range.end;
        // All four lines are accepted together. No partial ranges were saved,
        // so Empty and line_start = 0 already describe the next record's entry state.
        state.offset = state.offset_at(scanned)?;
        Ok(ParsingStep::Complete(ParsedRecord {
            layout: RecordLayout {
                header: 1..header_end,
                seq: seq_range,
                sep,
                qual: qual_range,
            },
            consumed: scanned,
        }))
    }

    // Ranges for completed lines have already been stored. Retain the record's
    // absolute starting offset until it is consumed.
    #[inline(always)]
    fn save_chunk(
        &self,
        state: &mut ReadingState,
        stage: RecordState,
        line_start: usize,
        scanned: usize,
    ) {
        state.state = stage;
        state.line_start = line_start;
        state.scanned = scanned;
    }

    // Locate one LF-terminated line. The returned range excludes CRLF or LF;
    // scanned advances past the complete ending. Leave it unchanged when the
    // chunk ends partway through a line, so it identifies the tail to retain.
    #[inline(always)]
    fn scan_chunk_line(&self, chunk: &[u8], scanned: &mut usize) -> Option<Range<usize>> {
        debug_assert!(*scanned <= chunk.len());
        let line_start = *scanned;
        // SAFETY: scanned starts at zero. Each successful call advances it
        // just past an LF in this same chunk, so it cannot exceed chunk.len().
        // The slice remains unchanged between calls.
        let buf = unsafe { chunk.get_unchecked(line_start..) };
        let pos = memchr(b'\n', buf)?;
        let mut line_end = line_start + pos;
        *scanned = line_end + 1;
        // For an empty line after another LF, the preceding byte is that LF,
        // so it cannot be mistaken for CR. Only an LF at chunk[0] has no
        // preceding byte.
        // SAFETY: line_end is the LF index in chunk. The check for zero
        // excludes the only LF with no preceding byte.
        if line_end > 0 && unsafe { *chunk.get_unchecked(line_end - 1) } == b'\r' {
            line_end -= 1;
        }
        Some(line_start..line_end)
    }

    // Resume the first unfinished record after appending input. state.line_start
    // marks the pending line's beginning; state.scanned is the end searched on
    // the last call, excluding the byte at that position.
    // Earlier bytes cannot contain an LF for this line, even after a short read.
    // Keep both parsing paths visible to the optimizer so it can pass completed
    // field ranges to the record without materializing a shared result slot.
    #[inline(always)]
    fn parse_pending(
        &self,
        input: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastqReadError> {
        // SAFETY: NeedMore saved scanned at the previous input's end. The
        // reader retained those bytes and appended without changing offsets.
        let buffer = unsafe { input.get_unchecked(state.scanned..) };
        let Some(first_lf) = memchr(b'\n', buffer) else {
            state.scanned = input.len();
            return Ok(ParsingStep::NeedMore);
        };
        // The local cursor points at the current LF; consumed below includes
        // that LF. On NeedMore, state.scanned instead saves input.len(), the
        // exclusive end of all bytes searched so far.
        let mut scanned = state.scanned + first_lf;
        let mut line_start = state.line_start;
        let mut stage = state.state.clone();
        let mut ranges = state.ranges.clone();

        // Keep progress local until a successful return. An invalid line must
        // leave every saved coordinate unchanged for retry.
        loop {
            let mut line_end = scanned;
            // SAFETY: scanned identifies an LF found in input. The first
            // condition excludes an empty line before examining its last byte.
            if line_end > line_start && unsafe { *input.get_unchecked(line_end - 1) } == b'\r' {
                line_end -= 1;
            }
            let range = line_start..line_end;
            // SAFETY: line_start is at or before this line's LF, and trimming
            // CR cannot cross line_start. Both bounds refer to the same input.
            let line = unsafe { input.get_unchecked(range.clone()) };
            let consumed = scanned + 1;
            stage = match stage {
                RecordState::Empty => {
                    if line.first() != Some(&b'@') {
                        if line.iter().all(u8::is_ascii_whitespace) {
                            state.offset = state.offset_at(consumed)?;
                            state.line_start = 0;
                            state.scanned = 0;
                            return Ok(ParsingStep::Skip { consumed });
                        }
                        return Err(FastqParseError::new(
                            FastqParseErrorKind::InvalidHeader,
                            state.offset_at(line_start)?,
                            display_header(line),
                        )
                        .into());
                    }
                    ranges.header = range;
                    RecordState::Header
                }
                RecordState::Header => {
                    ranges.seq = range;
                    RecordState::Sequence
                }
                RecordState::Sequence => {
                    if line.first() != Some(&b'+') {
                        return Err(FastqParseError::new(
                            FastqParseErrorKind::InvalidSeparator,
                            state.offset_at(line_start)?,
                            // SAFETY: the completed header and sequence precede
                            // this separator and were retained in the same input.
                            unsafe {
                                display_separator(
                                    input.get_unchecked(ranges.header.clone()),
                                    input.get_unchecked(ranges.seq.clone()),
                                    line,
                                )
                            },
                        )
                        .into());
                    }
                    ranges.sep = range;
                    RecordState::Separator
                }
                RecordState::Separator => {
                    let RecordRanges { header, seq, sep } = &ranges;
                    if let Err(error) = check_equal_seq_and_qual(seq.len(), range.len()) {
                        return Err(FastqParseError::new(
                            error.into(),
                            state.offset_at(line_start)?,
                            // SAFETY: the saved ranges describe completed lines
                            // before this quality line in the same input.
                            unsafe {
                                display_quality(
                                    input.get_unchecked(header.clone()),
                                    input.get_unchecked(seq.clone()),
                                    input.get_unchecked(sep.clone()),
                                    line,
                                )
                            },
                        )
                        .into());
                    }
                    let record = ParsedRecord {
                        layout: RecordLayout {
                            header: header.start + 1..header.end,
                            seq: seq.clone(),
                            sep: sep.start + 1..sep.end,
                            qual: range,
                        },
                        consumed,
                    };
                    state.offset = state.offset_at(consumed)?;
                    state.state = RecordState::Empty;
                    state.line_start = 0;
                    state.scanned = 0;
                    return Ok(ParsingStep::Complete(record));
                }
            };
            line_start = consumed;
            // SAFETY: line_start is consumed, just past an LF inside input.
            let tail = unsafe { input.get_unchecked(line_start..) };
            let Some(pos) = memchr(b'\n', tail) else {
                state.state = stage;
                state.ranges = ranges;
                state.line_start = line_start;
                state.scanned = input.len();
                return Ok(ParsingStep::NeedMore);
            };
            scanned = line_start + pos;
        }
    }

    // The source returned zero bytes with a nonempty read destination. Earlier
    // calls processed every LF; input still contains the whole pending record.
    // Only a nonempty final quality can complete it without another LF.
    #[cold]
    #[inline(never)]
    pub(crate) fn parse_eof(
        &self,
        input: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastqReadError> {
        // Error returns leave the entire entry state unchanged for retry.
        // A final quality line may complete the record without a terminating LF.
        let range = state.line_start..input.len();
        // SAFETY: NeedMore retained input and saved line_start no later than
        // its end. Repeated EOF calls keep the same bytes and saved position.
        let line = unsafe { input.get_unchecked(range.clone()) };

        match state.state {
            RecordState::Empty => {
                if line.iter().all(u8::is_ascii_whitespace) {
                    // Keep the unfinished line for a later refill.
                    return Ok(ParsingStep::Eof);
                }
                // SAFETY: the empty tail returned Eof above, so byte zero exists.
                if unsafe { *line.get_unchecked(0) } != b'@' {
                    return Err(FastqParseError::new(
                        FastqParseErrorKind::InvalidHeader,
                        state.offset,
                        display_header(line),
                    )
                    .into());
                }
                Err(missing_sequence(line, state.offset_at(input.len())?).into())
            }
            RecordState::Header => {
                // Report the partial sequence in the diagnostic without
                // accepting it or advancing the saved record state.
                // SAFETY: this completed header was saved before NeedMore,
                // which retained all bytes addressed by its range in input.
                let header = unsafe { input.get_unchecked(state.ranges.header.clone()) };
                if line.is_empty() {
                    Err(missing_sequence(header, state.offset_at(input.len())?).into())
                } else {
                    Err(missing_separator(header, line, state.offset_at(input.len())?).into())
                }
            }
            RecordState::Sequence => {
                // A nonempty tail is the separator text. Keep it in the error
                // for the missing quality line, even if its marker is invalid.
                // SAFETY: both lines completed before NeedMore retained them;
                // their saved ranges remain within the same input bytes.
                let header = unsafe { input.get_unchecked(state.ranges.header.clone()) };
                // SAFETY: NeedMore also retained the complete sequence at its saved range.
                let seq = unsafe { input.get_unchecked(state.ranges.seq.clone()) };
                if line.is_empty() {
                    Err(missing_separator(header, seq, state.offset_at(input.len())?).into())
                } else {
                    Err(missing_quality(header, seq, line, state.offset_at(input.len())?).into())
                }
            }
            RecordState::Separator => {
                let RecordRanges { header, seq, sep } = &state.ranges;
                // EOF cannot supply an empty quality line. A nonempty quality
                // tail is field data, including any trailing bare CR.
                if line.is_empty() {
                    // SAFETY: these completed lines were retained together
                    // after NeedMore; all three ranges address input.
                    return Err(unsafe {
                        missing_quality(
                            input.get_unchecked(header.clone()),
                            input.get_unchecked(seq.clone()),
                            input.get_unchecked(sep.clone()),
                            state.offset_at(input.len())?,
                        )
                    }
                    .into());
                }
                if let Err(error) = check_equal_seq_and_qual(seq.len(), line.len()) {
                    return Err(FastqParseError::new(
                        error.into(),
                        state.offset_at(range.start)?,
                        // SAFETY: these ordered ranges were saved when their
                        // lines completed. NeedMore retained all their bytes,
                        // and EOF supplies them together in input.
                        unsafe {
                            display_quality(
                                input.get_unchecked(header.clone()),
                                input.get_unchecked(seq.clone()),
                                input.get_unchecked(sep.clone()),
                                line,
                            )
                        },
                    )
                    .into());
                }
                // A valid final quality line completes the record without LF.
                state.offset = state.offset_at(input.len())?;
                let record = ParsedRecord {
                    layout: RecordLayout {
                        header: header.start + 1..header.end,
                        seq: seq.clone(),
                        sep: sep.start + 1..sep.end,
                        qual: range,
                    },
                    consumed: input.len(),
                };
                state.state = RecordState::Empty;
                state.line_start = 0;
                state.scanned = 0;
                // Include every byte of this final record. The reader must
                // return it without requesting input again in the same call.
                Ok(ParsingStep::Complete(record))
            }
        }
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
    pub(crate) unsafe fn into_record<T: StringBytes>(self, buf: T) -> FastqRecord<T> {
        // SAFETY: this result is created only after checking all record lines
        // and their lengths. Its ranges exclude framing and line endings. The
        // caller supplies exactly the same bytes in the chosen storage.
        unsafe { FastqRecord::from_parsed(buf, self.layout) }
    }
}

#[cold]
fn missing_sequence(header: &[u8], offset: u64) -> FastqParseError {
    FastqParseError::new(
        FastqParseErrorKind::MissingSequence,
        offset,
        display_header(header),
    )
}

#[cold]
fn missing_separator(header: &[u8], seq: &[u8], offset: u64) -> FastqParseError {
    FastqParseError::new(
        FastqParseErrorKind::MissingSeparator,
        offset,
        display_sequence(header, seq),
    )
}

#[cold]
fn missing_quality(header: &[u8], seq: &[u8], sep: &[u8], offset: u64) -> FastqParseError {
    FastqParseError::new(
        FastqParseErrorKind::MissingQuality,
        offset,
        display_separator(header, seq, sep),
    )
}

// The reader retains the whole record across refills. Each argument is a
// contiguous slice, including an unterminated final line in an EOF diagnostic.
#[cold]
fn display_header(header: &[u8]) -> String {
    String::from_utf8_lossy(header).into_owned()
}

#[cold]
fn display_sequence(header: &[u8], seq: &[u8]) -> String {
    format!(
        "{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(seq),
    )
}

#[cold]
fn display_separator(header: &[u8], seq: &[u8], sep: &[u8]) -> String {
    format!(
        "{}\n{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(seq),
        String::from_utf8_lossy(sep),
    )
}

#[cold]
fn display_quality(header: &[u8], seq: &[u8], sep: &[u8], qual: &[u8]) -> String {
    format!(
        "{}\n{}\n{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(seq),
        String::from_utf8_lossy(sep),
        String::from_utf8_lossy(qual),
    )
}

#[cfg(test)]
mod tests {
    use super::{
        FastqParseErrorKind, FastqParser, ParsedRecord, ParsingStep, ReadingState, RecordState,
    };
    use crate::error::{FastqReadError, FormatError};
    use crate::fastq::RecordLayout;

    #[test]
    fn rejected_lines_report_their_start_with_or_without_lf() {
        let mismatch = FastqParseErrorKind::Format(FormatError::LengthMismatch {
            sequence_len: 2,
            quality_len: 1,
        });
        for (input, kind, offset) in [
            (b"read\n".as_slice(), &FastqParseErrorKind::InvalidHeader, 0),
            (b"read", &FastqParseErrorKind::InvalidHeader, 0),
            (b"@r\nAC\n+\n1\n", &mismatch, 8),
            (b"@r\nAC\n+\n1", &mismatch, 8),
        ] {
            let parser = FastqParser::new();
            let mut state = ReadingState::new();
            let result = match parser.parse(input, &mut state) {
                Ok(ParsingStep::NeedMore) => parser.parse_eof(input, &mut state),
                result => result,
            };
            let Err(FastqReadError::Parse { source }) = result else {
                panic!("expected a parse error");
            };
            assert_eq!(source.kind(), kind);
            assert_eq!(source.offset(), offset);
            assert_eq!(state.offset(), 0);
        }
    }

    #[test]
    fn partial_line_keeps_its_start_and_advances_the_scan_cursor() {
        let parser = FastqParser::new();
        let input = b"@r\r\nACGT\r\n+\r\n1234\n";
        let mut state = ReadingState::new();
        assert!(matches!(
            parser.parse_chunk(&input[..6], &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        assert_eq!(state.ranges.header, 0..2);
        for end in 6..=9 {
            assert!(matches!(
                parser.parse_pending(&input[..end], &mut state),
                Ok(ParsingStep::NeedMore)
            ));
            assert_eq!(state.offset, 0);
            assert_eq!(state.state, RecordState::Header);
            assert_eq!(state.line_start, 4);
            assert_eq!(state.scanned, end);
        }
        let Ok(ParsingStep::Complete(parsed)) = parser.parse_pending(input, &mut state) else {
            panic!("the appended lines must complete the record");
        };
        assert_eq!(parsed.layout.seq, 4..8);
        assert_eq!(parsed.layout.qual, 13..17);
        assert_eq!(parsed.consumed, input.len());
        assert_eq!(
            (state.line_start, state.scanned, state.offset),
            (0, 0, input.len() as u64)
        );
    }

    #[test]
    fn eof_reports_truncation_without_advancing_record_state() {
        use FastqParseErrorKind::{MissingQuality, MissingSeparator, MissingSequence};

        let parser = FastqParser::new();
        for (input, kind, pending, expected) in [
            (b"@r".as_slice(), MissingSequence, 0, "@r"),
            (b"@r\n", MissingSequence, 3, "@r"),
            (b"@r\nAC", MissingSeparator, 3, "@r\nAC"),
            (b"@r\nAC\n", MissingSeparator, 6, "@r\nAC"),
            (b"@r\nAC\n+", MissingQuality, 6, "@r\nAC\n+"),
            (b"@r\nAC\n-", MissingQuality, 6, "@r\nAC\n-"),
            (b"@r\n\n+\n", MissingQuality, 6, "@r\n\n+"),
        ] {
            let mut state = ReadingState::new();
            assert!(matches!(
                parser.parse_chunk(input, &mut state),
                Ok(ParsingStep::NeedMore)
            ));
            let saved_stage = state.state.clone();
            let saved_ranges = state.ranges.clone();
            for _ in 0..2 {
                let Err(FastqReadError::Parse { source: error }) =
                    parser.parse_eof(input, &mut state)
                else {
                    panic!("EOF must report the incomplete record");
                };
                assert_eq!(error.kind(), &kind);
                assert_eq!(error.record(), expected);
                assert_eq!(error.offset(), input.len() as u64);
                assert_eq!(
                    (state.offset, state.line_start, state.scanned),
                    (0, pending, input.len())
                );
                assert_eq!(state.state, saved_stage);
                assert_eq!(state.ranges, saved_ranges);
            }
        }
    }

    #[test]
    fn parse_stops_at_the_first_record() {
        let first = b"@r note\nA\xff\n+r\n12\n";
        let second = b"@next\nT\n+\n3\n";
        let input = [first.as_slice(), second].concat();
        let parser = FastqParser::new();
        let mut state = ReadingState::new();
        let Ok(ParsingStep::Complete(record)) = parser.parse(&input, &mut state) else {
            panic!("expected the first complete record");
        };
        let consumed = record.len();
        assert_eq!(consumed, first.len());
        assert_eq!(state.offset, first.len() as u64);
        assert_eq!(state.state, RecordState::Empty);
        // SAFETY: this slice contains exactly the bytes accepted above.
        let record = unsafe { record.into_record(&input[..consumed]) };
        assert_eq!(record.seq(), b"A\xff");
        let (buf, parts) = record.into_parts();
        assert_eq!(buf, first);
        assert_eq!(buf.as_ptr(), input.as_ptr());
        assert_eq!(
            parts,
            RecordLayout {
                header: 1..7,
                seq: 8..10,
                sep: 12..13,
                qual: 14..16
            }
        );
        assert!(matches!(
            parser.parse(&input[consumed..], &mut state),
            Ok(ParsingStep::Complete(_))
        ));
        assert_eq!(state.offset, input.len() as u64);
    }

    #[test]
    fn record_ranges_are_independent_of_every_buffer_split() {
        let parser = FastqParser::new();
        for (input, expected) in [
            (
                b"@r\rx\nA\n++\xff+\n@\n".as_slice(),
                [1..4, 5..6, 8..11, 12..13],
            ),
            (
                b"@r\t note\nA\n+\n1\n".as_slice(),
                [1..8, 9..10, 12..12, 13..14],
            ),
            (b"@r\t\nA\n+\n1", [1..3, 4..5, 7..7, 8..9]),
            (b"@r note\nA\xff\n+r\n12\n", [1..7, 8..10, 12..13, 14..16]),
            (
                b"@r note\r\nA\xff\r\n+r\r\n12\r\n",
                [1..7, 9..11, 14..15, 17..19],
            ),
            (
                b"@r note\r\nA\xff\n+r\r\n12\n",
                [1..7, 9..11, 13..14, 16..18],
            ),
            (
                b"@r note\r\nA\xff\r\n+r\r\n12",
                [1..7, 9..11, 14..15, 17..19],
            ),
        ] {
            for split in 0..=input.len() {
                let mut state = ReadingState::new();
                let mut step = parser.parse(&input[..split], &mut state).unwrap();
                if matches!(step, ParsingStep::NeedMore) {
                    step = parser.parse(input, &mut state).unwrap();
                }
                if matches!(step, ParsingStep::NeedMore) {
                    step = parser.parse_eof(input, &mut state).unwrap();
                }
                let ParsingStep::Complete(parsed) = step else {
                    panic!("split {split}");
                };
                assert_eq!(
                    [
                        parsed.layout.header,
                        parsed.layout.seq,
                        parsed.layout.sep,
                        parsed.layout.qual
                    ],
                    expected,
                    "split {split}"
                );
                assert_eq!(parsed.consumed, input.len());
                assert_eq!(
                    (state.line_start, state.scanned, state.offset),
                    (0, 0, input.len() as u64)
                );
                assert_eq!(state.state, RecordState::Empty);
            }
        }
    }

    #[test]
    fn eof_completes_quality_without_stripping_bare_cr() {
        let parser = FastqParser::new();
        let input = b"@r\nAC\n+\n1\r";
        let mut state = ReadingState::new();
        assert!(matches!(
            parser.parse_chunk(input, &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        let Ok(ParsingStep::Complete(parsed)) = parser.parse_eof(input, &mut state) else {
            panic!("EOF must complete the nonempty quality line");
        };
        assert_eq!(parsed.consumed, input.len());
        assert_eq!(&input[parsed.layout.qual], b"1\r");
        assert_eq!(
            (state.line_start, state.scanned, state.offset),
            (0, 0, input.len() as u64)
        );
    }

    #[test]
    fn the_last_representable_record_offset_is_accepted() {
        let parser = FastqParser::new();
        let input = b"@r\nA\n+\n!";
        let mut state = ReadingState::new();
        state.offset = u64::MAX - input.len() as u64;
        assert!(matches!(
            parser.parse(input, &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        assert!(matches!(
            parser.parse_eof(input, &mut state),
            Ok(ParsingStep::Complete(_))
        ));
        assert_eq!(state.offset(), u64::MAX);
        for _ in 0..2 {
            assert!(matches!(
                parser.parse(b"\n", &mut state),
                Err(FastqReadError::OffsetOverflow)
            ));
            assert_eq!(state.offset(), u64::MAX);
        }
    }

    #[test]
    fn an_overflowing_record_can_be_retried_after_any_buffer_split() {
        let parser = FastqParser::new();
        let input = b"@r\r\nA\r\n+\r\n!\r\n";
        for split in 0..input.len() {
            let mut state = ReadingState::new();
            state.offset = u64::MAX - input.len() as u64 + 1;
            assert!(matches!(
                parser.parse(&input[..split], &mut state),
                Ok(ParsingStep::NeedMore)
            ));
            let saved = (state.offset, state.line_start, state.scanned);
            for _ in 0..2 {
                assert!(matches!(
                    parser.parse(input, &mut state),
                    Err(FastqReadError::OffsetOverflow)
                ));
                assert_eq!((state.offset, state.line_start, state.scanned), saved);
            }
        }
    }

    #[test]
    fn empty_eof_preserves_the_byte_offset() {
        let parser = FastqParser::new();
        let mut state = ReadingState::new();
        assert!(matches!(
            parser.parse_eof(b"", &mut state),
            Ok(ParsingStep::Eof)
        ));
        assert_eq!((state.line_start, state.scanned, state.offset), (0, 0, 0));
    }

    #[test]
    fn one_parser_can_advance_independent_input_states() {
        let parser = FastqParser::new();
        let first = b"@a\nAC\n+\n12\n";
        let second = b"@b\nT\n+b\n3\n";
        let mut first_state = ReadingState::new();
        let mut second_state = ReadingState::new();
        assert!(matches!(
            parser.parse_chunk(&first[..4], &mut first_state),
            Ok(ParsingStep::NeedMore)
        ));
        assert!(matches!(
            parser.parse_chunk(&second[..7], &mut second_state),
            Ok(ParsingStep::NeedMore)
        ));
        assert_eq!((first_state.line_start, first_state.offset), (3, 0));
        assert_eq!((second_state.line_start, second_state.offset), (5, 0));
        // Resume in the opposite order using the same parser.
        for (input, state) in [
            (second.as_slice(), &mut second_state),
            (first.as_slice(), &mut first_state),
        ] {
            let Ok(ParsingStep::Complete(parsed)) = parser.parse_pending(input, state) else {
                panic!("expected a complete record");
            };
            assert_eq!(parsed.layout.header, 1..2);
            assert_eq!(parsed.consumed, input.len());
            assert_eq!(state.offset, input.len() as u64);
        }
    }

    #[test]
    fn whitespace_is_skipped_only_between_records() {
        let parser = FastqParser::new();
        let input = b" \t\r\n@r\n \t\n+\n \t\n \r";
        let mut state = ReadingState::new();
        let Ok(ParsingStep::Skip { consumed }) = parser.parse_chunk(input, &mut state) else {
            panic!("expected leading whitespace to be skipped");
        };
        assert_eq!(consumed, 4);
        assert_eq!(state.offset, 4);
        let record = &input[consumed..];
        let Ok(ParsingStep::Complete(parsed)) = parser.parse_chunk(record, &mut state) else {
            panic!("expected whitespace sequence and quality fields");
        };
        assert_eq!(&record[parsed.layout.seq], b" \t");
        assert_eq!(&record[parsed.layout.qual], b" \t");
        assert_eq!(state.offset, 15);
        let tail = &record[parsed.consumed..];
        assert_eq!(tail, b" \r");
        assert!(matches!(
            parser.parse_chunk(tail, &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        for _ in 0..2 {
            assert!(matches!(
                parser.parse_eof(tail, &mut state),
                Ok(ParsingStep::Eof)
            ));
            assert_eq!((state.line_start, state.scanned, state.offset), (0, 2, 15));
            assert_eq!(state.state, RecordState::Empty);
        }
    }

    #[test]
    fn errors_restore_ranges_for_retry_across_buffer_splits() {
        let parser = FastqParser::new();
        for (input, expected_offset, expected_kind, record) in [
            (
                b"#r\n".as_slice(),
                0,
                FastqParseErrorKind::InvalidHeader,
                "#r",
            ),
            (
                b"@r\nAC\n-\n",
                6,
                FastqParseErrorKind::InvalidSeparator,
                "@r\nAC\n-",
            ),
            (
                b"@r\nAC\n\n",
                6,
                FastqParseErrorKind::InvalidSeparator,
                "@r\nAC\n",
            ),
            (
                b"@r\r\nA\r\n+\r\n12\r\n",
                10,
                FormatError::LengthMismatch {
                    sequence_len: 1,
                    quality_len: 2,
                }
                .into(),
                "@r\nA\n+\n12",
            ),
        ] {
            for split in 0..=input.len() {
                let mut state = ReadingState::new();
                // At the final split the first call itself rejects the input.
                if split < input.len() {
                    assert!(matches!(
                        parser.parse_chunk(&input[..split], &mut state),
                        Ok(ParsingStep::NeedMore)
                    ));
                }
                let saved_stage = state.state.clone();
                let saved_ranges = state.ranges.clone();
                let saved_positions = (state.line_start, state.scanned, state.offset);
                for _ in 0..2 {
                    let result = parser.parse(input, &mut state);
                    let Err(FastqReadError::Parse { source: error }) = result else {
                        panic!("invalid input at split {split}");
                    };
                    assert_eq!(error.offset(), expected_offset);
                    assert_eq!(state.state, saved_stage);
                    assert_eq!(state.ranges, saved_ranges);
                    assert_eq!(
                        (state.line_start, state.scanned, state.offset),
                        saved_positions
                    );
                    assert_eq!(error.record(), record);
                    assert_eq!(error.kind(), &expected_kind);
                }
            }
        }
    }

    #[test]
    fn failed_next_record_preserves_ranges_left_by_a_completed_record() {
        let parser = FastqParser::new();
        let first = b"@old\nAC\n+\n12\n";
        let input = [first.as_slice(), b"@next\nT\n-\n"].concat();
        let mut state = ReadingState::new();
        assert!(matches!(
            parser.parse_chunk(&input[..6], &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        let Ok(ParsingStep::Complete(ParsedRecord { consumed, .. })) =
            parser.parse_pending(&input, &mut state)
        else {
            panic!("the first record must complete");
        };
        assert_eq!(state.state, RecordState::Empty);
        assert_eq!(state.ranges.header, 0..4);
        let saved_ranges = state.ranges.clone();
        for _ in 0..2 {
            let Err(FastqReadError::Parse { source: error }) =
                parser.parse_chunk(&input[consumed..], &mut state)
            else {
                panic!("the second record must fail on each attempt");
            };
            assert_eq!(error.kind(), &FastqParseErrorKind::InvalidSeparator);
            assert_eq!(error.offset(), first.len() as u64 + 8);
            assert_eq!(error.record(), "@next\nT\n-");
            assert_eq!(state.state, RecordState::Empty);
            assert_eq!(state.ranges, saved_ranges);
            assert_eq!(
                (state.line_start, state.scanned, state.offset),
                (0, 0, first.len() as u64)
            );
        }
    }
}
