use std::ops::Range;

use memchr::memchr;
use stringbytes::AsBytes;

use super::vo::{FastqEntry, RecordLayout};
use crate::error::{FastqParseError, FastqParseErrorKind, FastqReadError};

/// Stateless parser that locates four-line FASTQ records in buffered input.
// `FastqParser` owns no buffer or cursor. The caller holds `ReadingState` and
// keeps the pending record's bytes in its buffer across calls. Each call
// inspects those bytes and returns a `ParsingStep` telling the caller whether
// to skip a blank line, read more bytes, emit a completed record, or stop at
// EOF. Errors leave `ReadingState` unchanged so the caller can retry.
#[derive(Default)]
pub(crate) struct FastqParser;

/// Parsing progress kept by the reader across buffer refills and calls.
pub(crate) struct ReadingState {
    // Last line that has finished; advancing this never shifts earlier ranges.
    state: RecordState,
    // Byte ranges of completed lines in the current record. Only ranges up to
    // `state` are valid; later fields may still hold stale ranges from a
    // previous record and are overwritten as each line finishes.
    ranges: RecordRanges,
    // Start offset of the line currently being scanned, relative to the start
    // of the pending record's buffer. Reset to 0 after Complete or Skip.
    line_start: usize,
    // Number of bytes already searched for '\n' in the pending record.
    // `NeedMore` sets this to `input.len()` so subsequent chunks only scan
    // newly appended bytes instead of rescanning a long unfinished line.
    scanned: usize,
    // Zero-based byte offset in the input stream of the first byte of the
    // pending record (or the next unread byte when no record is pending).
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

/// The last completed line of the pending record.
// Each variant names the LAST finished line, not the line currently being scanned:
//
// State       Next line   Validation when that line's '\n' is found
// ----------  ----------  --------------------------------------------------------
// Empty       Header      Must start with '@', unless the whole line is whitespace
// Header      Sequence    No content check; save its byte range
// Sequence    Separator   Must start with '+'
// Separator   Quality     Save its byte range and emit the complete record
//
// Finishing the quality line emits `ParsingStep::Complete` and resets to `Empty`,
// so there is no `Quality` variant.
#[derive(Clone, Debug, PartialEq, Eq)]
enum RecordState {
    Empty,
    Header,
    Sequence,
    Separator,
}

// Line byte ranges inside the pending record buffer, excluding trailing LF/CRLF.
// `header` and `sep` keep their leading '@' and '+' so error messages can show
// the original lines; `RecordLayout` strips those markers when emitting a
// completed record. `RecordState` tracks which ranges belong to the current record.
#[derive(Clone, Debug, PartialEq, Eq)]
struct RecordRanges {
    header: Range<usize>,
    seq: Range<usize>,
    sep: Range<usize>,
}

/// Next action the reader should take after a parser call.
// The reader consumes bytes or refills its buffer first, then calls `parse`
// again (or `parse_eof` once the underlying source returns 0 bytes).
pub(crate) enum ParsingStep {
    /// Discard this complete whitespace-only line (`consumed` bytes) and keep reading.
    // The next non-empty input starts a fresh record. If EOF follows immediately,
    // the reader returns `None` at the offset after this skipped line.
    Skip { consumed: usize },
    /// Keep the current buffer bytes and append more input before calling again.
    // Call `parse` again after a successful refill, or `parse_eof` on EOF with
    // the same buffered bytes.
    NeedMore,
    /// Extract the completed record (`record.len()` bytes) and return it.
    // The byte count covers the whole record across any earlier refills.
    // `ReadingState` is already reset for the next record.
    Complete(ParsedRecord),
    /// Return `None` at EOF while keeping any unfinished whitespace-only tail.
    // Produced only by `parse_eof`. If more bytes arrive later, that tail can
    // still finish its blank line before the next record.
    Eof,
}

// Parser result bundling the validated field ranges with the total byte length
// of the record. The reader uses `consumed` to slice, copy, or split the bytes
// into its chosen buffer type, then wraps it with `into_entry`.
pub(crate) struct ParsedRecord {
    layout: RecordLayout,
    consumed: usize,
}

impl FastqParser {
    /// Create a parser that can be used with independent input states.
    pub(crate) fn new() -> Self {
        Self
    }

    // Dispatch based on `state.scanned`: 0 is the sentinel for a fresh record,
    // while > 0 means an earlier chunk ended mid-record (or mid-blank-line).
    #[inline(always)]
    pub(crate) fn parse(
        &self,
        input: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastqReadError> {
        if state.scanned == 0 {
            // Sentinel 0: no bytes are pending from a previous refill, so scan
            // the whole record directly in this chunk.
            self.parse_chunk(input, state)
        } else {
            // Resuming an unfinished line after a refill; skip bytes already
            // scanned in `0..state.scanned`.
            self.parse_pending(input, state)
        }
    }

    // Fast path for a fresh record (`state.scanned == 0`): locate all four
    // lines in one buffer using local variables, touching `ReadingState` only
    // if the record is incomplete or finishes.
    //
    // Example: if `chunk` is `b"@r\nAC"`, the header finishes at `0..2`, and
    // the sequence line has no '\n' yet. We save `state = Header`,
    // `line_start = 3`, and `scanned = 5` (`chunk.len()`). On the next refill,
    // `parse_pending` searches for '\n' starting at index 5 while keeping
    // `"AC"` (`3..`) as the start of the sequence line.
    //
    // Any error returns without modifying `state`, so the caller can retry.
    // A missing '\n' always returns `NeedMore`; only `parse_eof` handles an
    // unterminated line at EOF.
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
        // SAFETY: `scan_chunk_line` found '\n' at `lf < chunk.len()`, so
        // `header_range.start <= header_range.end <= lf < chunk.len()`
        // (stripping a trailing '\r' only shrinks `end` down to `start`).
        let header = unsafe { chunk.get_unchecked(header_range.clone()) };
        // Check the common '@' marker first; only other lines need a full
        // whitespace scan to tell a blank line apart from an invalid header.
        // SAFETY: `scan_chunk_line` found '\n' in `chunk`, so `!chunk.is_empty()`
        // and index `0 < chunk.len()`. A leading '@' also proves `header_end >= 1`
        // (since '@' != '\r' and '@' != '\n'), making `1..header_end` valid below.
        if unsafe { *chunk.get_unchecked(0) } != b'@' {
            // Whitespace-only lines between records are skipped rather than rejected.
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

        // An empty sequence line (just "\n" or "\r\n") is valid data. Without
        // a '\n', always request more input.
        let Some(seq_range) = self.scan_chunk_line(chunk, &mut scanned) else {
            state.ranges.header = header_range;
            self.save_chunk(state, RecordState::Header, scanned, chunk.len());
            return Ok(ParsingStep::NeedMore);
        };

        // Fast path for the common bare '+' separator line ("+\n" or "+\r\n"),
        // falling back to the general line scan when the separator has extra text.
        // SAFETY: `scan_chunk_line` advanced `scanned` to `seq_lf + 1 <= chunk.len()`.
        let separator_tail = unsafe { chunk.get_unchecked(scanned..) };
        let sep_range = if separator_tail.starts_with(b"+\n") {
            // Bare "+\n": 1-byte '+' marker plus LF (2 bytes total).
            let range = scanned..scanned + 1;
            scanned += 2;
            range
        } else if separator_tail.starts_with(b"+\r\n") {
            // Bare "+\r\n": 1-byte '+' marker plus CRLF (3 bytes total).
            let range = scanned..scanned + 1;
            scanned += 3;
            range
        } else {
            // Non-bare separator (extra text after '+', or incomplete/invalid):
            // fall back to the general line scan.
            let Some(range) = self.scan_chunk_line(chunk, &mut scanned) else {
                state.ranges.header = header_range;
                state.ranges.seq = seq_range;
                self.save_chunk(state, RecordState::Sequence, scanned, chunk.len());
                return Ok(ParsingStep::NeedMore);
            };
            // The bare '+' branches above already verified the leading '+'.
            // Only this general branch needs to check it before scanning quality.
            // SAFETY: `scan_chunk_line` found '\n' at `lf < chunk.len()`, so
            // `range.start <= range.end <= lf < chunk.len()`.
            let sep = unsafe { chunk.get_unchecked(range.clone()) };
            // SAFETY: `!sep.is_empty()` guarantees index `0 < sep.len()`.
            if sep.is_empty() || unsafe { *sep.get_unchecked(0) } != b'+' {
                return Err(FastqParseError::new(
                    FastqParseErrorKind::InvalidSeparator,
                    state.offset_at(range.start)?,
                    // SAFETY: `seq_range` came from `scan_chunk_line` on this
                    // same unchanged `chunk`, so `seq_range.start <= seq_range.end < chunk.len()`.
                    unsafe { display_separator(header, chunk.get_unchecked(seq_range), sep) },
                )
                .into());
            }
            range
        };

        // Quality line is incomplete; save all three finished lines so
        // `parse_pending` resumes directly on quality after the next refill.
        let Some(qual_range) = self.scan_chunk_line(chunk, &mut scanned) else {
            state.ranges = RecordRanges {
                header: header_range,
                seq: seq_range,
                sep: sep_range,
            };
            self.save_chunk(state, RecordState::Separator, scanned, chunk.len());
            return Ok(ParsingStep::NeedMore);
        };

        // Strip the leading '+' from `sep_range` (and '@' at index 0 from header below).
        let sep = sep_range.start + 1..sep_range.end;
        // All four lines matched in this chunk. Nothing was written to
        // `state.ranges` or `state.state`, so `Empty`, `line_start = 0`, and
        // `scanned = 0` are already ready for the next record.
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

    // Save the partial-record cursor after the caller has stored the completed
    // ranges. `state.offset` stays at the record's start until the record finishes.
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

    // Find the next '\n' starting at `*scanned` and return the line's byte
    // range without its trailing LF or CRLF. Advances `*scanned` past '\n' on
    // success, or leaves it unchanged when no '\n' exists in the remainder.
    #[inline(always)]
    fn scan_chunk_line(&self, chunk: &[u8], scanned: &mut usize) -> Option<Range<usize>> {
        debug_assert!(*scanned <= chunk.len());
        let line_start = *scanned;
        // SAFETY: `line_start == *scanned <= chunk.len()` (starts at 0 and only
        // advances to `lf + 1 <= chunk.len()` after each `memchr` match on `chunk`).
        let buf = unsafe { chunk.get_unchecked(line_start..) };
        let pos = memchr(b'\n', buf)?;
        let mut line_end = line_start + pos;
        *scanned = line_end + 1;
        // Strip a preceding '\r' for CRLF. An empty line immediately after
        // another '\n' has `chunk[line_end - 1] == b'\n'`, so it is never
        // mistaken for '\r'. Only a '\n' at index 0 has no preceding byte.
        // SAFETY: `0 < line_end == line_start + pos < chunk.len()`, so
        // `line_end - 1 < chunk.len()`.
        if line_end > 0 && unsafe { *chunk.get_unchecked(line_end - 1) } == b'\r' {
            line_end -= 1;
        }
        Some(line_start..line_end)
    }

    // Slow path for a record split across refills (`state.scanned > 0`).
    // `state.line_start` marks the start of the unfinished line, and
    // `state.scanned` marks where the previous search stopped—no '\n' exists
    // in `state.line_start..state.scanned`, so we only search `input[state.scanned..]`.
    // Inlining both `parse_chunk` and `parse_pending` into `parse` lets the
    // optimizer pass the finished `RecordLayout` directly to the reader.
    #[inline(always)]
    fn parse_pending(
        &self,
        input: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastqReadError> {
        // SAFETY: `NeedMore` saved `state.scanned == prev_input.len()`, and the
        // caller kept those bytes and only appended to them, so
        // `state.scanned <= input.len()`.
        let buffer = unsafe { input.get_unchecked(state.scanned..) };
        let Some(first_lf) = memchr(b'\n', buffer) else {
            // Still no '\n' in the newly appended bytes; advance `state.scanned`
            // so the next refill skips everything already checked.
            state.scanned = input.len();
            return Ok(ParsingStep::NeedMore);
        };
        // Inside this loop, `scanned` points AT the current '\n' (so
        // `consumed = scanned + 1` includes it). By contrast, `state.scanned`
        // stores the exclusive end of all bytes searched so far (`input.len()`
        // when returning `NeedMore`).
        let mut scanned = state.scanned + first_lf;
        let mut line_start = state.line_start;
        let mut stage = state.state.clone();
        let mut ranges = state.ranges.clone();

        // Work on local copies so returning an error leaves `state` untouched
        // for retry.
        loop {
            let mut line_end = scanned;
            // SAFETY: `line_start < line_end == scanned < input.len()`, so
            // `line_end - 1 < input.len()`.
            if line_end > line_start && unsafe { *input.get_unchecked(line_end - 1) } == b'\r' {
                line_end -= 1;
            }
            let range = line_start..line_end;
            // SAFETY: `line_start <= line_end <= scanned < input.len()`
            // (stripping a trailing '\r' only shrinks `line_end` down to `line_start`).
            let line = unsafe { input.get_unchecked(range.clone()) };
            let consumed = scanned + 1;
            stage = match stage {
                RecordState::Empty => {
                    // Finished line 1: must start with '@' unless it is a
                    // whitespace-only line between records (which we skip).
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
                    // Finished line 2 (sequence); content validation is deferred.
                    ranges.seq = range;
                    RecordState::Sequence
                }
                RecordState::Sequence => {
                    // Finished line 3 (separator); must begin with '+'.
                    if line.first() != Some(&b'+') {
                        return Err(FastqParseError::new(
                            FastqParseErrorKind::InvalidSeparator,
                            state.offset_at(line_start)?,
                            // SAFETY: `ranges.header` and `ranges.seq` came from
                            // earlier lines in this same retained `input`, so both
                            // satisfy `start <= end < line_start < input.len()`.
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
                    // Finished line 4 (quality): strip '@' and '+' markers,
                    // reset `ReadingState` to `Empty` (`scanned = 0`), and emit.
                    let RecordRanges { header, seq, sep } = &ranges;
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
            // SAFETY: `line_start == consumed == scanned + 1 <= input.len()`
            // because `scanned` is the index of a '\n' in `input`.
            let tail = unsafe { input.get_unchecked(line_start..) };
            let Some(pos) = memchr(b'\n', tail) else {
                // No '\n' for the next line yet; commit local progress so the
                // next refill resumes from `input.len()`.
                state.state = stage;
                state.ranges = ranges;
                state.line_start = line_start;
                state.scanned = input.len();
                return Ok(ParsingStep::NeedMore);
            };
            scanned = line_start + pos;
        }
    }

    /// Finishes parsing the remaining buffered bytes after a refill returns 0 bytes (EOF).
    #[cold]
    #[inline(never)]
    pub(crate) fn parse_eof(
        &self,
        input: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, FastqReadError> {
        // Earlier `parse` calls already processed every '\n', so `input` holds the current
        // pending record and `input[state.line_start..]` contains no '\n'.
        // Error returns leave `state` unchanged so the caller can retry.
        let range = state.line_start..input.len();
        // SAFETY: `state.line_start <= state.scanned <= input.len()` because
        // the caller kept the pending buffer intact since `NeedMore`.
        let line = unsafe { input.get_unchecked(range.clone()) };

        match state.state {
            RecordState::Empty => {
                // Still expecting line 1 (header). Both an empty buffer (`all` is true
                // on empty slices) and a whitespace-only tail at EOF return `Eof` without
                // consuming those bytes, so any data appended later can still be read.
                if line.iter().all(u8::is_ascii_whitespace) {
                    return Ok(ParsingStep::Eof);
                }
                // SAFETY: `line.iter().all(...)` is true for an empty slice, so
                // reaching here guarantees `!line.is_empty()` and index `0 < line.len()`.
                if unsafe { *line.get_unchecked(0) } != b'@' {
                    return Err(FastqParseError::new(
                        FastqParseErrorKind::InvalidHeader,
                        state.offset,
                        display_header(line),
                    )
                    .into());
                }
                // Starts with '@' but ended before '\n', so the sequence line is missing.
                Err(missing_sequence(line, state.offset_at(input.len())?).into())
            }
            RecordState::Header => {
                // Line 1 (header) is complete; expecting line 2 (sequence).
                // An empty tail means EOF hit right after the header's newline
                // (`MissingSequence`); a non-empty tail is an unterminated
                // sequence line (`MissingSeparator`), included in diagnostics
                // without mutating `state`.
                // SAFETY: `state.ranges.header` finished before `NeedMore` in
                // this same retained `input`, so `header.start <= header.end < state.line_start <= input.len()`.
                let header = unsafe { input.get_unchecked(state.ranges.header.clone()) };
                if line.is_empty() {
                    Err(missing_sequence(header, state.offset_at(input.len())?).into())
                } else {
                    Err(missing_separator(header, line, state.offset_at(input.len())?).into())
                }
            }
            RecordState::Sequence => {
                // Lines 1–2 (header, sequence) are complete; expecting line 3 (separator).
                // An empty tail means the separator line itself is missing (`MissingSeparator`).
                // A non-empty tail is an unterminated line 3 at EOF; because it never reached
                // a newline to begin line 4, report `MissingQuality` (even if it lacks '+').
                // SAFETY: `state.ranges.header` finished before `NeedMore` in
                // this same retained `input`, so `header.start <= header.end < state.line_start <= input.len()`.
                let header = unsafe { input.get_unchecked(state.ranges.header.clone()) };
                // SAFETY: `state.ranges.seq` finished before `NeedMore` in
                // this same retained `input`, so `seq.start <= seq.end < state.line_start <= input.len()`.
                let seq = unsafe { input.get_unchecked(state.ranges.seq.clone()) };
                if line.is_empty() {
                    Err(missing_separator(header, seq, state.offset_at(input.len())?).into())
                } else {
                    Err(missing_quality(header, seq, line, state.offset_at(input.len())?).into())
                }
            }
            RecordState::Separator => {
                // Lines 1–3 are complete; expecting line 4 (quality).
                let RecordRanges { header, seq, sep } = &state.ranges;
                // An empty quality line requires its own '\n', so EOF here means
                // quality is missing. A non-empty tail at EOF is accepted
                // verbatim as quality data, including any trailing bare '\r'.
                if line.is_empty() {
                    // SAFETY: `header`, `seq`, and `sep` all finished before
                    // `NeedMore` in this same retained `input`, so each satisfies
                    // `start <= end < state.line_start <= input.len()`.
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
                // A non-empty final quality line completes the record without a '\n'.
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
                // Return this final record immediately without reading again
                // in the same call.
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

    /// Wraps the parsed record's buffer in a [`FastqEntry`] without copying or revalidating.
    ///
    /// # Safety
    /// `buf.as_bytes()` must equal `&input[..self.len()]` from the buffer that
    /// produced this `ParsedRecord` (same bytes, same order).
    #[inline]
    pub(crate) unsafe fn into_entry<T: AsBytes>(self, buf: T) -> FastqEntry<T> {
        // SAFETY: `FastqParser` proved every range in `self.layout` satisfies
        // `start <= end <= self.consumed == buf.as_bytes().len()`, in FASTQ
        // order without overlap, and the caller guarantees `buf` holds those
        // exact bytes.
        unsafe { FastqEntry::from_parsed(buf, self.layout) }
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

// Because the reader keeps the entire pending record in one contiguous buffer
// across refills, every diagnostic slice (even an unterminated EOF line) is contiguous.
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

#[cfg(test)]
mod tests {
    use super::{
        FastqParseErrorKind, FastqParser, ParsedRecord, ParsingStep, ReadingState, RecordState,
    };
    use crate::error::FastqReadError;
    use crate::RecordLayout;

    #[test]
    fn invalid_header_reports_its_start_with_or_without_lf() {
        for input in [b"read\n".as_slice(), b"read"] {
            let parser = FastqParser::new();
            let mut state = ReadingState::new();
            let result = match parser.parse(input, &mut state) {
                Ok(ParsingStep::NeedMore) => parser.parse_eof(input, &mut state),
                result => result,
            };
            let Err(FastqReadError::Parse { source }) = result else {
                panic!("expected a parse error");
            };
            assert_eq!(source.kind(), &FastqParseErrorKind::InvalidHeader);
            assert_eq!(source.offset(), 0);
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
        // SAFETY: `&input[..consumed]` is the exact `0..record.len()` prefix parsed above.
        let record = unsafe { record.into_entry(&input[..consumed]) };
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
