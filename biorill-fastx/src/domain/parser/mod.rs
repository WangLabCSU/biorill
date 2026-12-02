use std::ops::Range;

use memchr::{memchr, memchr2};
use stringbytes::StringBytes;

mod error;

pub use self::error::ParseError;

use crate::{FastqParts, FastqRecord};

/// Locate and validate FASTQ records in buffered input.
// The parser owns no input or progress. The reader supplies ReadingState and
// keeps the bytes referred to by its ranges. Parsing only inspects those bytes;
// ParsingStep tells the reader what it can consume or must retain next.
// Keep state with the same pending record and retain all its bytes between
// calls. An error leaves the entire entry state unchanged for retry; its own
// line number identifies the failure, independently of the saved offset.
#[derive(Default)]
pub(crate) struct RecordParser;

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
    // Count LF-terminated lines, including blank lines. A failed parser call
    // leaves the entry count unchanged, so a retry cannot count them twice.
    // At EOF, count a final quality line only when it completes a record.
    offset: usize,
}

impl ReadingState {
    pub(crate) fn new() -> Self {
        Self {
            state: RecordState::Empty,
            ranges: RecordRanges {
                header: 0..0,
                sequence: 0..0,
                separator: 0..0,
            },
            line_start: 0,
            scanned: 0,
            offset: 0,
        }
    }

    pub(crate) fn offset(&self) -> usize {
        self.offset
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
    sequence: Range<usize>,
    separator: Range<usize>,
}

/// The reader's next action after one parser call.
// These steps do not invoke another parser. The reader consumes bytes or
// refills first, then calls parse again, or parse_eof when the source ends.
pub(crate) enum ParsingStep {
    /// Discard this complete whitespace-only line and continue reading.
    // The next nonempty input starts a fresh record. If the source
    // instead ends, the reader returns None without adding another line.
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
    parts: FastqParts<Range<usize>>,
    consumed: usize,
}

impl RecordParser {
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
    ) -> Result<ParsingStep, ParseError> {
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
    ) -> Result<ParsingStep, ParseError> {
        debug_assert!(matches!(state.state, RecordState::Empty));
        debug_assert_eq!(state.line_start, 0);
        let offset = state.offset;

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
                state.offset = offset + 1;
                return Ok(ParsingStep::Skip { consumed: scanned });
            }
            return Err(ParseError::InvalidHead {
                line: offset + 1,
                record: display_header(header),
            });
        }

        // Empty sequence lines are data. A missing LF means the line needs
        // more input, even when the current tail could form a valid field.
        let Some(seq_range) = self.scan_chunk_line(chunk, &mut scanned) else {
            state.ranges.header = header_range;
            self.save_chunk(state, RecordState::Header, scanned, chunk.len(), offset);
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
                state.ranges.sequence = seq_range;
                self.save_chunk(state, RecordState::Sequence, scanned, chunk.len(), offset);
                return Ok(ParsingStep::NeedMore);
            };
            // The two bare-separator cases above already checked '+'. Only
            // this general case needs marker validation before reading quality.
            // SAFETY: scan_chunk_line found this range in the unchanged chunk.
            let separator = unsafe { chunk.get_unchecked(range.clone()) };
            // SAFETY: short-circuiting excludes an empty separator before byte zero.
            if separator.is_empty() || unsafe { *separator.get_unchecked(0) } != b'+' {
                return Err(ParseError::InvalidSep {
                    line: offset + 3,
                    // SAFETY: seq_range was located in this same chunk.
                    record: unsafe {
                        display_separator(header, chunk.get_unchecked(seq_range), separator)
                    },
                });
            }
            range
        };

        let Some(qual_range) = self.scan_chunk_line(chunk, &mut scanned) else {
            state.ranges = RecordRanges {
                header: header_range,
                sequence: seq_range,
                separator: sep_range,
            };
            self.save_chunk(state, RecordState::Separator, scanned, chunk.len(), offset);
            return Ok(ParsingStep::NeedMore);
        };
        // Both ranges are ordered and exclude CRLF or LF. Their lengths are
        // byte lengths regardless of the line ending used by each field.
        let seq_len = seq_range.end - seq_range.start;
        let qual_len = qual_range.end - qual_range.start;
        if seq_len != qual_len {
            return Err(ParseError::UnequalLength {
                line: offset + 4,
                seq: seq_len,
                qual: qual_len,
                // SAFETY: sequence and quality ranges came from scan_chunk_line;
                // the separator was either scanned or matched in this same chunk.
                record: unsafe {
                    display_quality(
                        header,
                        chunk.get_unchecked(seq_range),
                        chunk.get_unchecked(sep_range),
                        chunk.get_unchecked(qual_range),
                    )
                },
            });
        }

        // Remove '@' and exactly one delimiter. A trailing delimiter supplies
        // no description; any additional spaces or tabs remain field data.
        let (id, description) = if let Some(split) = memchr2(b' ', b'\t', header) {
            let description_start = split + 1;
            (
                1..split,
                (description_start < header_end).then_some(description_start..header_end),
            )
        } else {
            (1..header_end, None)
        };
        let separator = sep_range.start + 1..sep_range.end;
        // All four lines are accepted together. No partial ranges were saved,
        // so Empty and line_start = 0 already describe the next record's entry state.
        state.offset = offset + 4;
        Ok(ParsingStep::Complete(ParsedRecord {
            parts: FastqParts::new(id, description, seq_range, separator, qual_range),
            consumed: scanned,
        }))
    }

    // Save the incomplete record found by parse_chunk. Its completed ranges
    // have already been stored. Because this call started a fresh record, the
    // last completed line determines exactly how many lines to add to offset.
    // parse_pending keeps its own count for records begun by an earlier call.
    #[inline(always)]
    fn save_chunk(
        &self,
        state: &mut ReadingState,
        stage: RecordState,
        line_start: usize,
        scanned: usize,
        offset: usize,
    ) {
        let lines = match stage {
            RecordState::Empty => 0,
            RecordState::Header => 1,
            RecordState::Sequence => 2,
            RecordState::Separator => 3,
        };
        state.state = stage;
        state.line_start = line_start;
        state.offset = offset + lines;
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
            // Keep the LF path independent of the CR adjustment. Both line
            // endings are accepted; the hint only guides generated code.
            std::hint::cold_path();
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
    ) -> Result<ParsingStep, ParseError> {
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
        let mut offset = state.offset;

        // Keep progress local until a successful return. An invalid line must
        // leave every saved coordinate and the line count unchanged for retry.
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
            offset += 1;
            stage = match stage {
                RecordState::Empty => {
                    if line.first() != Some(&b'@') {
                        if line.iter().all(u8::is_ascii_whitespace) {
                            state.line_start = 0;
                            state.scanned = 0;
                            state.offset = offset;
                            return Ok(ParsingStep::Skip { consumed });
                        }
                        return Err(ParseError::InvalidHead {
                            line: offset,
                            record: display_header(line),
                        });
                    }
                    ranges.header = range;
                    RecordState::Header
                }
                RecordState::Header => {
                    ranges.sequence = range;
                    RecordState::Sequence
                }
                RecordState::Sequence => {
                    if line.first() != Some(&b'+') {
                        return Err(ParseError::InvalidSep {
                            line: offset,
                            // SAFETY: the completed header and sequence precede
                            // this separator and were retained in the same input.
                            record: unsafe {
                                display_separator(
                                    input.get_unchecked(ranges.header.clone()),
                                    input.get_unchecked(ranges.sequence.clone()),
                                    line,
                                )
                            },
                        });
                    }
                    ranges.separator = range;
                    RecordState::Separator
                }
                RecordState::Separator => {
                    let RecordRanges {
                        header,
                        sequence,
                        separator,
                    } = &ranges;
                    if sequence.len() != range.len() {
                        return Err(ParseError::UnequalLength {
                            line: offset,
                            seq: sequence.len(),
                            qual: range.len(),
                            // SAFETY: the saved ranges describe completed lines
                            // before this quality line in the same input.
                            record: unsafe {
                                display_quality(
                                    input.get_unchecked(header.clone()),
                                    input.get_unchecked(sequence.clone()),
                                    input.get_unchecked(separator.clone()),
                                    line,
                                )
                            },
                        });
                    }
                    // SAFETY: the completed header was retained with its record.
                    let header_line = unsafe { input.get_unchecked(header.clone()) };
                    let (id, description) = if let Some(pos) = memchr2(b' ', b'\t', header_line) {
                        let id_end = header.start + pos;
                        let description_start = id_end + 1;
                        (
                            header.start + 1..id_end,
                            (description_start < header.end)
                                .then_some(description_start..header.end),
                        )
                    } else {
                        (header.start + 1..header.end, None)
                    };
                    let parts = FastqParts::new(
                        id,
                        description,
                        sequence.clone(),
                        separator.start + 1..separator.end,
                        range,
                    );
                    state.state = RecordState::Empty;
                    state.line_start = 0;
                    state.scanned = 0;
                    state.offset = offset;
                    return Ok(ParsingStep::Complete(ParsedRecord { parts, consumed }));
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
                state.offset = offset;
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
    ) -> Result<ParsingStep, ParseError> {
        // Error returns leave the entire entry state unchanged for retry.
        // Only successfully completed quality advances the count at EOF.
        let range = state.line_start..input.len();
        // SAFETY: NeedMore retained input and saved line_start no later than
        // its end. Repeated EOF calls keep the same bytes and saved position.
        let line = unsafe { input.get_unchecked(range.clone()) };

        match state.state {
            RecordState::Empty => {
                if line.iter().all(u8::is_ascii_whitespace) {
                    // Retain the unfinished line without counting it. If input
                    // resumes, the line is counted when its LF arrives.
                    return Ok(ParsingStep::Eof);
                }
                // SAFETY: the empty tail returned Eof above, so byte zero exists.
                if unsafe { *line.get_unchecked(0) } != b'@' {
                    return Err(ParseError::InvalidHead {
                        line: state.offset,
                        record: display_header(line),
                    });
                }
                Err(unexpected_eof_header(line, state.offset))
            }
            RecordState::Header => {
                // Report the partial sequence in the diagnostic without
                // accepting it or advancing the saved record state.
                // SAFETY: this completed header was saved before NeedMore,
                // which retained all bytes addressed by its range in input.
                let header = unsafe { input.get_unchecked(state.ranges.header.clone()) };
                if line.is_empty() {
                    Err(unexpected_eof_header(header, state.offset))
                } else {
                    Err(unexpected_eof_sequence(header, line, state.offset))
                }
            }
            RecordState::Sequence => {
                // Quality is still missing. Do not validate an unfinished
                // separator; report EOF with the bytes supplied so far.
                // SAFETY: both lines completed before NeedMore retained them;
                // their saved ranges remain within the same input bytes.
                let header = unsafe { input.get_unchecked(state.ranges.header.clone()) };
                let sequence = unsafe { input.get_unchecked(state.ranges.sequence.clone()) };
                if line.is_empty() {
                    Err(unexpected_eof_sequence(header, sequence, state.offset))
                } else {
                    Err(unexpected_eof_separator(
                        header,
                        sequence,
                        line,
                        state.offset,
                    ))
                }
            }
            RecordState::Separator => {
                let RecordRanges {
                    header,
                    sequence,
                    separator,
                } = &state.ranges;
                // EOF cannot supply an empty quality line. A nonempty quality
                // tail is field data, including any trailing bare CR.
                if line.is_empty() {
                    // SAFETY: these completed lines were retained together
                    // after NeedMore; all three ranges address input.
                    return Err(unsafe {
                        unexpected_eof_separator(
                            input.get_unchecked(header.clone()),
                            input.get_unchecked(sequence.clone()),
                            input.get_unchecked(separator.clone()),
                            state.offset,
                        )
                    });
                }
                if sequence.len() != line.len() {
                    return Err(ParseError::UnequalLength {
                        line: state.offset,
                        seq: sequence.len(),
                        qual: line.len(),
                        // SAFETY: these ordered ranges were saved when their
                        // lines completed. NeedMore retained all their bytes,
                        // and EOF supplies them together in input.
                        record: unsafe {
                            display_quality(
                                input.get_unchecked(header.clone()),
                                input.get_unchecked(sequence.clone()),
                                input.get_unchecked(separator.clone()),
                                line,
                            )
                        },
                    });
                }
                // A valid final quality line completes the record without LF.
                state.offset += 1;
                // SAFETY: the completed header precedes the saved separator,
                // and all of those bytes were retained in input at EOF.
                let header_line = unsafe { input.get_unchecked(header.clone()) };
                // EOF has one contiguous header. Convert the first delimiter
                // directly to record offsets, excluding '@' and that delimiter.
                let (id_range, desc_range) = if let Some(pos) = memchr2(b' ', b'\t', header_line) {
                    let id_end = header.start + pos;
                    let description_start = id_end + 1;
                    (
                        header.start + 1..id_end,
                        (description_start < header.end).then_some(description_start..header.end),
                    )
                } else {
                    (header.start + 1..header.end, None)
                };
                let parts = FastqParts::new(
                    id_range,
                    desc_range,
                    sequence.clone(),
                    separator.start + 1..separator.end,
                    range,
                );
                state.state = RecordState::Empty;
                state.line_start = 0;
                state.scanned = 0;
                // Include every byte of this final record. The reader must
                // return it without requesting input again in the same call.
                Ok(ParsingStep::Complete(ParsedRecord {
                    parts,
                    consumed: input.len(),
                }))
            }
        }
    }
}

impl ParsedRecord {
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
        unsafe { FastqRecord::from_parsed(buf, self.parts) }
    }
}

// EOF diagnostics retain their existing layout: ID + description with only
// a header, both lines with a sequence, and description/sequence/separator
// with a separator. Callers pass the complete available line bytes.
#[cold]
fn unexpected_eof_header(header: &[u8], line: usize) -> ParseError {
    let (id, description) = header_fields(header);
    ParseError::UnexpectedEof {
        line,
        record: format!(
            "{}{}",
            String::from_utf8_lossy(id),
            String::from_utf8_lossy(description),
        ),
    }
}

#[cold]
fn unexpected_eof_sequence(header: &[u8], sequence: &[u8], line: usize) -> ParseError {
    ParseError::UnexpectedEof {
        line,
        record: display_sequence(header, sequence),
    }
}

#[cold]
fn unexpected_eof_separator(
    header: &[u8],
    sequence: &[u8],
    separator: &[u8],
    line: usize,
) -> ParseError {
    let (_, description) = header_fields(header);
    ParseError::UnexpectedEof {
        line,
        record: display_separator(description, sequence, separator),
    }
}

fn header_fields(header: &[u8]) -> (&[u8], &[u8]) {
    let end = memchr2(b' ', b'\t', header).unwrap_or(header.len());
    let description = if end < header.len() {
        // SAFETY: end is a delimiter inside header, so end + 1 is at most
        // header.len(); a trailing delimiter yields a valid empty slice.
        unsafe { header.get_unchecked(end + 1..) }
    } else {
        &[]
    };
    // SAFETY: callers validate '@' before reporting an incomplete record.
    // Neither delimiter can be at index zero, and end is at most header.len().
    (unsafe { header.get_unchecked(1..end) }, description)
}

// Format the complete lines available at each error stage. The record parser
// assembles any split line before calling these helpers.
#[cold]
fn display_header(header: &[u8]) -> String {
    String::from_utf8_lossy(header).into_owned()
}

#[cold]
fn display_sequence(header: &[u8], sequence: &[u8]) -> String {
    format!(
        "{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(sequence),
    )
}

#[cold]
fn display_separator(header: &[u8], sequence: &[u8], separator: &[u8]) -> String {
    format!(
        "{}\n{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(sequence),
        String::from_utf8_lossy(separator),
    )
}

#[cold]
fn display_quality(header: &[u8], sequence: &[u8], separator: &[u8], quality: &[u8]) -> String {
    format!(
        "{}\n{}\n{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(sequence),
        String::from_utf8_lossy(separator),
        String::from_utf8_lossy(quality),
    )
}

#[cfg(test)]
mod tests {
    use super::{ParseError, ParsedRecord, ParsingStep, ReadingState, RecordParser, RecordState};
    use crate::FastqParts;

    #[test]
    fn invalid_lines_are_counted_only_when_lf_terminated() {
        let parser = RecordParser::new();
        for (input, lines, pending, expected) in [
            (
                b"read\n".as_slice(),
                1,
                0,
                "expected '@' at record start\nread",
            ),
            (
                b"@r\nAC\n+\n1\n",
                4,
                8,
                "sequence and quality lengths do not match (2 vs 1)\n@r\nAC\n+\n1",
            ),
        ] {
            for (input, lines) in [(input, lines), (&input[..input.len() - 1], lines - 1)] {
                let mut state = ReadingState::new();
                let mut offset = 0;
                let result = parser.parse_chunk(input, &mut state);
                let result = if matches!(result, Ok(ParsingStep::NeedMore)) {
                    offset = state.offset;
                    parser.parse_eof(input, &mut state)
                } else {
                    result
                };
                let Err(error) = result else {
                    panic!("invalid line must fail");
                };
                assert_eq!(error.line(), lines);
                assert_eq!(state.offset, offset);
                assert_eq!(
                    state.line_start,
                    if input.ends_with(b"\n") { 0 } else { pending }
                );
                assert_eq!(error.to_string(), expected);
            }
        }
    }

    #[test]
    fn partial_line_keeps_its_start_and_advances_the_scan_cursor() {
        let parser = RecordParser::new();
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
            assert_eq!(state.offset, 1);
            assert_eq!(state.state, RecordState::Header);
            assert_eq!(state.line_start, 4);
            assert_eq!(state.scanned, end);
        }
        let Ok(ParsingStep::Complete(ParsedRecord { parts, consumed })) =
            parser.parse_pending(input, &mut state)
        else {
            panic!("the appended lines must complete the record");
        };
        assert_eq!(parts.sequence, 4..8);
        assert_eq!(parts.quality, 13..17);
        assert_eq!(consumed, input.len());
        assert_eq!((state.line_start, state.scanned, state.offset), (0, 0, 4));
    }

    #[test]
    fn eof_reports_truncation_without_advancing_record_state() {
        let parser = RecordParser::new();
        for (input, completed, pending, expected) in [
            (b"@r note".as_slice(), 0, 0, "rnote"),
            (b"@r note\n", 1, 8, "rnote"),
            (b"@r note\nAC", 1, 8, "@r note\nAC"),
            (b"@r note\nAC\n", 2, 11, "@r note\nAC"),
            (b"@r note\nAC\n+", 2, 11, "note\nAC\n+"),
            (b"@r note\nAC\n-", 2, 11, "note\nAC\n-"),
            (b"@r note\nAC\n+\n", 3, 13, "note\nAC\n+"),
        ] {
            let mut state = ReadingState::new();
            assert!(matches!(
                parser.parse_chunk(input, &mut state),
                Ok(ParsingStep::NeedMore)
            ));
            let saved_stage = state.state.clone();
            let saved_ranges = state.ranges.clone();
            for _ in 0..2 {
                let Err(ParseError::UnexpectedEof { record, line }) =
                    parser.parse_eof(input, &mut state)
                else {
                    panic!("EOF must report the incomplete record");
                };
                assert_eq!(record, expected);
                assert_eq!(line, completed);
                assert_eq!(
                    (state.offset, state.line_start, state.scanned),
                    (completed, pending, input.len())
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
        let parser = RecordParser::new();
        let mut state = ReadingState::new();
        let Ok(ParsingStep::Complete(record)) = parser.parse(&input, &mut state) else {
            panic!("expected the first complete record");
        };
        let consumed = record.len();
        assert_eq!(consumed, first.len());
        assert_eq!(state.offset, 4);
        assert_eq!(state.state, RecordState::Empty);
        // SAFETY: this slice contains exactly the bytes accepted above.
        let record = unsafe { record.into_record(&input[..consumed]) };
        assert_eq!(record.sequence(), b"A\xff");
        let (buf, parts) = record.into_parts();
        assert_eq!(buf, first);
        assert_eq!(buf.as_ptr(), input.as_ptr());
        assert_eq!(
            parts,
            FastqParts::new(1..2, Some(3..7), 8..10, 12..13, 14..16)
        );
        assert!(matches!(
            parser.parse(&input[consumed..], &mut state),
            Ok(ParsingStep::Complete(_))
        ));
        assert_eq!(state.offset, 8);
    }

    #[test]
    fn record_ranges_are_independent_of_every_buffer_split() {
        let parser = RecordParser::new();
        for (input, expected) in [
            (
                b"@r\t note\nA\n+\n1\n".as_slice(),
                FastqParts::new(1..2, Some(3..8), 9..10, 12..12, 13..14),
            ),
            (
                b"@r\t\nA\n+\n1",
                FastqParts::new(1..2, None, 4..5, 7..7, 8..9),
            ),
            (
                b"@r note\nA\xff\n+r\n12\n",
                FastqParts::new(1..2, Some(3..7), 8..10, 12..13, 14..16),
            ),
            (
                b"@r note\r\nA\xff\r\n+r\r\n12\r\n",
                FastqParts::new(1..2, Some(3..7), 9..11, 14..15, 17..19),
            ),
            (
                b"@r note\r\nA\xff\n+r\r\n12\n",
                FastqParts::new(1..2, Some(3..7), 9..11, 13..14, 16..18),
            ),
            (
                b"@r note\r\nA\xff\r\n+r\r\n12",
                FastqParts::new(1..2, Some(3..7), 9..11, 14..15, 17..19),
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
                let ParsingStep::Complete(ParsedRecord { parts, consumed }) = step else {
                    panic!("split {split}");
                };
                assert_eq!(parts, expected, "split {split}");
                assert_eq!(consumed, input.len());
                assert_eq!((state.line_start, state.scanned, state.offset), (0, 0, 4));
                assert_eq!(state.state, RecordState::Empty);
            }
        }
    }

    #[test]
    fn eof_completes_quality_without_stripping_bare_cr() {
        let parser = RecordParser::new();
        let input = b"@r\nAC\n+\n1\r";
        let mut state = ReadingState::new();
        assert!(matches!(
            parser.parse_chunk(input, &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        let Ok(ParsingStep::Complete(ParsedRecord { parts, consumed })) =
            parser.parse_eof(input, &mut state)
        else {
            panic!("EOF must complete the nonempty quality line");
        };
        assert_eq!(consumed, input.len());
        assert_eq!(&input[parts.quality], b"1\r");
        assert_eq!((state.line_start, state.scanned, state.offset), (0, 0, 4));
    }

    #[test]
    fn empty_eof_does_not_add_a_line() {
        let parser = RecordParser::new();
        let mut state = ReadingState::new();
        assert!(matches!(
            parser.parse_eof(b"", &mut state),
            Ok(ParsingStep::Eof)
        ));
        assert_eq!((state.line_start, state.scanned, state.offset), (0, 0, 0));
    }

    #[test]
    fn eof_does_not_invent_an_empty_quality_line() {
        let parser = RecordParser::new();
        let input = b"@r\n\n+\n";
        let mut state = ReadingState::new();
        assert!(matches!(
            parser.parse_chunk(input, &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        for _ in 0..2 {
            assert!(matches!(
                parser.parse_eof(input, &mut state),
                Err(ParseError::UnexpectedEof { line: 3, .. })
            ));
            assert_eq!(state.state, RecordState::Separator);
            assert_eq!(state.ranges.sequence, 3..3);
            assert_eq!((state.line_start, state.scanned, state.offset), (6, 6, 3));
        }
    }

    #[test]
    fn one_parser_can_advance_independent_input_states() {
        let parser = RecordParser::new();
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
        assert_eq!((first_state.line_start, first_state.offset), (3, 1));
        assert_eq!((second_state.line_start, second_state.offset), (5, 2));
        // Resume in the opposite order using the same parser.
        for (input, state, id) in [
            (second.as_slice(), &mut second_state, b"b"),
            (first.as_slice(), &mut first_state, b"a"),
        ] {
            let Ok(ParsingStep::Complete(ParsedRecord { parts, consumed })) =
                parser.parse_pending(input, state)
            else {
                panic!("expected a complete record");
            };
            assert_eq!(&input[parts.id], id);
            assert_eq!(consumed, input.len());
            assert_eq!(state.offset, 4);
        }
    }

    #[test]
    fn whitespace_is_skipped_only_between_records() {
        let parser = RecordParser::new();
        let input = b" \t\r\n@r\n \t\n+\n \t\n \r";
        let mut state = ReadingState::new();
        let Ok(ParsingStep::Skip { consumed }) = parser.parse_chunk(input, &mut state) else {
            panic!("expected leading whitespace to be skipped");
        };
        assert_eq!(consumed, 4);
        assert_eq!(state.offset, 1);
        let record = &input[consumed..];
        let Ok(ParsingStep::Complete(ParsedRecord { parts, consumed })) =
            parser.parse_chunk(record, &mut state)
        else {
            panic!("expected whitespace sequence and quality fields");
        };
        assert_eq!(&record[parts.sequence], b" \t");
        assert_eq!(&record[parts.quality], b" \t");
        assert_eq!(state.offset, 5);
        let tail = &record[consumed..];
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
            assert_eq!((state.line_start, state.scanned, state.offset), (0, 2, 5));
            assert_eq!(state.state, RecordState::Empty);
        }
    }

    #[test]
    fn errors_restore_ranges_for_retry_across_buffer_splits() {
        let parser = RecordParser::new();
        for (input, expected_line) in [
            (b"#r\n".as_slice(), 1),
            (b"@r\nAC\n-\n", 3),
            (b"@r\nA\n+\n12\n", 4),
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
                let mut diagnostic = None;
                for _ in 0..2 {
                    let result = parser.parse(input, &mut state);
                    let Err(error) = result else {
                        panic!("invalid input at split {split}");
                    };
                    assert_eq!(error.line(), expected_line);
                    assert_eq!(state.state, saved_stage);
                    assert_eq!(state.ranges, saved_ranges);
                    assert_eq!(
                        (state.line_start, state.scanned, state.offset),
                        saved_positions
                    );
                    if let Some(previous) = &diagnostic {
                        assert_eq!(&error.to_string(), previous);
                    }
                    diagnostic = Some(error.to_string());
                    assert!(matches!(
                        (error, expected_line),
                        (ParseError::InvalidHead { .. }, 1)
                            | (ParseError::InvalidSep { .. }, 3)
                            | (
                                ParseError::UnequalLength {
                                    seq: 1,
                                    qual: 2,
                                    ..
                                },
                                4
                            )
                    ));
                }
            }
        }
    }

    #[test]
    fn failed_next_record_preserves_ranges_left_by_a_completed_record() {
        let parser = RecordParser::new();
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
            let Err(ParseError::InvalidSep { line, record }) =
                parser.parse_chunk(&input[consumed..], &mut state)
            else {
                panic!("the second record must fail on each attempt");
            };
            assert_eq!(line, 7);
            assert_eq!(record, "@next\nT\n-");
            assert_eq!(state.state, RecordState::Empty);
            assert_eq!(state.ranges, saved_ranges);
            assert_eq!((state.line_start, state.scanned, state.offset), (0, 0, 4));
        }
    }
}
