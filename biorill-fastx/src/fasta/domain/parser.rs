use memchr::memchr;

use super::line_contents;
use crate::fasta::error::FastaReadError;

#[derive(Default)]
pub(crate) struct FastaParser {
    // All positions are relative to the retained record. A refill can move its
    // bytes in memory, but appends after `scanned`.
    scanned: usize,
    line_start: usize,
    sequence_start: Option<usize>,
    lines: usize,
}

pub(crate) enum ParsingStep {
    NeedMore,
    Skip(usize),
    Complete { len: usize, sequence_start: usize },
    Eof,
}

impl FastaParser {
    pub(crate) fn offset(&self) -> usize {
        self.lines
    }

    pub(crate) fn parse(&mut self, buf: &[u8], eof: bool) -> Result<ParsingStep, FastaReadError> {
        loop {
            // A '>' at the start of the next line completes the previous record
            // immediately, even if only the marker has arrived in this fill.
            if let Some(sequence_start) = self.sequence_start {
                if self.scanned == self.line_start && buf.get(self.line_start) == Some(&b'>') {
                    return Ok(self.complete(self.line_start, sequence_start));
                }
            }

            let end = match memchr(b'\n', &buf[self.scanned..]) {
                Some(pos) => self.scanned + pos + 1,
                None if !eof => {
                    self.scanned = buf.len();
                    return Ok(ParsingStep::NeedMore);
                }
                None if self.line_start == buf.len() => {
                    return Ok(match self.sequence_start {
                        Some(start) => self.complete(buf.len(), start),
                        None => ParsingStep::Eof,
                    });
                }
                None => buf.len(),
            };

            if self.sequence_start.is_none() {
                let line = line_contents(&buf[..end]);
                if !line.starts_with(b">") {
                    if line.iter().all(u8::is_ascii_whitespace) {
                        self.scanned = 0;
                        self.lines += 1;
                        return Ok(ParsingStep::Skip(end));
                    }
                    return Err(FastaReadError::InvalidHeader {
                        line: self.lines + 1,
                        text: String::from_utf8_lossy(line).into_owned(),
                    });
                }
                self.sequence_start = Some(end);
            }
            self.lines += 1;
            self.scanned = end;
            self.line_start = end;
        }
    }

    fn complete(&mut self, len: usize, sequence_start: usize) -> ParsingStep {
        self.scanned = 0;
        self.line_start = 0;
        self.sequence_start = None;
        ParsingStep::Complete {
            len,
            sequence_start,
        }
    }
}
