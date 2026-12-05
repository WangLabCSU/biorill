use memchr::{memchr, memchr_iter};

use super::line_contents;
use crate::error::FastaParseError;

#[derive(Default)]
pub(crate) struct FastaParser {
    // All positions are relative to the retained record. A refill can move its
    // bytes in memory, but appends after `scanned`.
    scanned: usize,
    // Set together when a header is accepted, before scanning its sequence.
    header_end: usize,
    sequence_start: Option<usize>,
}

pub(crate) enum ParsingStep {
    NeedMore,
    Skip(usize),
    Complete {
        len: usize,
        header_end: usize,
        sequence_start: usize,
    },
}

impl FastaParser {
    pub(crate) fn parse(
        &mut self,
        buf: &[u8],
        eof: bool,
        byte_offset: u64,
    ) -> Result<ParsingStep, FastaParseError> {
        let sequence_start = if let Some(start) = self.sequence_start {
            start
        } else {
            let end = match memchr(b'\n', &buf[self.scanned..]) {
                Some(pos) => self.scanned + pos + 1,
                None if !eof => {
                    self.scanned = buf.len();
                    return Ok(ParsingStep::NeedMore);
                }
                None => buf.len(),
            };

            let line = line_contents(&buf[..end]);
            if !line.starts_with(b">") {
                if line.iter().all(u8::is_ascii_whitespace) {
                    self.scanned = 0;
                    return Ok(ParsingStep::Skip(end));
                }
                return Err(FastaParseError::new(
                    byte_offset,
                    String::from_utf8_lossy(line).into_owned(),
                ));
            }
            self.header_end = line.len();
            self.sequence_start = Some(end);
            self.scanned = end;
            end
        };

        for pos in memchr_iter(b'>', &buf[self.scanned..]) {
            let pos = self.scanned + pos;
            // The header precedes every candidate. Its preceding byte is retained
            // even when the marker is the first byte received after a refill.
            if buf[pos - 1] == b'\n' {
                return Ok(self.complete(pos, sequence_start));
            }
        }
        if eof {
            Ok(self.complete(buf.len(), sequence_start))
        } else {
            self.scanned = buf.len();
            Ok(ParsingStep::NeedMore)
        }
    }

    fn complete(&mut self, len: usize, sequence_start: usize) -> ParsingStep {
        self.scanned = 0;
        self.sequence_start = None;
        ParsingStep::Complete {
            len,
            header_end: self.header_end,
            sequence_start,
        }
    }
}
