use memchr::{memchr, memchr_iter};
use stringbytes::AsBytes;

use super::vo::{KrakenOutputEntry, RecordLayout};
use crate::output::error::{KrakenOutputParseError, KrakenOutputReadError};

/// Locates the five columns of a Kraken output line.
pub(crate) struct KrakenOutputParser;

/// Input position and scan progress retained by the reader between refills.
#[derive(Default)]
pub(crate) struct ReadingState {
    // Absolute byte offset of the first byte in the retained buffer.
    offset: u64,
    // Length of the retained prefix already searched for LF.
    scanned: usize,
}

impl ReadingState {
    #[inline]
    pub(crate) fn offset(&self) -> u64 {
        self.offset
    }

    pub(crate) fn advanced(&self, len: usize) -> Result<Self, KrakenOutputReadError> {
        let offset = self
            .offset
            .checked_add(len as u64)
            .ok_or(KrakenOutputReadError::OffsetOverflow)?;
        Ok(Self { offset, scanned: 0 })
    }
}

pub(crate) enum ParsingStep {
    Complete(ParsedRecord),
    NeedMore,
    Skip(usize),
    Eof,
}

// Only the parser creates this result. The reader can choose storage without
// reconstructing column boundaries or separating them from their record extent.
pub(crate) struct ParsedRecord {
    // Includes the line ending when one is present.
    consumed: usize,
    layout: RecordLayout,
}

impl KrakenOutputParser {
    // Scans `buf` from `state.scanned` for the next complete line, skipping whitespace-only lines.
    // On `NeedMore`, the caller must keep the pending bytes in `buf` and append new input.
    pub(crate) fn parse(
        &self,
        buf: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, KrakenOutputParseError> {
        debug_assert!(state.scanned <= buf.len(), "pending buffer was shortened");
        // SAFETY: `state.scanned <= buf.len()` because the reader keeps pending bytes
        // across refills (asserted above).
        let tail = unsafe { buf.get_unchecked(state.scanned..) };
        let Some(pos) = memchr(b'\n', tail) else {
            // No '\n' in the newly read bytes yet; resume from `buf.len()` after refill.
            state.scanned = buf.len();
            return Ok(ParsingStep::NeedMore);
        };
        let lf = state.scanned + pos;
        let consumed = lf + 1;
        // Strip a preceding '\r' for CRLF endings (`\r\n`), even if '\r' and '\n' arrived in different refills.
        // SAFETY: `memchr` found '\n' at `pos` in `buf[state.scanned..]`, so `lf < buf.len()`;
        // checking `lf > 0` guarantees `lf - 1 < buf.len()`.
        let end = if lf > 0 && unsafe { *buf.get_unchecked(lf - 1) } == b'\r' {
            lf - 1
        } else {
            lf
        };
        // SAFETY: `end <= lf < buf.len()`, so `..end` is in bounds.
        let line = unsafe { buf.get_unchecked(..end) };
        // Skip blank / whitespace-only lines between records.
        if line.iter().all(u8::is_ascii_whitespace) {
            return Ok(ParsingStep::Skip(consumed));
        }
        self.parse_line(line, consumed, state)
            .map(ParsingStep::Complete)
    }

    /// Finishes parsing the remaining buffered bytes after the reader hits EOF.
    pub(crate) fn parse_eof(
        &self,
        buf: &[u8],
        state: &ReadingState,
    ) -> Result<ParsingStep, KrakenOutputParseError> {
        // Called after `parse` returned `NeedMore` and a refill returned 0 bytes, so `buf` has no '\n'.
        // Both an empty buffer (`all` is true on empty slices) and a trailing whitespace-only line
        // return `Eof` without consuming those bytes, so appended input can still complete the line.
        if buf.iter().all(u8::is_ascii_whitespace) {
            return Ok(ParsingStep::Eof);
        }
        // Parse the final record without a trailing newline (e.g. `b"U\tr1\t0\t10\t0:0"`).
        self.parse_line(buf, buf.len(), state)
            .map(ParsingStep::Complete)
    }

    fn parse_line(
        &self,
        line: &[u8],
        consumed: usize,
        state: &ReadingState,
    ) -> Result<ParsedRecord, KrakenOutputParseError> {
        let layout = Self::parse_layout(line)
            .ok_or_else(|| KrakenOutputParseError::new(state.offset, line))?;
        Ok(ParsedRecord { consumed, layout })
    }

    fn parse_layout(line: &[u8]) -> Option<RecordLayout> {
        // Kraken writes five tab-separated columns for each read or read pair.
        // 1. Status: C for classified, U for unclassified.
        // 2. Sequence ID from the input FASTA or FASTQ header.
        // 3. Assigned taxonomy ID, or 0 for an unclassified read. With
        //    --use-names, this column also includes the name, e.g. Bacteria (taxid 2).
        // 4. Length in base pairs. For paired reads, 98|94 means the first mate
        //    is 98 bp long and the second mate is 94 bp long.
        // 5. Space-separated k-mer mappings in sequence order.
        // Locate exactly four '\t' delimiters separating the five columns.
        // Fewer than 4 tabs (`?`) or a 5th tab (`is_some()`) means a malformed line.
        let mut tabs = memchr_iter(b'\t', line);
        let status_end = tabs.next()?;
        let seqid_end = tabs.next()?;
        let taxon_end = tabs.next()?;
        let length_end = tabs.next()?;
        if tabs.next().is_some() {
            return None;
        }
        // Each count gives the number of consecutive k-mers with the same mapping.
        // Read the hit list "562:13 561:4 A:31 0:1 562:3" from left to right:
        //
        // Token    Meaning
        // 562:13   The first 13 k-mers map to taxon 562.
        // 561:4    The next 4 map to taxon 561.
        // A:31     The next 31 contain an ambiguous nucleotide.
        // 0:1      The next k-mer has no database hit.
        // 562:3    The final 3 map to taxon 562.
        //
        // Only the space-delimited |:| token separates mates. A translated search
        // against a protein database uses -:- to separate the six reading frames
        // of each sequence, so those markers stay with their mate. In quick mode
        // Kraken emits a single result such as 562:Q for the whole read or pair,
        // without a k-mer count or a mate separator.
        // https://github.com/DerrickWood/kraken2/wiki/Manual#standard-kraken-output-format
        // Retain this column as written. Splitting mates and decoding individual
        // runs are separate operations requested by the caller.
        Some(RecordLayout {
            status_end,
            seqid_end,
            taxon_end,
            length_end,
            hitlist_end: line.len(),
        })
    }
}

impl ParsedRecord {
    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.consumed
    }

    /// Wraps the parsed line's buffer in a [`KrakenOutputEntry`] without copying.
    ///
    /// # Safety
    /// `buf.as_bytes()` must equal the exact `0..self.len()` prefix from which
    /// this `ParsedRecord` was parsed.
    #[inline]
    pub(crate) unsafe fn into_entry<T: AsBytes>(self, buf: T) -> KrakenOutputEntry<T> {
        // SAFETY: `parse_layout` verified 4 tabs in `buf[..hitlist_end]` so
        // `status_end < seqid_end < taxon_end < length_end < hitlist_end <= self.len()`,
        // and the caller guarantees `buf.as_bytes()` holds those exact `self.len()` bytes.
        unsafe { KrakenOutputEntry::from_parsed(buf, self.layout) }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        KrakenOutputParser, KrakenOutputReadError, ParsedRecord, ParsingStep, ReadingState,
    };

    #[test]
    fn complete_line_awaits_acceptance_and_ends_at_its_newline() {
        let parser = KrakenOutputParser;
        let mut state = ReadingState::default();
        let buf = b"U\tr\t0\t1\t0:Q\r\nC\t";
        assert!(matches!(
            parser.parse(&buf[..8], &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        assert_eq!(state.offset(), 0);
        let ParsingStep::Complete(ParsedRecord { consumed, layout }) =
            parser.parse(buf, &mut state).unwrap()
        else {
            panic!("expected a complete record");
        };
        assert_eq!(consumed, 13);
        assert_eq!(layout.length_end, 7);
        assert_eq!(layout.hitlist_end, 11);
        assert_eq!(state.offset(), 0);
    }

    #[test]
    fn a_rejected_line_keeps_its_scan_position_for_retry() {
        let parser = KrakenOutputParser;
        let buf = b"bad\r\nU\tr\t0\t1\t0:Q\n";
        for split in 0..5 {
            let mut state = ReadingState::default();
            assert!(matches!(
                parser.parse(&buf[..split], &mut state),
                Ok(ParsingStep::NeedMore)
            ));
            for _ in 0..2 {
                let Err(error) = parser.parse(buf, &mut state) else {
                    panic!("expected a column-count error");
                };
                assert_eq!(error.record(), "bad");
                assert_eq!(error.offset(), 0);
                assert_eq!(state.scanned, split);
                assert_eq!(state.offset(), 0);
            }
        }
    }

    #[test]
    fn empty_eof_does_not_advance_the_offset() {
        let state = ReadingState::default();
        assert!(matches!(
            KrakenOutputParser.parse_eof(b"", &state),
            Ok(ParsingStep::Eof)
        ));
        assert_eq!(state.offset(), 0);
    }

    #[test]
    fn every_buffer_split_yields_the_same_layout_for_a_named_pair() {
        let line = b"C\tr\xff\tname (taxid 1) (taxid 562)\t007|18446744073709551615\t0:Q\r\n";
        for split in 0..line.len() {
            let mut state = ReadingState::default();
            assert!(matches!(
                KrakenOutputParser.parse(&line[..split], &mut state),
                Ok(ParsingStep::NeedMore)
            ));
            let ParsingStep::Complete(ParsedRecord { consumed, layout }) =
                KrakenOutputParser.parse(line, &mut state).unwrap()
            else {
                panic!("expected a complete record at split {split}");
            };
            assert_eq!(consumed, line.len());
            assert_eq!(&line[..layout.status_end], b"C");
            assert_eq!(&line[layout.status_end + 1..layout.seqid_end], b"r\xff");
            assert_eq!(
                &line[layout.seqid_end + 1..layout.taxon_end],
                b"name (taxid 1) (taxid 562)"
            );
            assert_eq!(
                &line[layout.taxon_end + 1..layout.length_end],
                b"007|18446744073709551615"
            );
            assert_eq!(&line[layout.length_end + 1..layout.hitlist_end], b"0:Q");
            assert_eq!(&line[layout.hitlist_end..consumed], b"\r\n");
        }
    }

    #[test]
    fn missing_and_extra_columns_report_the_unterminated_record() {
        for record in ["C\tr\t2\t12", "C\tr\t2\t12\t2:1\textra\r"] {
            let state = ReadingState::default();
            let Err(error) = KrakenOutputParser.parse_eof(record.as_bytes(), &state) else {
                panic!("expected a column-count error");
            };
            assert_eq!(error.record(), record);
            assert_eq!(error.offset(), 0);
        }
    }

    #[test]
    fn offset_overflow_keeps_the_scan_position_for_retry() {
        let mut state = ReadingState {
            offset: u64::MAX - 1,
            scanned: 0,
        };
        state = state.advanced(1).unwrap();
        let input = b"U\tr\t0\t1\t0:Q";
        assert!(matches!(
            KrakenOutputParser.parse(input, &mut state),
            Ok(ParsingStep::NeedMore)
        ));
        for _ in 0..2 {
            let Ok(ParsingStep::Complete(ParsedRecord { consumed, .. })) =
                KrakenOutputParser.parse_eof(input, &state)
            else {
                panic!("expected a complete record");
            };
            assert!(matches!(
                state.advanced(consumed),
                Err(KrakenOutputReadError::OffsetOverflow)
            ));
            assert_eq!((state.offset(), state.scanned), (u64::MAX, input.len()));
        }
    }
}
