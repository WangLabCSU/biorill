use std::ops::Range;

use memchr::{memchr, memchr_iter, memmem};

use super::vo::{RecordLayout, SequenceEnds, Status};
use crate::error::{KrakenOutputParseError, KrakenOutputReadError};

const TAXID_MARKER: &[u8] = b"(taxid ";

/// Locate and validate one Kraken output line in the retained input.
pub(crate) struct KrakenOutputParser;

/// Input position and scan progress retained by the reader between refills.
#[derive(Default)]
pub(crate) struct ReadingState {
    // Number of consumed lines, including skipped blank lines.
    offset: usize,
    // Length of the retained prefix already searched for LF.
    scanned: usize,
}

impl ReadingState {
    #[inline]
    pub(crate) fn offset(&self) -> usize {
        self.offset
    }

    pub(crate) fn finish_line(&mut self) {
        self.offset += 1;
        self.scanned = 0;
    }
}

pub(crate) enum ParsingStep {
    // The reader commits a complete line after it accepts the requested representation.
    // consumed includes the line ending when one is present.
    Complete {
        consumed: usize,
        layout: RecordLayout,
    },
    NeedMore,
    Skip(usize),
    Eof,
}

impl KrakenOutputParser {
    pub(crate) fn parse(
        &self,
        buf: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, KrakenOutputReadError> {
        debug_assert!(state.scanned <= buf.len(), "pending buffer was shortened");
        // SAFETY: scanned is the length of the previous prefix, which the reader
        // retained across refills. The assertion checks it against this buffer.
        let tail = unsafe { buf.get_unchecked(state.scanned..) };
        let Some(pos) = memchr(b'\n', tail) else {
            state.scanned = buf.len();
            return Ok(ParsingStep::NeedMore);
        };
        let lf = state.scanned + pos;
        // SAFETY: memchr found LF in buf, and a nonzero index has a predecessor.
        let end = if lf > 0 && unsafe { *buf.get_unchecked(lf - 1) } == b'\r' {
            lf - 1
        } else {
            lf
        };
        let consumed = lf + 1;
        // SAFETY: end is the index of LF or of the CR immediately before it.
        let line = unsafe { buf.get_unchecked(..end) };
        if line.iter().all(u8::is_ascii_whitespace) {
            state.finish_line();
            return Ok(ParsingStep::Skip(consumed));
        }
        self.parse_line(line, consumed, state)
    }

    // Finish the retained line when a refill reaches EOF.
    pub(crate) fn parse_eof(
        &self,
        buf: &[u8],
        state: &mut ReadingState,
    ) -> Result<ParsingStep, KrakenOutputReadError> {
        // Keep an unterminated blank tail in case more input completes the line.
        if buf.iter().all(u8::is_ascii_whitespace) {
            return Ok(ParsingStep::Eof);
        }
        // Without LF, a trailing CR belongs to the hit list.
        self.parse_line(buf, buf.len(), state)
    }

    fn parse_line(
        &self,
        line: &[u8],
        consumed: usize,
        state: &mut ReadingState,
    ) -> Result<ParsingStep, KrakenOutputReadError> {
        let layout = Self::parse_layout(line).map_err(|source| KrakenOutputReadError::Parse {
            line: state.offset + 1,
            source,
        })?;
        Ok(ParsingStep::Complete { consumed, layout })
    }

    fn parse_layout(line: &[u8]) -> Result<RecordLayout, KrakenOutputParseError> {
        use KrakenOutputParseError::FieldCount;

        // Kraken writes five tab-separated columns for each read or read pair.
        // 1. Status: C for classified, U for unclassified.
        // 2. Sequence ID from the input FASTA or FASTQ header.
        // 3. Assigned taxonomy ID, or 0 for an unclassified read. With
        //    --use-names, this column also includes the name, e.g. Bacteria (taxid 2).
        // 4. Length in base pairs. For paired reads, 98|94 means the first mate
        //    is 98 bp long and the second mate is 94 bp long.
        // 5. Space-separated k-mer mappings in sequence order.
        let mut tabs = memchr_iter(b'\t', line);
        let status_end = tabs.next().ok_or(FieldCount)?;
        let seqid_end = tabs.next().ok_or(FieldCount)?;
        let taxon_end = tabs.next().ok_or(FieldCount)?;
        let length_end = tabs.next().ok_or(FieldCount)?;
        if tabs.next().is_some() {
            return Err(FieldCount);
        }
        let taxon_start = seqid_end + 1;
        // SAFETY: the four tab positions came from this line in strictly increasing
        // order. Even adjacent tabs give an in-bounds empty column.
        let (status, taxon, length) = unsafe {
            (
                line.get_unchecked(..status_end),
                line.get_unchecked(taxon_start..taxon_end),
                line.get_unchecked(taxon_end + 1..length_end),
            )
        };
        let status = match status {
            b"C" => Status::Classified,
            b"U" => Status::Unclassified,
            _ => return Err(KrakenOutputParseError::InvalidStatus),
        };
        let (taxid, term_end) = parse_taxon(&status, taxon)?;
        let read_length = SequenceEnds::parse(length)?;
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
        Ok(RecordLayout {
            status,
            seqid_end,
            taxid: taxon_start + taxid.start..taxon_start + taxid.end,
            term: term_end.map(|end| taxon_start..taxon_start + end),
            read_length,
            hits: length_end + 1..line.len(),
        })
    }
}

fn parse_taxon(
    status: &Status,
    taxon: &[u8],
) -> Result<(Range<usize>, Option<usize>), KrakenOutputParseError> {
    use KrakenOutputParseError::{InconsistentTaxid, InvalidTaxid};
    // A scientific name can itself contain parentheses or "(taxid ".
    let (range, term_end) = if let Some(named) = taxon.strip_suffix(b")") {
        let marker = memmem::rfind(named, TAXID_MARKER).ok_or(InvalidTaxid)?;
        // SAFETY: marker is a match in named. A nonzero marker has a preceding byte.
        let end = if marker > 0 && unsafe { *named.get_unchecked(marker - 1) } == b' ' {
            marker - 1
        } else {
            marker
        };
        (marker + TAXID_MARKER.len()..named.len(), Some(end))
    } else {
        (0..taxon.len(), None)
    };
    // SAFETY: rfind matched the entire marker inside named, a prefix of taxon.
    // The numeric form uses the entire taxon slice.
    let digits = unsafe { taxon.get_unchecked(range.clone()) };
    if digits.is_empty()
        // SAFETY: a multi-digit ID has a first byte.
        || (digits.len() > 1 && unsafe { *digits.get_unchecked(0) } == b'0')
        || !digits.iter().all(u8::is_ascii_digit)
    {
        return Err(InvalidTaxid);
    }
    if (status == &Status::Classified) != (digits != b"0") {
        return Err(InconsistentTaxid);
    }
    Ok((range, term_end))
}

#[cfg(test)]
mod tests {
    use super::{
        KrakenOutputParseError, KrakenOutputParser, KrakenOutputReadError, ParsingStep,
        ReadingState, SequenceEnds,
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
        let ParsingStep::Complete { consumed, layout } = parser.parse(buf, &mut state).unwrap()
        else {
            panic!("expected a complete record");
        };
        assert_eq!(consumed, 13);
        assert_eq!(layout.hits, 8..11);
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
                assert!(matches!(
                    parser.parse(buf, &mut state),
                    Err(KrakenOutputReadError::Parse {
                        line: 1,
                        source: KrakenOutputParseError::FieldCount
                    })
                ));
                assert_eq!(state.scanned, split);
                assert_eq!(state.offset(), 0);
            }
        }
    }

    #[test]
    fn empty_eof_does_not_count_a_line() {
        let mut state = ReadingState::default();
        assert!(matches!(
            KrakenOutputParser.parse_eof(b"", &mut state),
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
            let ParsingStep::Complete { consumed, layout } =
                KrakenOutputParser.parse(line, &mut state).unwrap()
            else {
                panic!("expected a complete record at split {split}");
            };
            assert_eq!(consumed, line.len());
            assert_eq!(&line[2..layout.seqid_end], b"r\xff");
            assert_eq!(&line[layout.taxid], b"562");
            assert_eq!(&line[layout.term.unwrap()], b"name (taxid 1)");
            assert_eq!(layout.read_length, SequenceEnds::Paired(7, u64::MAX));
            assert_eq!(&line[layout.hits], b"0:Q");
        }
    }

    #[test]
    fn malformed_columns_report_the_reason() {
        use KrakenOutputParseError::*;
        for (line, expected) in [
            (b"C\tr\t2\t12".as_slice(), FieldCount),
            (b"C\tr\t2\t12\t2:1\textra", FieldCount),
            (b"?\tr\t2\t12\t2:1", InvalidStatus),
            (b"C\tr\tname (taxid 2x)\t12\t2:1", InvalidTaxid),
            (b"U\tr\t2\t12\t2:1", InconsistentTaxid),
            (b"C\tr\t0\t12\t0:1", InconsistentTaxid),
            (b"C\tr\t2\t12|\t2:1", InvalidLength),
            (b"C\tr\t2\t12|1|2\t2:1", InvalidLength),
            (b"C\tr\t2\t18446744073709551616\t2:1", InvalidLength),
        ] {
            let mut state = ReadingState::default();
            let Err(KrakenOutputReadError::Parse {
                line: number,
                source,
            }) = KrakenOutputParser.parse_eof(line, &mut state)
            else {
                panic!("expected an invalid record");
            };
            assert_eq!(source, expected);
            assert_eq!(number, 1);
        }
    }
}
