use std::sync::LazyLock;

use bytesetscan::shufti::Shufti;
use memchr::{memchr, memchr2, memmem};

use crate::error::{FastaError, FormatError};

const IUPAC_NUCLEOBASES: &[u8] = b"ACGTURYSWKMBDHVN";

#[inline(always)]
pub(crate) fn check_single_line(field: &'static str, bytes: &[u8]) -> Result<(), FormatError> {
    if let Some(index) = memchr(b'\n', bytes) {
        return Err(FormatError::UnexpectedLineFeed { field, index });
    }
    check_trailing_cr(field, bytes)
}

#[inline(always)]
pub(crate) fn check_trailing_cr(field: &'static str, bytes: &[u8]) -> Result<(), FormatError> {
    if bytes.last() == Some(&b'\r') {
        Err(FormatError::TrailingCarriageReturn {
            field,
            index: bytes.len() - 1,
        })
    } else {
        Ok(())
    }
}

#[inline(always)]
pub(crate) fn check_seqid(seqid: &[u8], description: &[u8]) -> Result<(), FormatError> {
    // Scan for both forbidden bytes in one pass so we report whichever appears first.
    if let Some(index) = memchr2(b' ', b'\n', seqid) {
        // SAFETY: memchr2 found b' ' or b'\n' at `index`, so `index < seqid.len()`.
        if unsafe { *seqid.get_unchecked(index) } == b' ' {
            return Err(FormatError::UnexpectedSpace {
                field: "seqid",
                index,
            });
        }
        return Err(FormatError::UnexpectedLineFeed {
            field: "seqid",
            index,
        });
    }
    // When description is empty, seqid ends the header line, so a trailing '\r' is invalid.
    // With a nonempty description, a space follows seqid on output, so '\r' is not at line end.
    if description.is_empty() {
        return check_trailing_cr("seqid", seqid);
    }
    Ok(())
}

#[inline(always)]
pub(crate) fn check_seq(sequence: &[u8]) -> Result<(), FormatError> {
    if let Some(index) = find_header_marker(sequence) {
        return Err(FormatError::UnexpectedGt {
            field: "seq",
            index,
        });
    }
    check_trailing_cr("seq", sequence)
}

#[inline(always)]
fn find_header_marker(sequence: &[u8]) -> Option<usize> {
    // Fast path: most valid sequences contain no '>' at all, so a single-byte scan exits early.
    let first = memchr(b'>', sequence)?;
    // A '>' at index 0 or right after '\n' starts a new header line.
    // SAFETY: memchr found b'>' at `first`, so `first < sequence.len()`;
    // when `first > 0`, `first - 1 < sequence.len()`.
    if first == 0 || unsafe { *sequence.get_unchecked(first - 1) } == b'\n' {
        return Some(first);
    }

    // The first '>' is mid-line (not at index 0 and not after '\n'). Any later '>'
    // starts a header only if preceded by '\n' (e.g. `b"A>B\n>next"`).
    static LINE_MARKER: LazyLock<memmem::Finder<'static>> =
        LazyLock::new(|| memmem::Finder::new(b"\n>"));
    let start = first + 1;
    // SAFETY: `first < sequence.len()`, so `start = first + 1 <= sequence.len()`.
    let tail = unsafe { sequence.get_unchecked(start..) };
    // `pair` indexes the '\n' in `tail`, so `+ 1` points at the offending '>'.
    LINE_MARKER.find(tail).map(|pair| start + pair + 1)
}

#[inline(always)]
pub(crate) fn check_sequence(sequence: &[u8]) -> Result<(), FastaError> {
    static IUPAC_WITH_LF: LazyLock<Shufti> = LazyLock::new(|| {
        let mut alphabet = [b'\n'; IUPAC_NUCLEOBASES.len() + 1];
        alphabet[1..].copy_from_slice(IUPAC_NUCLEOBASES);
        Shufti::with_case(true, &alphabet)
            .expect("IUPAC nucleotides and LF fit in Shufti's ASCII groups")
    });

    // `IUPAC_WITH_LF` allows IUPAC bases and '\n' but not '\r'. On each mismatch,
    // accept a `\r\n` pair and skip past it; reject a bare '\r' or any other byte.
    let matcher = &*IUPAC_WITH_LF;
    let mut offset = 0;
    loop {
        // SAFETY: `offset` starts at 0 and only advances by `index + 2` after confirming
        // `bytes[index..index + 2] == b"\r\n"`, so `offset <= sequence.len()`.
        let bytes = unsafe { sequence.get_unchecked(offset..) };
        let Some(index) = matcher.mismatch(bytes) else {
            return Ok(());
        };
        // A mismatch is valid only if it begins a CRLF (`\r\n`) line ending;
        // a bare '\r' (e.g. `b"AC\r"` or `b"AC\r\r\n"`) or any other byte fails.
        if bytes.get(index..index + 2) != Some(b"\r\n") {
            // SAFETY: `matcher.mismatch` found a mismatched byte in `bytes`, so `index < bytes.len()`.
            let byte = unsafe { *bytes.get_unchecked(index) };
            return Err(FastaError::Sequence {
                index: offset + index,
                byte,
            });
        }
        // Skip past the verified `\r\n` pair and resume scanning.
        offset += index + 2;
    }
}

#[cfg(test)]
mod tests {
    use super::{check_seq, check_sequence};
    use crate::error::{FastaError, FormatError};

    #[test]
    fn wrapped_sequence_format_reports_the_first_marker_at_a_line_start() {
        assert!(matches!(
            check_seq(b"A>B\r>C\r\nG>T\n\n>next"),
            Err(FormatError::UnexpectedGt {
                field: "seq",
                index: 13
            })
        ));
    }

    #[test]
    fn wrapped_nucleotide_check_reports_the_first_invalid_byte_after_many_lf_lines() {
        let mut sequence = b"acgturyswkmbdhvn\n".repeat(16);
        sequence.extend_from_slice(b"*X");
        let error = check_sequence(&sequence).unwrap_err();
        assert_eq!(
            error,
            FastaError::Sequence {
                index: 272,
                byte: b'*'
            }
        );
    }

    #[test]
    fn wrapped_nucleotide_check_rejects_a_literal_carriage_return() {
        for (sequence, expected) in [
            (b"AC\nGU\r".as_slice(), 5),
            (b"AC\r\nGU\rA", 6),
            (b"AC\r\nGU\r", 6),
            (b"AC\nGU\r\r\n", 5),
        ] {
            let error = check_sequence(sequence).unwrap_err();
            assert_eq!(
                error,
                FastaError::Sequence {
                    index: expected,
                    byte: b'\r'
                }
            );
        }
    }

    #[test]
    fn sequence_error_offset_includes_crlf_and_blank_lines() {
        let error = check_sequence(b"AC\r\n\nG*\nX").unwrap_err();
        assert_eq!(
            error,
            FastaError::Sequence {
                index: 6,
                byte: b'*'
            }
        );
    }

    #[test]
    fn consecutive_crlf_endings_are_accepted() {
        assert!(check_sequence(b"acgu\r\n\r\nN\r\n").is_ok());
    }
}
