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
    if let Some(index) = memchr2(b' ', b'\n', seqid) {
        // SAFETY: memchr2 found a space or a line feed at this index.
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
    if description.is_empty() {
        return check_trailing_cr("seqid", seqid);
    }
    Ok(())
}

#[inline(always)]
pub(crate) fn check_fasta_seq(sequence: &[u8]) -> Result<(), FormatError> {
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
    let first = memchr(b'>', sequence)?;
    // SAFETY: when first is nonzero, it has a preceding byte in sequence.
    if first == 0 || unsafe { *sequence.get_unchecked(first - 1) } == b'\n' {
        return Some(first);
    }

    // The first marker is inline. A later '>' starts a header only if it follows LF.
    static LINE_MARKER: LazyLock<memmem::Finder<'static>> =
        LazyLock::new(|| memmem::Finder::new(b"\n>"));
    let start = first + 1;
    // SAFETY: memchr found first in sequence, so start is at most its length.
    let tail = unsafe { sequence.get_unchecked(start..) };
    LINE_MARKER.find(tail).map(|pair| start + pair + 1)
}

#[inline(always)]
pub(crate) fn check_fasta_sequence(sequence: &[u8]) -> Result<(), FastaError> {
    static IUPAC_WITH_LF: LazyLock<Shufti> = LazyLock::new(|| {
        let mut alphabet = [b'\n'; IUPAC_NUCLEOBASES.len() + 1];
        alphabet[1..].copy_from_slice(IUPAC_NUCLEOBASES);
        Shufti::with_case(true, &alphabet)
            .expect("IUPAC nucleotides and LF fit in Shufti's ASCII groups")
    });

    let matcher = &*IUPAC_WITH_LF;
    let mut offset = 0;
    loop {
        // SAFETY: offset starts at zero and advances only past a CRLF in sequence.
        let bytes = unsafe { sequence.get_unchecked(offset..) };
        let Some(index) = matcher.mismatch(bytes) else {
            return Ok(());
        };
        if bytes.get(index..index + 2) != Some(b"\r\n") {
            // SAFETY: mismatch returned the index of a byte in this suffix.
            let byte = unsafe { *bytes.get_unchecked(index) };
            return Err(FastaError::Sequence {
                index: offset + index,
                byte,
            });
        }
        offset += index + 2;
    }
}

#[cfg(test)]
mod tests {
    use super::{check_fasta_seq, check_fasta_sequence};
    use crate::error::{FastaError, FormatError};

    #[test]
    fn wrapped_sequence_format_reports_the_first_marker_at_a_line_start() {
        assert!(matches!(
            check_fasta_seq(b"A>B\r>C\r\nG>T\n\n>next"),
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
        let error = check_fasta_sequence(&sequence).unwrap_err();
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
            let error = check_fasta_sequence(sequence).unwrap_err();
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
        let error = check_fasta_sequence(b"AC\r\n\nG*\nX").unwrap_err();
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
        assert!(check_fasta_sequence(b"acgu\r\n\r\nN\r\n").is_ok());
    }
}
