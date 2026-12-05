use std::sync::LazyLock;

use bytesetscan::shufti::Shufti;
use memchr::{memchr, memchr2, memmem};

use super::quality;
use crate::error::{FastaError, FastqError, FormatError};

const IUPAC_NUCLEOBASES: &[u8] = b"ACGTURYSWKMBDHVN";

#[inline(always)]
pub(crate) fn check_single_line(field: &'static str, bytes: &[u8]) -> Result<(), FormatError> {
    if let Some(index) = memchr(b'\n', bytes) {
        return Err(FormatError::UnexpectedLineFeed { field, index });
    }
    if let Some(index) = trailing_cr_index(bytes) {
        return Err(FormatError::TrailingCarriageReturn { field, index });
    }
    Ok(())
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
        if let Some(index) = trailing_cr_index(seqid) {
            return Err(FormatError::TrailingCarriageReturn {
                field: "seqid",
                index,
            });
        }
    }
    Ok(())
}

#[inline(always)]
pub(crate) fn check_sequence(sequence: &[u8]) -> Result<(), FastqError> {
    static IUPAC_SHUFTI: LazyLock<Shufti> = LazyLock::new(|| {
        Shufti::with_case(true, IUPAC_NUCLEOBASES)
            .expect("IUPAC alphabet fits in Shufti's ASCII groups")
    });
    if let Some(index) = IUPAC_SHUFTI.mismatch(sequence) {
        // SAFETY: mismatch returned the index of a byte in this slice.
        let byte = unsafe { *sequence.get_unchecked(index) };
        return Err(FastqError::Sequence { index, byte });
    }
    Ok(())
}

#[inline(always)]
pub(crate) fn check_fasta_sequence_format(sequence: &[u8]) -> Result<(), FormatError> {
    if let Some(index) = find_header_marker(sequence) {
        return Err(FormatError::UnexpectedGt {
            field: "sequence",
            index,
        });
    }
    if let Some(index) = trailing_cr_index(sequence) {
        return Err(FormatError::TrailingCarriageReturn {
            field: "sequence",
            index,
        });
    }
    Ok(())
}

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
fn trailing_cr_index(bytes: &[u8]) -> Option<usize> {
    if bytes.last() == Some(&b'\r') {
        Some(bytes.len() - 1)
    } else {
        None
    }
}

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

#[inline(always)]
pub(crate) fn check_quality(quality: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = quality::check_quality(quality) {
        // SAFETY: the scan returned the index of a byte in this slice.
        let byte = unsafe { *quality.get_unchecked(index) };
        return Err(FastqError::Quality { index, byte });
    }
    Ok(())
}

#[inline(always)]
pub(crate) fn validate_lengths(sequence_len: usize, quality_len: usize) -> Result<(), FormatError> {
    if sequence_len != quality_len {
        return Err(FormatError::LengthMismatch {
            sequence_len,
            quality_len,
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{check_fasta_sequence, check_fasta_sequence_format, check_sequence};

    use crate::error::{FastaError, FastqError, FormatError};

    #[test]
    fn every_byte_matches_iupac_across_vector_boundaries() {
        const IUPAC: &[u8] = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn";
        for length in [0, 1, 15, 16, 17, 31, 32, 33, 63, 64, 65, 150] {
            let mut sequence: Vec<u8> = IUPAC.iter().copied().cycle().take(length).collect();
            assert!(check_sequence(&sequence).is_ok());
            for index in 0..length {
                let original = sequence[index];
                for byte in 0..=u8::MAX {
                    sequence[index] = byte;
                    let expected = if IUPAC.contains(&byte) {
                        Ok(())
                    } else {
                        Err(FastqError::Sequence { index, byte })
                    };
                    assert_eq!(check_sequence(&sequence), expected, "{index}: {byte}");
                }
                sequence[index] = original;
            }
        }
    }

    #[test]
    fn overlapping_errors_report_the_first_position_across_block_boundaries() {
        let alphabet = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn";
        for length in [0, 1, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65, 500] {
            let mut sequence: Vec<u8> = alphabet.iter().copied().cycle().take(length).collect();
            assert!(check_sequence(&sequence).is_ok());
            for position in 0..length {
                sequence[length - 1] = b'x';
                sequence[position] = b'?';
                let error = check_sequence(&sequence).unwrap_err();
                assert_eq!(
                    error,
                    FastqError::Sequence {
                        index: position,
                        byte: b'?'
                    }
                );
                sequence[position] = alphabet[position % alphabet.len()];
                sequence[length - 1] = alphabet[(length - 1) % alphabet.len()];
            }
        }
    }

    #[test]
    fn wrapped_sequence_format_reports_the_first_marker_at_a_line_start() {
        assert!(matches!(
            check_fasta_sequence_format(b"A>B\r>C\r\nG>T\n\n>next"),
            Err(FormatError::UnexpectedGt {
                field: "sequence",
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
