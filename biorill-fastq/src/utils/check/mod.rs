use std::sync::LazyLock;

use bytesetscan::shufti::Shufti;
use memchr::{memchr, memchr2};

mod quality;

use crate::error::{FastqError, FormatError};
use crate::QualityEncoding;

const IUPAC_NUCLEOBASES: &[u8] = b"ACGTURYSWKMBDHVN";

#[inline(always)]
pub(crate) fn check_single_line(field: &'static str, bytes: &[u8]) -> Result<(), FormatError> {
    // Reject embedded '\n' first, then a trailing '\r' (which would merge with
    // the emitted '\n' into a CRLF line ending when written and re-read).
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
    // A space in `seqid` would split the ID on write; '\n' would break the header line.
    if let Some(index) = memchr2(b' ', b'\n', seqid) {
        // SAFETY: `memchr2` matched a byte inside `seqid`, so `index < seqid.len()`.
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
    // Check for trailing '\r' only when `description` is empty; otherwise a
    // space and the description follow `seqid`, keeping any '\r' interior.
    if description.is_empty() {
        return check_trailing_cr("seqid", seqid);
    }
    Ok(())
}

#[inline(always)]
pub(crate) fn check_sequence(sequence: &[u8]) -> Result<(), FastqError> {
    // Build the case-insensitive SIMD Shufti lookup table for IUPAC bases once.
    static IUPAC_SHUFTI: LazyLock<Shufti> = LazyLock::new(|| {
        Shufti::with_case(true, IUPAC_NUCLEOBASES)
            .expect("IUPAC alphabet fits in Shufti's ASCII groups")
    });
    if let Some(index) = IUPAC_SHUFTI.mismatch(sequence) {
        // SAFETY: `Shufti::mismatch` returned the index of a non-matching byte
        // in `sequence`, so `index < sequence.len()`.
        let byte = unsafe { *sequence.get_unchecked(index) };
        return Err(FastqError::Sequence { index, byte });
    }
    Ok(())
}

#[inline(always)]
pub(crate) fn check_quality(quality: &[u8], encoding: &QualityEncoding) -> Result<(), FastqError> {
    if let Some(index) = quality::check_quality(quality, encoding.zero()) {
        // SAFETY: `quality::check_quality` returned the index of an invalid byte
        // in `quality`, so `index < quality.len()`.
        let byte = unsafe { *quality.get_unchecked(index) };
        return Err(FastqError::Quality { index, byte });
    }
    Ok(())
}

#[inline(always)]
pub(crate) fn check_equal_seq_and_qual(
    sequence_len: usize,
    quality_len: usize,
) -> Result<(), FormatError> {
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
    use super::check_sequence;
    use crate::error::FastqError;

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
}
