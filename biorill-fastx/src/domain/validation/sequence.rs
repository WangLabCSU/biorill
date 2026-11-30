use std::sync::LazyLock;

use bytesetscan::shufti::Shufti;

#[inline]
pub(in crate::domain) fn check_sequence(sequence: &[u8]) -> Option<usize> {
    static IUPAC_SHUFTI: LazyLock<Shufti> = LazyLock::new(|| {
        Shufti::with_case(true, b"ACGTURYSWKMBDHVN")
            .expect("IUPAC alphabet fits in Shufti's ASCII groups")
    });
    IUPAC_SHUFTI.mismatch(sequence)
}

#[cfg(test)]
mod tests {
    use super::check_sequence;

    #[test]
    fn every_byte_matches_iupac_across_vector_boundaries() {
        const IUPAC: &[u8] = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn";
        for length in [0, 1, 15, 16, 17, 31, 32, 33, 63, 64, 65, 150] {
            let mut sequence: Vec<u8> = IUPAC.iter().copied().cycle().take(length).collect();
            assert_eq!(check_sequence(&sequence), None);
            for index in 0..length {
                let original = sequence[index];
                for byte in 0..=u8::MAX {
                    sequence[index] = byte;
                    let expected = (!IUPAC.contains(&byte)).then_some(index);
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
            assert_eq!(check_sequence(&sequence), None);
            for position in 0..length {
                sequence[length - 1] = b'x';
                sequence[position] = b'?';
                assert_eq!(check_sequence(&sequence), Some(position));
                sequence[position] = alphabet[position % alphabet.len()];
                sequence[length - 1] = alphabet[(length - 1) % alphabet.len()];
            }
        }
    }
}
