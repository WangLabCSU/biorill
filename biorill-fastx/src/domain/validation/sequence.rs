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
    fn multiple_errors_are_reported_in_input_order() {
        let positions = [0, 15, 16, 31, 32, 63, 64, 127, 128];
        for &first in &positions {
            for &second in positions.iter().filter(|&&index| index > first) {
                for a in [0, b'!', b'?', 127, 128, 255] {
                    for b in [0, b'!', b'?', 127, 128, 255] {
                        let mut sequence = [b'A'; 129];
                        sequence[first] = a;
                        sequence[second] = b;
                        assert_eq!(check_sequence(&sequence), Some(first));
                    }
                }
            }
        }
    }
}
