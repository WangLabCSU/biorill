use std::arch::arm::*;

// A lane is one element of a SIMD value. These checks use sixteen byte lanes.
// NEON intrinsic lane numbers do not always follow memory order: loading
// ABCDEFGHIJKLMNOP and extracting lane 0 with vgetq_lane_u8::<0> gives A on
// little-endian targets, but P on big-endian targets.
// For these NEON names, 'q' means 128 bits (16 bytes); the corresponding forms
// without 'q' use 64 bits (8 bytes). A u32 lane holds four bytes.
//
// All byte diagrams below follow increasing memory addresses. The classifier
// loads INDICES = [0, 1, ..., 15] in the same way as the data, pairing each
// byte with its offset in the loaded block on either endian target.

/// # Safety
/// The CPU and operating system must support ARMv7 NEON or later.
#[inline]
#[target_feature(enable = "neon")]
pub(super) unsafe fn neon(quality: &[u8], zero: u8) -> Option<usize> {
    let len = quality.len();
    if len < 4 {
        return super::check_quality_fallback(quality, zero);
    }

    let ptr = quality.as_ptr();
    // vdupq_n_u8 repeats one scalar byte in all sixteen lanes:
    // for Phred+33, lower = [33, 33, ...] and max = [93, 93, ...]. The classifier
    // subtracts the lower bound before comparing against max.
    let lower = vdupq_n_u8(zero);
    let max = vdupq_n_u8(b'~' - zero);

    if len < 8 {
        let last = len - 4;
        // Read each end as one native-order u32: exactly four bytes per read.
        // No numeric conversion of individual bytes is performed.
        // SAFETY: 4 <= len < 8, so both four-byte reads stay inside quality.
        // read_unaligned accepts the byte alignment of the input slice.
        let prefix = unsafe { ptr.cast::<u32>().read_unaligned() };
        // SAFETY: last is len - 4, leaving 4 bytes for the unaligned load.
        let suffix = unsafe { ptr.add(last).cast::<u32>().read_unaligned() };
        // Reading a native-order u32 and storing it in an array restores its
        // original four bytes on both little- and big-endian targets. For
        // input ABCDEFG, the array's bytes are [A B C D | D E F G | 8 zeros].
        // Each zero below is a u32, so the two zeros supply eight padding
        // bytes. vld1q_u8 loads the array as sixteen individual bytes.
        let packed: [u32; 4] = [prefix, suffix, 0, 0];
        // SAFETY: four initialized u32 values provide sixteen bytes.
        // vld1q_u8 accepts byte alignment, and this function enables NEON.
        let bytes = unsafe { vld1q_u8(packed.as_ptr().cast()) };
        let index = classify(bytes, lower, max)?;
        // Packed byte offsets 4..8 hold the suffix starting at last; offsets
        // 8..16 hold zero-filled padding. For len = 7, the first eight packed
        // bytes come from input positions [0, 1, 2, 3 | 3, 4, 5, 6].
        // Packed offset 6 therefore means input index last + (6 - 4) = 5.
        // A result >= 8 describes padding only and must be discarded.
        return match index {
            0..=3 => Some(index),
            4..=7 => Some(last + (index - 4)),
            _ => None,
        };
    }

    if len < 16 {
        let last = len - 8;
        // Read eight bytes from each end. As with u32 above, reading and
        // storing native-order u64 values preserves the original byte order
        // on either endian target: [prefix: 8 bytes | suffix: 8 bytes].
        // SAFETY: 8 <= len < 16, so both eight-byte reads stay inside quality.
        // read_unaligned accepts the byte alignment of the input slice.
        let prefix = unsafe { ptr.cast::<u64>().read_unaligned() };
        // SAFETY: last is len - 8, leaving 8 bytes for the unaligned load.
        let suffix = unsafe { ptr.add(last).cast::<u64>().read_unaligned() };
        let packed: [u64; 2] = [prefix, suffix];
        // SAFETY: two initialized u64 values provide sixteen bytes.
        // vld1q_u8 accepts byte alignment, and this function enables NEON.
        let bytes = unsafe { vld1q_u8(packed.as_ptr().cast()) };
        // For len = 15 the input positions are [0..8 | 7..15]; every byte
        // comes from input. Any error in the overlap occurs in prefix first.
        let index = classify(bytes, lower, max)?;
        // Translate packed offsets 8..16 back to the last eight input bytes.
        // With len = 15, packed offset 10 maps to input index 7 + (10 - 8) = 9.
        return Some(if index < 8 { index } else { last + (index - 8) });
    }

    let last = len - 16;
    let mut start = 0;
    // Check full vectors in input order, reserving the final vector at len - 16.
    while start < last {
        // vld1q_u8 loads SIXTEEN consecutive bytes. It accepts byte alignment,
        // but all sixteen bytes must belong to the input slice.
        // SAFETY: start < len - 16 leaves a complete vector inside quality.
        // vld1q_u8 accepts byte alignment, and NEON is enabled.
        let bytes = unsafe { vld1q_u8(ptr.add(start)) };
        if let Some(index) = classify(bytes, lower, max) {
            // classify reports an offset in this block; add its input start.
            return Some(start + index);
        }
        start += 16;
    }
    // For len = 21 the loop checks 0..16, then this final load checks 5..21.
    // The overlap already passed, so any new error belongs to the tail.
    // Exactly 16 bytes skips the loop and uses this single final load.
    // SAFETY: len >= 16 and last = len - 16, so this vector ends at the slice
    // boundary. Its overlap with earlier vectors has already passed.
    let bytes = unsafe { vld1q_u8(ptr.add(last)) };
    classify(bytes, lower, max).map(|index| last + index)
}

// Return the first invalid byte's offset in the sixteen-byte loaded block,
// or None when all bytes pass. INDICES supplies offsets in memory order;
// the result is not a NEON intrinsic lane number.
// The caller repeats the lower bound and shifted maximum before the loop.
// Short-input callers translate the block offset and discard padding results.
#[inline]
#[target_feature(enable = "neon,v7")]
fn classify(bytes: uint8x16_t, lower: uint8x16_t, max: uint8x16_t) -> Option<usize> {
    // vsubq_u8 subtracts the encoding's lower bound from each byte, wrapping
    // at 256 without borrowing from adjacent lanes. For Phred+33:
    //
    // Input                  | After subtracting b'!' (33)
    // -----------------------+---------------------------
    // 0..=32 (below '!')      | 223..=255
    // 33..=126 ('!'..='~')    | 0..=93
    // 127..=255 (above '~')   | 94..=222
    //
    // vcgtq_u8 compares these UNSIGNED values against max (93 or 62). Each
    // invalid lane becomes byte 255 (all bits set), each valid lane 0.
    // With Phred+33 and [b'!', b' ', b'~', 127, ...], invalid is [0, 255, 0, 255, ...].
    let invalid = vcgtq_u8(vsubq_u8(bytes, lower), max);
    // ARM32 has no vmaxvq_u8 instruction to reduce all sixteen bytes.
    // OR the two eight-byte halves instead, then view those bits as two
    // u32 values. Their OR is zero exactly when all sixteen flags are zero.
    // We only test for zero here; no byte order or lane position is inferred.
    let halves = vorr_u8(vget_low_u8(invalid), vget_high_u8(invalid));
    let words = vreinterpret_u32_u8(halves);
    if vget_lane_u32::<0>(words) | vget_lane_u32::<1>(words) == 0 {
        return None;
    }

    const INDICES: [u8; 16] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
    // Load byte offsets through the same intrinsic as the data. On either
    // endian target, the byte from block offset i is paired with INDICES[i].
    // SAFETY: INDICES contains sixteen initialized bytes.
    let indices = unsafe { vld1q_u8(INDICES.as_ptr()) };
    // Each invalid flag is 255 (all bits set), so vbslq_u8 keeps that byte's
    // block offset. A valid flag is zero, selecting the sentinel 16 instead:
    // [valid, invalid, valid, invalid, ...] becomes [16, 1, 16, 3, ...].
    let positions = vbslq_u8(invalid, indices, vdupq_n_u8(16));
    // vmin_u8 compares corresponding lanes of the two eight-byte halves.
    // The smallest of all sixteen positions is still in the eight results.
    let pairs = vmin_u8(vget_low_u8(positions), vget_high_u8(positions));
    // vpmin_u8 reduces ADJACENT pairs within each operand, joining their
    // results. Passing the same operand twice duplicates the reduced values:
    //   [a,b,c,d,e,f,g,h] -> [min(a,b),min(c,d),min(e,f),min(g,h), repeated].
    // Three rounds reduce 8 -> 4 -> 2 -> 1 candidate minima, leaving the
    // minimum block offset in every lane. Extracting lane 0 therefore gives
    // the same result on either endian target.
    let pairs = vpmin_u8(pairs, pairs);
    let pairs = vpmin_u8(pairs, pairs);
    let pairs = vpmin_u8(pairs, pairs);
    Some(vget_lane_u8::<0>(pairs) as usize)
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_byte_is_classified_across_block_boundaries_and_alignments() {
        if !std::arch::is_arm_feature_detected!("neon") {
            return;
        }
        for length in 0..=150 {
            for offset in [0, 1, 15, 31, 63] {
                for (zero, fill) in [(b'!', b'!'), (b'!', b'~'), (b'@', b'@'), (b'@', b'~')] {
                    let mut storage = vec![fill; length + offset];
                    let bytes = &mut storage[offset..];
                    // SAFETY: the CPU feature check above establishes NEON support.
                    assert_eq!(unsafe { super::neon(bytes, zero) }, None, "{bytes:?}");
                    for index in 0..length {
                        for byte in 0..=u8::MAX {
                            bytes[index] = byte;
                            let expected = (!(zero..=b'~').contains(&byte)).then_some(index);
                            // SAFETY: the CPU feature check above establishes NEON support.
                            assert_eq!(unsafe { super::neon(bytes, zero) }, expected, "{bytes:?}");
                        }
                        bytes[index] = fill;
                    }
                }
            }
        }
    }

    #[test]
    fn multiple_invalid_bytes_report_the_earliest_input_position() {
        if !std::arch::is_arm_feature_detected!("neon") {
            return;
        }
        let positions = [0, 3, 4, 7, 8, 15, 16, 31, 32, 63, 64, 127, 128];
        for length in [4, 7, 8, 15, 16, 31, 32, 63, 64, 129] {
            for &first in positions.iter().filter(|&&index| index < length) {
                for &second in positions
                    .iter()
                    .filter(|&&index| first < index && index < length)
                {
                    for a in [0, b'?', 127, 128, 255] {
                        for b in [0, b'?', 127, 128, 255] {
                            let mut storage = [b'I'; 129];
                            storage[first] = a;
                            storage[second] = b;
                            let bytes = &storage[..length];
                            let expected = Some(first);
                            // SAFETY: the CPU feature check above establishes NEON support.
                            assert_eq!(unsafe { super::neon(bytes, b'@') }, expected, "{bytes:?}");
                        }
                    }
                }
            }
        }
    }
}
