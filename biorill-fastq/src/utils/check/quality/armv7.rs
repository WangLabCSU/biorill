use std::arch::arm::*;

// Each 128-bit NEON register (`q` suffix) holds 16 byte lanes; 64-bit forms
// (no `q`) hold 8 bytes. NEON intrinsic lane indices reverse on big-endian
// targets (`vgetq_lane_u8::<0>` on "ABCDEFGHIJKLMNOP" yields 'A' on LE, 'P' on BE).
//
// All byte diagrams below follow increasing memory order. `classify` loads
// `INDICES = [0..16]` with the same `vld1q_u8` intrinsic as the data, pairing
// each byte with its memory offset on both little- and big-endian targets.

/// # Safety
/// The CPU and operating system must support ARMv7 NEON or later.
#[inline]
#[target_feature(enable = "neon")]
pub(super) unsafe fn neon(quality: &[u8], zero: u8) -> Option<usize> {
    let len = quality.len();
    // Fewer than 4 bytes cannot use even a 4-byte partial read, so scan bytewise.
    if len < 4 {
        return super::check_quality_fallback(quality, zero);
    }

    let ptr = quality.as_ptr();
    // Broadcast the lower bound (`zero`) and valid span (`'~' - zero`) to all 16 lanes.
    let lower = vdupq_n_u8(zero);
    let max = vdupq_n_u8(b'~' - zero);

    // 4..=7 bytes: cover the whole slice with two overlapping 4-byte reads
    // packed into bytes 0..8 of a 16-byte stack buffer (bytes 8..16 zero-padded).
    if len < 8 {
        let last = len - 4;
        // Read 4 bytes from each end as native-endian `u32` values so storing
        // them in `packed` preserves memory byte order on both LE and BE.
        // SAFETY: `4 <= len < 8`, so `ptr..ptr.add(4)` is inside `quality`;
        // `read_unaligned` allows byte alignment.
        let prefix = unsafe { ptr.cast::<u32>().read_unaligned() };
        // SAFETY: `last == len - 4` and `4 <= len < 8`, so `ptr.add(last)..ptr.add(len)`
        // is 4 bytes inside `quality`; `read_unaligned` allows byte alignment.
        let suffix = unsafe { ptr.add(last).cast::<u32>().read_unaligned() };
        // Memory layout for "ABCDEFG": `[A B C D | D E F G | 8 zero padding bytes]`.
        let packed: [u32; 4] = [prefix, suffix, 0, 0];
        // SAFETY: `packed` is 4 initialized `u32`s (16 readable bytes);
        // `vld1q_u8` allows byte alignment, and NEON is enabled.
        let bytes = unsafe { vld1q_u8(packed.as_ptr().cast()) };
        let index = classify(bytes, lower, max)?;
        // Map packed offsets back to `quality` and ignore the 8 zero padding
        // bytes (which always fail the quality check).
        // Example (len = 7): offsets 0..8 hold input indices `[0,1,2,3 | 3,4,5,6]`,
        // so offset 6 maps to `last + (6 - 4) = 5`, and offsets >= 8 become `None`.
        return match index {
            0..=3 => Some(index),
            4..=7 => Some(last + (index - 4)),
            _ => None,
        };
    }

    // 8..=15 bytes: cover the whole slice with two overlapping 8-byte reads
    // filling all 16 bytes (no padding bytes).
    if len < 16 {
        let last = len - 8;
        // Read 8 bytes from each end as native-endian `u64` values to preserve
        // memory byte order: `[prefix: 8 B | suffix: 8 B]`.
        // SAFETY: `8 <= len < 16`, so `ptr..ptr.add(8)` is inside `quality`;
        // `read_unaligned` allows byte alignment.
        let prefix = unsafe { ptr.cast::<u64>().read_unaligned() };
        // SAFETY: `last == len - 8` and `8 <= len < 16`, so `ptr.add(last)..ptr.add(len)`
        // is 8 bytes inside `quality`; `read_unaligned` allows byte alignment.
        let suffix = unsafe { ptr.add(last).cast::<u64>().read_unaligned() };
        let packed: [u64; 2] = [prefix, suffix];
        // SAFETY: `packed` is 2 initialized `u64`s (16 readable bytes);
        // `vld1q_u8` allows byte alignment, and NEON is enabled.
        let bytes = unsafe { vld1q_u8(packed.as_ptr().cast()) };
        // All 16 bytes come from `quality` (e.g. for len = 15, `[0..8 | 7..15]`).
        // Any error in the overlap is found in `prefix` first.
        let index = classify(bytes, lower, max)?;
        // Offsets 8..16 hold `quality[last..len]` (e.g. len = 15, offset 10 -> 7 + 2 = 9).
        return Some(if index < 8 { index } else { last + (index - 8) });
    }

    // 16+ bytes: check the initial 16-byte block, then advance to the next
    // 16-byte boundary so interior loads stay aligned to 16-byte boundaries.
    // SAFETY: `len >= 16`, so `ptr..ptr.add(16)` is inside `quality`;
    // `vld1q_u8` allows byte alignment, and NEON is enabled.
    let bytes = unsafe { vld1q_u8(ptr) };
    if let Some(index) = classify(bytes, lower, max) {
        return Some(index);
    }
    if len == 16 {
        return None;
    }

    let last = len - 16;
    let mut start = 16 - (ptr as usize & 15);
    while start < last {
        // SAFETY: `start < last == len - 16`, so `ptr.add(start)..ptr.add(start + 16)`
        // is inside `quality`; `vld1q_u8` allows byte alignment, and NEON is enabled.
        let bytes = unsafe { vld1q_u8(ptr.add(start)) };
        if let Some(index) = classify(bytes, lower, max) {
            return Some(start + index);
        }
        start += 16;
    }
    // Final overlapping load ending at `len`. Earlier overlap bytes already passed.
    // SAFETY: `len > 16` and `last == len - 16`, so `ptr.add(last)..ptr.add(len)`
    // is 16 bytes inside `quality`; `vld1q_u8` allows byte alignment, and NEON is enabled.
    let bytes = unsafe { vld1q_u8(ptr.add(last)) };
    classify(bytes, lower, max).map(|index| last + index)
}

// Return the memory-order offset (`0..16`) of the first invalid byte in the
// loaded 16-byte block, or `None` if all bytes pass.
#[inline]
#[target_feature(enable = "neon,v7")]
fn classify(bytes: uint8x16_t, lower: uint8x16_t, max: uint8x16_t) -> Option<usize> {
    // Wrapping per-byte subtraction maps the valid range to `0..=max` (Phred+33):
    //
    // Input                  | After subtracting b'!' (33)
    // -----------------------+----------------------------
    // 0..=32 (below '!')     | 223..=255
    // 33..=126 ('!'..='~')   | 0..=93
    // 127..=255 (above '~')  | 94..=222
    //
    // `vcgtq_u8` compares unsigned bytes against `max` (93 or 62), producing
    // `0xFF` for invalid lanes and `0x00` for valid lanes.
    let invalid = vcgtq_u8(vsubq_u8(bytes, lower), max);
    // Fast path: ARMv7 lacks AArch64's `vmaxvq_u8`, so OR the two 8-byte halves
    // and check whether both `u32` lanes are zero (all flags are 0x00).
    let halves = vorr_u8(vget_low_u8(invalid), vget_high_u8(invalid));
    let words = vreinterpret_u32_u8(halves);
    if vget_lane_u32::<0>(words) | vget_lane_u32::<1>(words) == 0 {
        return None;
    }

    const INDICES: [u8; 16] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
    // Load offsets with `vld1q_u8` so byte `i` aligns with `INDICES[i]` on any endianness.
    // SAFETY: `INDICES` is a 16-byte initialized array; `vld1q_u8` allows byte
    // alignment, and ARMv7 NEON is enabled.
    let indices = unsafe { vld1q_u8(INDICES.as_ptr()) };
    // Keep the memory offset for invalid lanes (`0xFF`) and substitute sentinel
    // `16` (out of range `0..16`) for valid lanes (`0x00`): e.g.
    // `[valid, invalid, valid, invalid, ...]` becomes `[16, 1, 16, 3, ...]`.
    let positions = vbslq_u8(invalid, indices, vdupq_n_u8(16));
    // Fold the two 8-byte halves with `vmin_u8`, then run three pairwise min
    // rounds (`vpmin_u8`, reducing 8 -> 4 -> 2 -> 1). Every lane of `pairs`
    // then holds the global minimum offset, so lane 0 is endian-independent.
    let pairs = vmin_u8(vget_low_u8(positions), vget_high_u8(positions));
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
                    // SAFETY: the runtime CPU feature check above confirms NEON support.
                    assert_eq!(unsafe { super::neon(bytes, zero) }, None, "{bytes:?}");
                    for index in 0..length {
                        for byte in 0..=u8::MAX {
                            bytes[index] = byte;
                            let expected = (!(zero..=b'~').contains(&byte)).then_some(index);
                            // SAFETY: the runtime CPU feature check above confirms NEON support.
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
                            // SAFETY: the runtime CPU feature check above confirms NEON support.
                            assert_eq!(unsafe { super::neon(bytes, b'@') }, expected, "{bytes:?}");
                        }
                    }
                }
            }
        }
    }
}
