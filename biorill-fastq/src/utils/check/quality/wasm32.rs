use std::arch::wasm32::*;

// `v128` is a 128-bit vector viewed as 16 byte lanes (lane 0 = first loaded
// byte), or as 4x32-bit / 2x64-bit elements for partial loads.

/// # Safety
/// The WebAssembly host must support SIMD128.
#[inline]
#[target_feature(enable = "simd128")]
pub(super) unsafe fn simd128(quality: &[u8], zero: u8) -> Option<usize> {
    let len = quality.len();
    // Fewer than 4 bytes cannot use even a 32-bit partial load, so scan bytewise.
    if len < 4 {
        return super::check_quality_fallback(quality, zero);
    }

    let ptr = quality.as_ptr();
    // Broadcast the lower bound (`zero`) and valid span (`'~' - zero`) to all 16 lanes.
    let lower = u8x16_splat(zero);
    let max = u8x16_splat(b'~' - zero);

    // 4..=7 bytes: cover the whole slice with two overlapping 4-byte loads
    // packed into lanes 0..8 (lanes 8..16 zero-padded).
    if len < 8 {
        let last = len - 4;
        // Load 4 bytes into lanes 0..4 (zero-filling 4..16), then load the last
        // 4 bytes into 32-bit element 1 (byte lanes 4..8), giving
        // `[prefix: 4 B | suffix: 4 B | zeros: 8 B]`.
        // SAFETY: `4 <= len < 8`, so `ptr..ptr.add(4)` is inside `quality`;
        // `v128_load32_zero` allows any alignment, and SIMD128 is enabled.
        let prefix = unsafe { v128_load32_zero(ptr.cast()) };
        // SAFETY: `last == len - 4` and `4 <= len < 8`, so `ptr.add(last)..ptr.add(len)`
        // is 4 bytes inside `quality`; `v128_load32_lane` allows any alignment, and SIMD128 is enabled.
        let bytes = unsafe { v128_load32_lane::<1>(prefix, ptr.add(last).cast()) };
        let index = classify(bytes, lower, max)?;
        // Map lane indices back to `quality` and ignore the 8 zero padding
        // lanes (which always fail the quality check).
        // Example (len = 7): lanes 0..8 hold input indices `[0,1,2,3 | 3,4,5,6]`,
        // so lane 6 maps to `last + (6 - 4) = 5`, and lanes >= 8 become `None`.
        return match index {
            0..=3 => Some(index),
            4..=7 => Some(last + (index - 4)),
            _ => None,
        };
    }
    // 8..=15 bytes: cover the whole slice with two overlapping 8-byte loads
    // filling all 16 lanes (no padding lanes).
    if len < 16 {
        let last = len - 8;
        // Load 8 bytes into the low half and 8 bytes into 64-bit element 1
        // (byte lanes 8..16): `[prefix: 8 B | suffix: 8 B]`.
        // SAFETY: `8 <= len < 16`, so `ptr..ptr.add(8)` is inside `quality`;
        // `v128_load64_zero` allows any alignment, and SIMD128 is enabled.
        let prefix = unsafe { v128_load64_zero(ptr.cast()) };
        // SAFETY: `last == len - 8` and `8 <= len < 16`, so `ptr.add(last)..ptr.add(len)`
        // is 8 bytes inside `quality`; `v128_load64_lane` allows any alignment, and SIMD128 is enabled.
        let bytes = unsafe { v128_load64_lane::<1>(prefix, ptr.add(last).cast()) };
        // All 16 lanes come from `quality` (e.g. for len = 15, `[0..8 | 7..15]`).
        // Any error in the overlap is found in `prefix` first.
        let index = classify(bytes, lower, max)?;
        // Lanes 8..16 hold `quality[last..len]` (e.g. len = 15, lane 10 -> 7 + 2 = 9).
        return Some(if index < 8 { index } else { last + (index - 8) });
    }

    // 16+ bytes: check the initial 16-byte block, then advance to the next
    // 16-byte boundary so interior loads stay aligned to 16-byte boundaries.
    // SAFETY: `len >= 16`, so `ptr..ptr.add(16)` is inside `quality`;
    // `v128_load` allows any alignment, and SIMD128 is enabled.
    let bytes = unsafe { v128_load(ptr.cast()) };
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
        // is inside `quality`; `v128_load` allows any alignment, and SIMD128 is enabled.
        let bytes = unsafe { v128_load(ptr.add(start).cast()) };
        if let Some(index) = classify(bytes, lower, max) {
            return Some(start + index);
        }
        start += 16;
    }
    // Final overlapping load ending at `len`. Earlier overlap bytes already passed.
    // SAFETY: `len > 16` and `last == len - 16`, so `ptr.add(last)..ptr.add(len)`
    // is 16 bytes inside `quality`; `v128_load` allows any alignment, and SIMD128 is enabled.
    let bytes = unsafe { v128_load(ptr.add(last).cast()) };
    classify(bytes, lower, max).map(|index| last + index)
}

// Return the first invalid lane index in `0..16`, or `None` if all lanes pass.
#[inline]
#[target_feature(enable = "simd128")]
fn classify(bytes: v128, lower: v128, max: v128) -> Option<usize> {
    // Wrapping per-byte subtraction maps the valid range to `0..=max` (Phred+33):
    //
    // Input                  | After subtracting b'!' (33)
    // -----------------------+----------------------------
    // 0..=32 (below '!')     | 223..=255
    // 33..=126 ('!'..='~')   | 0..=93
    // 127..=255 (above '~')  | 94..=222
    //
    // `u8x16_gt` compares unsigned bytes against `max` (93 or 62), producing
    // `0xFF` for invalid lanes and `0x00` for valid lanes
    // (e.g. Phred+33 `[b'!', b' ', b'~', 127]` -> `[0, 255, 0, 255]`).
    let invalid = u8x16_gt(u8x16_sub(bytes, lower), max);
    // `i8x16_bitmask` packs each lane's MSB into bits 0..16 (e.g. `0b1010` ->
    // `trailing_zeros() == 1`). A zero mask means all 16 lanes passed.
    let mask = i8x16_bitmask(invalid);
    (mask != 0).then(|| mask.trailing_zeros() as usize)
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_byte_is_classified_across_block_boundaries_and_alignments() {
        for length in 0..=150 {
            for offset in [0, 1, 15, 31, 63] {
                for (zero, fill) in [(b'!', b'!'), (b'!', b'~'), (b'@', b'@'), (b'@', b'~')] {
                    let mut storage = vec![fill; length + offset];
                    let bytes = &mut storage[offset..];
                    // SAFETY: this module is compiled only when `target_feature = "simd128"` is enabled.
                    assert_eq!(unsafe { super::simd128(bytes, zero) }, None, "{bytes:?}");
                    for index in 0..length {
                        for byte in 0..=u8::MAX {
                            bytes[index] = byte;
                            let expected = (!(zero..=b'~').contains(&byte)).then_some(index);
                            // SAFETY: this module is compiled only when `target_feature = "simd128"` is enabled.
                            let found = unsafe { super::simd128(bytes, zero) };
                            assert_eq!(found, expected, "{bytes:?}");
                        }
                        bytes[index] = fill;
                    }
                }
            }
        }
    }

    #[test]
    fn multiple_invalid_bytes_report_the_earliest_input_position() {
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
                            // SAFETY: this module is compiled only when `target_feature = "simd128"` is enabled.
                            let found = unsafe { super::simd128(bytes, b'@') };
                            assert_eq!(found, expected, "{bytes:?}");
                        }
                    }
                }
            }
        }
    }
}
