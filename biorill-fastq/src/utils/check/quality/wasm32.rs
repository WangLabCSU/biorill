use std::arch::wasm32::*;

// v128 is a 128-bit value, here viewed as sixteen numbered byte positions
// called lanes. Lane 0 is the first loaded byte. The same bits can also be
// viewed as four 32-bit lanes or two 64-bit lanes for partial loads; the
// element width in the instruction name determines which positions it writes.

/// # Safety
/// The WebAssembly host must support SIMD128.
#[inline]
#[target_feature(enable = "simd128")]
pub(super) unsafe fn simd128(quality: &[u8], zero: u8) -> Option<usize> {
    let len = quality.len();
    if len < 4 {
        return super::check_quality_fallback(quality, zero);
    }

    let ptr = quality.as_ptr();
    // splat repeats a scalar in every byte lane, producing sixteen copies of
    // the lower bound or the shifted maximum used by classify.
    let lower = u8x16_splat(zero);
    let max = u8x16_splat(b'~' - zero);

    if len < 8 {
        let last = len - 4;
        // load32_zero reads FOUR bytes into lanes 0..4 and zeroes lanes 4..16.
        // load32_lane::<1> treats the value as four 32-bit elements: element 1
        // is byte lanes 4..8, not byte lane 1. It reads the last four input
        // bytes into that element and leaves every other element unchanged.
        // SAFETY: 4 <= len < 8, so both four-byte loads stay inside quality
        // and accept its byte alignment. The first zeroes the other lanes;
        // the second sets lane 1. This module requires SIMD128.
        let prefix = unsafe { v128_load32_zero(ptr.cast()) };
        // SAFETY: last is len - 4, leaving 4 bytes for the unaligned load.
        let bytes = unsafe { v128_load32_lane::<1>(prefix, ptr.add(last).cast()) };
        let index = classify(bytes, lower, max)?;
        // Lanes 4..8 hold the suffix starting at last. Lanes 8..16 are
        // zero-filled padding, not input bytes, so discard their flags.
        // For len = 7, lanes 0..8 hold input positions
        // [0, 1, 2, 3 | 3, 4, 5, 6]. Vector index 6 maps to input index
        // last + (6 - 4) = 5. Padding zero is invalid quality, but a result
        // in lanes 8..16 must not be reported as an input error.
        return match index {
            0..=3 => Some(index),
            4..=7 => Some(last + (index - 4)),
            _ => None,
        };
    }
    if len < 16 {
        let last = len - 8;
        // load64_zero reads EIGHT bytes into the lower half and zeroes the
        // upper half. load64_lane::<1> replaces that upper half with the last
        // eight input bytes: [prefix: 8 B | suffix: 8 B]. These are two 64-bit
        // elements, so element 1 corresponds to byte lanes 8..16.
        // SAFETY: 8 <= len < 16; both eight-byte loads stay inside quality
        // and accept any alignment. The second fills the zeroed upper half.
        let prefix = unsafe { v128_load64_zero(ptr.cast()) };
        // SAFETY: last is len - 8, leaving 8 bytes for the unaligned load.
        let bytes = unsafe { v128_load64_lane::<1>(prefix, ptr.add(last).cast()) };
        // With len = 15, the vector holds input positions [0..8 | 7..15].
        // The duplicated byte 7 cannot change which error comes first: any
        // error in that overlap is already present in the prefix half.
        let index = classify(bytes, lower, max)?;
        // Translate lanes 8..16 back to the last eight input bytes. With
        // len = 15, vector index 10 means input index 7 + (10 - 8) = 9.
        return Some(if index < 8 { index } else { last + (index - 8) });
    }

    let last = len - 16;
    let mut start = 0;
    // Check complete vectors in input order, leaving a final load at len - 16.
    while start < last {
        // v128_load reads all SIXTEEN bytes into a vector. It accepts any
        // address alignment but still requires sixteen readable input bytes.
        // SAFETY: start < len - 16 leaves a complete vector inside quality.
        // v128_load permits any alignment, and SIMD128 is enabled.
        let bytes = unsafe { v128_load(ptr.add(start).cast()) };
        if let Some(index) = classify(bytes, lower, max) {
            // Add the vector's start to turn its lane index into an input index.
            return Some(start + index);
        }
        start += 16;
    }
    // For len = 21, the loop checks 0..16 and this last load checks 5..21.
    // The duplicated bytes already passed; the remaining bytes are the tail.
    // Exactly 16 bytes uses only this final load, with no loop iteration.
    // SAFETY: len >= 16 and last = len - 16, so this vector ends at the slice
    // boundary. Its overlap with earlier vectors has already passed.
    let bytes = unsafe { v128_load(ptr.add(last).cast()) };
    classify(bytes, lower, max).map(|index| last + index)
}

// Return the first invalid byte lane, or None when all sixteen lanes pass.
// The caller repeats the lower bound and shifted maximum before the loop.
// Short-input callers translate the lane index and discard padding results.
#[inline]
#[target_feature(enable = "simd128")]
fn classify(bytes: v128, lower: v128, max: v128) -> Option<usize> {
    // u8x16_sub subtracts the encoding's lower bound in each byte, wrapping
    // at 256. For Phred+33, valid bytes 33..=126 become 0..=93. Bytes below '!' wrap
    // to 223..=255, and bytes above '~' become 94..=222. Thus both
    // invalid ranges are greater than max = b'~' - b'!' = 93.
    // u8x16_gt compares UNSIGNED byte pairs: true becomes byte 255,
    // false becomes 0. With Phred+33 and [b'!', b' ', b'~', 127, ...], the resulting
    // invalid flags are [0, 255, 0, 255, ...].
    let invalid = u8x16_gt(u8x16_sub(bytes, lower), max);
    // i8x16_bitmask takes the highest bit from each byte and places it
    // in bit i of an integer: 255 contributes 1, and 0 contributes 0.
    // The 'i8' name does not change those bits. Only the lowest sixteen
    // result bits are used. The example above gives low bits 0b1010;
    // trailing_zeros() counts from the right and yields 1, the first
    // invalid byte. A zero mask means all bytes passed and returns None.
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
                    // SAFETY: this module is compiled only with SIMD128 enabled.
                    assert_eq!(unsafe { super::simd128(bytes, zero) }, None, "{bytes:?}");
                    for index in 0..length {
                        for byte in 0..=u8::MAX {
                            bytes[index] = byte;
                            let expected = (!(zero..=b'~').contains(&byte)).then_some(index);
                            // SAFETY: this module is compiled only with SIMD128 enabled.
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
                            // SAFETY: this module is compiled only with SIMD128 enabled.
                            let found = unsafe { super::simd128(bytes, b'@') };
                            assert_eq!(found, expected, "{bytes:?}");
                        }
                    }
                }
            }
        }
    }
}
