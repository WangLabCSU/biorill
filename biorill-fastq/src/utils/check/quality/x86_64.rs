#[cfg(target_arch = "x86")]
use std::arch::x86::*;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

// Each SIMD register holds a fixed number of byte lanes (lane 0 = first loaded
// byte): 16 bytes for SSE2, 32 for AVX2, and 64 for AVX-512.
// Intrinsic suffixes: `epi8` = signed i8 lanes, `epu8` = unsigned u8 lanes;
// `si32` (4 B), `epi64` (8 B), `si128` (16 B), `si256` (32 B), and `si512`
// (64 B) indicate the load or unpack width.

/// # Safety
/// The CPU and operating system must support AVX-512BW.
#[inline]
#[target_feature(enable = "avx512bw")]
pub(super) unsafe fn avx512(quality: &[u8], zero: u8) -> Option<usize> {
    let ptr = quality.as_ptr();
    let len = quality.len();
    // Broadcast the lower bound (`zero`) and valid span (`'~' - zero`) across all 64 lanes.
    let lower = _mm512_set1_epi8(zero as i8);
    let max = _mm512_set1_epi8((b'~' - zero) as i8);

    // Short inputs (<= 64 bytes) fit in a single masked load that reads only
    // `0..len` without touching memory past `len`.
    if len <= 64 {
        // Build a bitmask with the lowest `len` bits set (e.g. len = 5 -> 0b0001_1111,
        // len = 64 -> u64::MAX). `checked_shr` handles `len == 0` by returning 0.
        let present = u64::MAX.checked_shr((64 - len) as u32).unwrap_or(0);
        // `maskz_loadu_epi8` reads `ptr[i]` where bit `i` of `present` is 1 and
        // zero-fills disabled lanes without touching memory (safe even beside an
        // unmapped page).
        // SAFETY: `len <= 64` and `present` enables only lanes `0..len`, so every
        // memory read stays within `ptr..ptr.add(len)`; `loadu` allows any
        // alignment, and AVX-512BW is enabled via `#[target_feature]`.
        let bytes = unsafe { _mm512_maskz_loadu_epi8(present, ptr.cast()) };
        // Disabled lanes contain 0, which fails the quality check. Mask them
        // out with `& present` so padding is never reported as an error.
        // Example (Phred+33, `[b'!', b' ', b'~']`): `present` is `0b111`;
        // `classify_avx512` sets bit 1 plus all padding bits, and `& present`
        // leaves only `0b010` (index 1).
        let mask = classify_avx512(bytes, lower, max) & present;
        return (mask != 0).then(|| mask.trailing_zeros() as usize);
    }

    // Check the initial unaligned 64-byte block, then advance to the next
    // 64-byte boundary so every interior load is cache-line aligned.
    // SAFETY: `len > 64`, so `ptr..ptr.add(64)` is inside `quality`;
    // `loadu` allows any alignment, and AVX-512BW is enabled.
    let bytes = unsafe { _mm512_loadu_si512(ptr.cast()) };
    let mask = classify_avx512(bytes, lower, max);
    if mask != 0 {
        return Some(mask.trailing_zeros() as usize);
    }

    let last = len - 64;
    let mut start = 64 - (ptr as usize & 63);
    while start < last {
        // SAFETY: `start < last == len - 64`, so `ptr.add(start)..ptr.add(start + 64)`
        // is inside `quality`; `start` starts at `64 - (ptr & 63)` and steps by 64,
        // so `ptr.add(start)` is 64-byte aligned; AVX-512BW is enabled.
        let bytes = unsafe { _mm512_load_si512(ptr.add(start).cast()) };
        let mask = classify_avx512(bytes, lower, max);
        if mask != 0 {
            return Some(start + mask.trailing_zeros() as usize);
        }
        start += 64;
    }
    // Final overlapping load ending at `len`. Earlier overlap bytes already passed.
    // SAFETY: `len > 64` and `last == len - 64`, so `ptr.add(last)..ptr.add(len)`
    // is 64 bytes inside `quality`; `loadu` allows any alignment, and AVX-512BW is enabled.
    let bytes = unsafe { _mm512_loadu_si512(ptr.add(last).cast()) };
    let mask = classify_avx512(bytes, lower, max);
    (mask != 0).then(|| last + mask.trailing_zeros() as usize)
}

// Return a 64-bit mask with bit `i` set when lane `i` is out of range.
// Callers using a partial load mask out padding lanes before checking bits.
#[inline]
#[target_feature(enable = "avx512bw")]
fn classify_avx512(bytes: __m512i, lower: __m512i, max: __m512i) -> u64 {
    // AVX-512BW has unsigned byte comparisons. Wrapping subtraction by `lower`
    // maps the valid range to `0..=max` in every lane (shown for Phred+33):
    //
    // Input                  | After subtracting b'!' (33)
    // -----------------------+----------------------------
    // 0..=32 (below '!')     | 223..=255
    // 33..=126 ('!'..='~')   | 0..=93
    // 127..=255 (above '~')  | 94..=222
    //
    // Every invalid byte ends up > `max` (93 for Phred+33, 62 for Phred+64).
    // `cmpgt_epu8_mask` directly returns the 64-bit invalid mask with no
    // separate `movemask` step.
    _mm512_cmpgt_epu8_mask(_mm512_sub_epi8(bytes, lower), max)
}

/// # Safety
/// The CPU and operating system must support AVX2.
#[inline]
#[target_feature(enable = "avx2")]
pub(super) unsafe fn avx2(quality: &[u8], zero: u8) -> Option<usize> {
    let len = quality.len();
    if len < 32 {
        // Delegate inputs shorter than one 32-byte YMM vector to SSE2
        // (which handles 16..31 bytes with 16-byte loads, 4..15 with partial
        // loads, and 0..3 with a scalar scan).
        // SAFETY: AVX2 implies SSE2, and `sse2` supports any slice length.
        return unsafe { sse2(quality, zero) };
    }

    let ptr = quality.as_ptr();
    // Broadcast the signed-range bias and shifted upper bound to all 32 lanes.
    let bias = _mm256_set1_epi8(((1 << 7) - zero) as i8);
    let max = _mm256_set1_epi8((b'~' - zero) as i8 + i8::MIN);

    // Check the initial unaligned 32-byte block, then advance to the next
    // 32-byte boundary so every interior load is 32-byte aligned.
    // SAFETY: `len >= 32`, so `ptr..ptr.add(32)` is inside `quality`;
    // `loadu` allows any alignment, and AVX2 is enabled.
    let bytes = unsafe { _mm256_loadu_si256(ptr.cast()) };
    if let Some(index) = classify_avx2(bytes, bias, max) {
        return Some(index);
    }
    if len == 32 {
        return None;
    }

    let last = len - 32;
    let mut start = 32 - (ptr as usize & 31);
    while start < last {
        // SAFETY: `start < last == len - 32`, so `ptr.add(start)..ptr.add(start + 32)`
        // is inside `quality`; `start` starts at `32 - (ptr & 31)` and steps by 32,
        // so `ptr.add(start)` is 32-byte aligned; AVX2 is enabled.
        let bytes = unsafe { _mm256_load_si256(ptr.add(start).cast()) };
        if let Some(index) = classify_avx2(bytes, bias, max) {
            return Some(start + index);
        }
        start += 32;
    }
    // Final overlapping load ending at `len`. Earlier overlap bytes already passed.
    // SAFETY: `len > 32` and `last == len - 32`, so `ptr.add(last)..ptr.add(len)`
    // is 32 bytes inside `quality`; `loadu` allows any alignment, and AVX2 is enabled.
    let bytes = unsafe { _mm256_loadu_si256(ptr.add(last).cast()) };
    classify_avx2(bytes, bias, max).map(|index| last + index)
}

// Return the first invalid lane index in `0..32`, or `None` if all lanes pass.
#[inline]
#[target_feature(enable = "avx2")]
fn classify_avx2(bytes: __m256i, bias: __m256i, max: __m256i) -> Option<usize> {
    // Same signed-range shift as `classify_sse2`, applied to 32 lanes:
    // invalid lanes become `0xFF` and valid lanes become `0x00`.
    let invalid = _mm256_cmpgt_epi8(_mm256_add_epi8(bytes, bias), max);
    // `movemask_epi8` packs each lane's MSB into bit `i` of an `i32`.
    // Casting to `u32` treats bit 31 as a lane flag rather than a sign bit
    // (e.g. `0b0010_1000` flags lanes 3 and 5; `trailing_zeros()` returns 3).
    let mask = _mm256_movemask_epi8(invalid) as u32;
    (mask != 0).then(|| mask.trailing_zeros() as usize)
}

/// # Safety
/// The CPU and operating system must support SSE2.
#[inline]
#[target_feature(enable = "sse2")]
pub(super) unsafe fn sse2(quality: &[u8], zero: u8) -> Option<usize> {
    let len = quality.len();
    // Fewer than 4 bytes cannot use even a 32-bit partial load, so scan bytewise.
    if len < 4 {
        return super::check_quality_fallback(quality, zero);
    }

    let ptr = quality.as_ptr();
    // Broadcast the signed-range bias and shifted upper bound to all 16 lanes
    // (see `classify_sse2` for the wrapping arithmetic).
    let bias = _mm_set1_epi8(((1 << 7) - zero) as i8);
    let max = _mm_set1_epi8((b'~' - zero) as i8 + i8::MIN);

    // 4..=7 bytes: cover the whole slice with two overlapping 4-byte loads
    // packed into lanes 0..8 of one 128-bit vector.
    if len < 8 {
        let last = len - 4;
        // Load 4 bytes from each end into two 128-bit registers (zero-filling
        // their upper 12 bytes).
        // SAFETY: `4 <= len < 8`, so `ptr..ptr.add(4)` is inside `quality`;
        // `_mm_loadu_si32` allows any alignment, and SSE2 is enabled.
        let prefix = unsafe { _mm_loadu_si32(ptr.cast()) };
        // SAFETY: `last == len - 4` and `4 <= len < 8`, so `ptr.add(last)..ptr.add(len)`
        // is 4 bytes inside `quality`; `_mm_loadu_si32` allows any alignment, and SSE2 is enabled.
        let suffix = unsafe { _mm_loadu_si32(ptr.add(last).cast()) };
        // Interleave the low 32-bit words into `[prefix: 4 B | suffix: 4 B | zeros: 8 B]`.
        let index = classify_sse2(_mm_unpacklo_epi32(prefix, suffix), bias, max)?;
        // Map lane indices back to `quality` and ignore the 8 zero-filled
        // padding lanes (which always fail the quality check).
        // Example (len = 7): lanes 0..8 hold input indices `[0,1,2,3 | 3,4,5,6]`,
        // so lane 6 maps to `last + (6 - 4) = 3 + 2 = 5`, and lanes >= 8 become `None`.
        return match index {
            0..=3 => Some(index),
            4..=7 => Some(last + (index - 4)),
            _ => None,
        };
    }
    // 8..=15 bytes: cover the whole slice with two overlapping 8-byte loads
    // packed into all 16 lanes (no padding lanes).
    if len < 16 {
        let last = len - 8;
        // Load 8 bytes from each end into the low half of two 128-bit registers
        // (zero-filling their upper half). `_mm_loadl_epi64` takes `*const __m128i`
        // but only reads 8 bytes with no alignment requirement.
        // SAFETY: `8 <= len < 16`, so `ptr..ptr.add(8)` is inside `quality`;
        // `_mm_loadl_epi64` allows any alignment, and SSE2 is enabled.
        let prefix = unsafe { _mm_loadl_epi64(ptr.cast()) };
        // SAFETY: `last == len - 8` and `8 <= len < 16`, so `ptr.add(last)..ptr.add(len)`
        // is 8 bytes inside `quality`; `_mm_loadl_epi64` allows any alignment, and SSE2 is enabled.
        let suffix = unsafe { _mm_loadl_epi64(ptr.add(last).cast()) };
        // Combine into `[prefix: 8 B | suffix: 8 B]`. All 16 lanes come from
        // `quality`; any error in the overlap (e.g. byte 7 for len = 15) is
        // found in `prefix` first.
        let index = classify_sse2(_mm_unpacklo_epi64(prefix, suffix), bias, max)?;
        // Lanes 8..16 hold `quality[last..len]` (e.g. for len = 15, lane 10 -> 7 + 2 = 9).
        return Some(if index < 8 { index } else { last + (index - 8) });
    }

    // 16+ bytes: check the initial unaligned 16-byte block, then advance to
    // the next 16-byte boundary so every interior load is 16-byte aligned.
    // SAFETY: `len >= 16`, so `ptr..ptr.add(16)` is inside `quality`;
    // `loadu` allows any alignment, and SSE2 is enabled.
    let bytes = unsafe { _mm_loadu_si128(ptr.cast()) };
    if let Some(index) = classify_sse2(bytes, bias, max) {
        return Some(index);
    }
    if len == 16 {
        return None;
    }

    let last = len - 16;
    let mut start = 16 - (ptr as usize & 15);
    while start < last {
        // SAFETY: `start < last == len - 16`, so `ptr.add(start)..ptr.add(start + 16)`
        // is inside `quality`; `start` starts at `16 - (ptr & 15)` and steps by 16,
        // so `ptr.add(start)` is 16-byte aligned; SSE2 is enabled.
        let bytes = unsafe { _mm_load_si128(ptr.add(start).cast()) };
        if let Some(index) = classify_sse2(bytes, bias, max) {
            return Some(start + index);
        }
        start += 16;
    }
    // Final overlapping load ending at `len`. Earlier overlap bytes already passed.
    // SAFETY: `len > 16` and `last == len - 16`, so `ptr.add(last)..ptr.add(len)`
    // is 16 bytes inside `quality`; `loadu` allows any alignment, and SSE2 is enabled.
    let bytes = unsafe { _mm_loadu_si128(ptr.add(last).cast()) };
    classify_sse2(bytes, bias, max).map(|index| last + index)
}

// Return the first invalid lane index in `0..16`, or `None` if all lanes pass.
#[inline]
#[target_feature(enable = "sse2")]
fn classify_sse2(bytes: __m128i, bias: __m128i, max: __m128i) -> Option<usize> {
    // SSE2 only has signed byte comparisons (`cmpgt_epi8`). Adding
    // `bias = 128 - zero` (wrapping per byte) shifts the valid range to start
    // at `i8::MIN` (-128), so one signed comparison rejects both out-of-range
    // ends (shown for Phred+33, where `bias = 95` and `max = -35`):
    //
    // Input                  | After adding 95, viewed as i8
    // -----------------------+------------------------------
    // 0..=32 (below '!')     | 95..=127
    // 33..=126 ('!'..='~')   | -128..=-35
    // 127..=255 (above '~')  | -34..=94
    //
    // Valid bytes satisfy `shifted <= max` (-35 for Phred+33, -66 for Phred+64);
    // `cmpgt_epi8` sets invalid lanes to `0xFF` and valid lanes to `0x00`
    // (e.g. Phred+33 `[b'!', b' ', b'~', 127]` -> `[0, 255, 0, 255]`).
    let invalid = _mm_cmpgt_epi8(_mm_add_epi8(bytes, bias), max);
    // `movemask_epi8` packs each lane's MSB into bits 0..16 (e.g. `0b1010` ->
    // `trailing_zeros() == 1`). A zero mask means all 16 lanes passed.
    let mask = _mm_movemask_epi8(invalid) as u32;
    (mask != 0).then(|| mask.trailing_zeros() as usize)
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_byte_is_classified_across_block_boundaries_and_alignments() {
        let checks = supported_kernels();
        for length in 0..=150 {
            for offset in [0, 1, 15, 31, 63] {
                for (zero, fill) in [(b'!', b'!'), (b'!', b'~'), (b'@', b'@'), (b'@', b'~')] {
                    let mut storage = vec![fill; length + offset];
                    let bytes = &mut storage[offset..];
                    for &(name, check) in &checks {
                        // SAFETY: `supported_kernels` only returns kernels whose CPU feature check passed.
                        assert_eq!(unsafe { check(bytes, zero) }, None, "{name}: {bytes:?}");
                    }
                    for index in 0..length {
                        for byte in 0..=u8::MAX {
                            bytes[index] = byte;
                            let expected = (!(zero..=b'~').contains(&byte)).then_some(index);
                            for &(name, check) in &checks {
                                // SAFETY: `supported_kernels` only returns kernels whose CPU feature check passed.
                                let found = unsafe { check(bytes, zero) };
                                assert_eq!(found, expected, "{name}: {bytes:?}");
                            }
                        }
                        bytes[index] = fill;
                    }
                }
            }
        }
    }

    #[test]
    fn multiple_invalid_bytes_report_the_earliest_input_position() {
        let checks = supported_kernels();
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
                            for &(name, check) in &checks {
                                // SAFETY: `supported_kernels` only returns kernels whose CPU feature check passed.
                                let found = unsafe { check(bytes, b'@') };
                                assert_eq!(found, expected, "{name}: {bytes:?}");
                            }
                        }
                    }
                }
            }
        }
    }

    type CheckFn = unsafe fn(&[u8], u8) -> Option<usize>;

    fn supported_kernels() -> Vec<(&'static str, CheckFn)> {
        let candidates: &[(&str, CheckFn, bool)] = &[
            ("SSE2", super::sse2, std::is_x86_feature_detected!("sse2")),
            ("AVX2", super::avx2, std::is_x86_feature_detected!("avx2")),
            (
                "AVX-512",
                super::avx512,
                std::is_x86_feature_detected!("avx512bw"),
            ),
        ];
        candidates
            .iter()
            .filter(|&&(_, _, available)| available)
            .map(|&(name, check, _)| (name, check))
            .collect()
    }
}
