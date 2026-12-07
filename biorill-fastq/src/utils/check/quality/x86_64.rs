#[cfg(target_arch = "x86")]
use std::arch::x86::*;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

// A byte lane is one numbered byte position inside a SIMD value. Lane 0
// receives the first byte loaded from memory, lane 1 the next byte, and so on.
// SSE2 uses 128-bit values (16 bytes), AVX2 256-bit values (32 bytes), and
// AVX-512 512-bit values (64 bytes). A short load can fill only part of a value.
// In the comparison names below, epi8 means signed bytes and epu8 unsigned
// bytes. The load/unpack names describe bit widths: 32 bits = 4 bytes,
// 64 bits = 8 bytes, and 128 bits = 16 bytes.

/// # Safety
/// The CPU and operating system must support AVX-512BW.
#[inline]
#[target_feature(enable = "avx512bw")]
pub(super) unsafe fn avx512(quality: &[u8], zero: u8) -> Option<usize> {
    let ptr = quality.as_ptr();
    let len = quality.len();
    // Repeat the unsigned-range offset and maximum across all 64 byte lanes.
    let lower = _mm512_set1_epi8(zero as i8);
    let max = _mm512_set1_epi8((b'~' - zero) as i8);

    if len < 64 {
        // Set one bit per input byte: len = 5 gives present = 0b0001_1111.
        // A right shift of 64 is invalid for u64; checked_shr returns None
        // for len = 0, and unwrap_or(0) makes the empty input's mask zero.
        let present = u64::MAX.checked_shr((64 - len) as u32).unwrap_or(0);
        // maskz_loadu_epi8 uses bit i of present to control byte lane i:
        //   1 -> read ptr[i] into lane i;
        //   0 -> put zero in lane i WITHOUT accessing ptr[i].
        // This loads only the existing bytes, even beside an inaccessible
        // memory page. 'z' means zero-fill; 'u' permits an unaligned address.
        // SAFETY: only enabled lanes access memory. Every enabled byte is
        // within quality, any alignment is allowed, and AVX-512BW is enabled.
        let bytes = unsafe { _mm512_maskz_loadu_epi8(present, ptr.cast()) };
        // Disabled lanes contain zero, which is invalid quality. Exclude
        // those lanes so padding cannot be reported as an input error.
        // With Phred+33 and [b'!', b' ', b'~'], present is 0b111. The comparison flags
        // byte 1 plus all padding lanes; AND with present leaves only 0b010.
        let mask = classify_avx512(bytes, lower, max) & present;
        // One set bit means one invalid byte; the lowest such bit is first.
        return (mask != 0).then(|| mask.trailing_zeros() as usize);
    }

    let last = len - 64;
    let mut start = 0;
    while start < last {
        // loadu_si512 reads all SIXTY-FOUR bytes, without a mask. Short
        // inputs took the masked branch above; these full loads are in bounds.
        // SAFETY: start < len - 64 leaves a complete vector inside quality.
        // loadu permits any alignment, and AVX-512BW is enabled.
        let bytes = unsafe { _mm512_loadu_si512(ptr.add(start).cast()) };
        let mask = classify_avx512(bytes, lower, max);
        if mask != 0 {
            // trailing_zeros gives the byte's position within this vector.
            return Some(start + mask.trailing_zeros() as usize);
        }
        start += 64;
    }
    // For len = 150, full loads checked 0..64 and 64..128. The final load
    // covers 86..150: previously checked overlap followed by the 22-byte tail.
    // SAFETY: len >= 64 and last = len - 64, so this vector ends at the slice
    // boundary. Its overlap with earlier vectors has already passed.
    let bytes = unsafe { _mm512_loadu_si512(ptr.add(last).cast()) };
    let mask = classify_avx512(bytes, lower, max);
    (mask != 0).then(|| last + mask.trailing_zeros() as usize)
}

// Return one invalid bit per byte lane. The caller masks out padding lanes
// before selecting the first invalid byte in a partially loaded vector.
#[inline]
#[target_feature(enable = "avx512bw")]
fn classify_avx512(bytes: __m512i, lower: __m512i, max: __m512i) -> u64 {
    // AVX-512BW compares unsigned bytes. Subtracting the encoding's lower
    // bound wraps independently in each byte lane. For example, with Phred+33:
    //
    // Input                  | After subtracting b'!' (33)
    // -----------------------+---------------------------
    // 0..=32 (below '!')      | 223..=255
    // 33..=126 ('!'..='~')    | 0..=93
    // 127..=255 (above '~')   | 94..=222
    //
    // Invalid bytes exceed max: 93 for Phred+33 or 62 for Phred+64.
    // cmpgt_epu8_mask returns a 64-bit integer directly: bit i is 1 when
    // shifted byte i exceeds max. Unlike SSE2/AVX2, it does not produce
    // byte flags first, so no movemask instruction is needed.
    _mm512_cmpgt_epu8_mask(_mm512_sub_epi8(bytes, lower), max)
}

/// # Safety
/// The CPU and operating system must support AVX2.
#[inline]
#[target_feature(enable = "avx2")]
pub(super) unsafe fn avx2(quality: &[u8], zero: u8) -> Option<usize> {
    let len = quality.len();
    if len < 32 {
        // Use the 16-byte kernel for inputs that cannot fill a 32-byte value.
        // It also handles 4..15 bytes with short loads and 0..3 bytewise.
        // SAFETY: AVX2 implies SSE2, and sse2 handles every slice length.
        return unsafe { sse2(quality, zero) };
    }

    let ptr = quality.as_ptr();
    // Repeat the signed-range bias and maximum across all 32 byte lanes.
    let bias = _mm256_set1_epi8(((1 << 7) - zero) as i8);
    let max = _mm256_set1_epi8((b'~' - zero) as i8 + i8::MIN);

    let last = len - 32;
    let mut start = 0;
    while start < last {
        // loadu_si256 reads THIRTY-TWO consecutive bytes into one value.
        // Unaligned addresses are allowed; a partial 32-byte read is not.
        // SAFETY: start < len - 32 leaves a complete vector inside quality.
        // loadu permits any alignment, and AVX2 is enabled.
        let bytes = unsafe { _mm256_loadu_si256(ptr.add(start).cast()) };
        if let Some(index) = classify_avx2(bytes, bias, max) {
            // Convert the position within this vector to an input position.
            return Some(start + index);
        }
        start += 32;
    }
    // End the last load at the slice boundary, not at the next multiple of 32.
    // For len = 150 it checks 118..150 after 0..128 passed: the first 10 bytes
    // overlap, and the other 22 bytes are the tail. No padding or overread.
    // SAFETY: len >= 32 and last = len - 32, so this vector ends at the slice
    // boundary. Any overlap with earlier vectors has already passed.
    let bytes = unsafe { _mm256_loadu_si256(ptr.add(last).cast()) };
    classify_avx2(bytes, bias, max).map(|index| last + index)
}

// Return the first invalid byte lane, or None when all thirty-two lanes pass.
// The caller supplies the repeated bias and maximum before entering the loop.
#[inline]
#[target_feature(enable = "avx2")]
fn classify_avx2(bytes: __m256i, bias: __m256i, max: __m256i) -> Option<usize> {
    // Apply the same signed-range shift as classify_sse2 to 32 byte lanes.
    // add_epi8 wraps independently in each lane; cmpgt_epi8 produces 255
    // for a shifted byte above max, and 0 for a valid quality byte.
    let invalid = _mm256_cmpgt_epi8(_mm256_add_epi8(bytes, bias), max);
    // movemask_epi8 collects each byte's highest bit into bit i of the
    // result. All 32 bits are used; the cast to u32 keeps bit 31 as a
    // flag rather than treating the integer as negative. For example,
    // 0b0010_1000 marks bytes 3 and 5; trailing_zeros() selects byte 3.
    let mask = _mm256_movemask_epi8(invalid) as u32;
    (mask != 0).then(|| mask.trailing_zeros() as usize)
}

/// # Safety
/// The CPU and operating system must support SSE2.
#[inline]
#[target_feature(enable = "sse2")]
pub(super) unsafe fn sse2(quality: &[u8], zero: u8) -> Option<usize> {
    let len = quality.len();
    if len < 4 {
        return super::check_quality_fallback(quality, zero);
    }

    let ptr = quality.as_ptr();
    // Shift the accepted range into the negative i8 values starting at -128.
    // set1 repeats the bias and maximum in all sixteen byte lanes.
    // classify_sse2 explains the wrapping addition and signed comparison.
    let bias = _mm_set1_epi8(((1 << 7) - zero) as i8);
    let max = _mm_set1_epi8((b'~' - zero) as i8 + i8::MIN);

    if len < 8 {
        let last = len - 4;
        // loadu_si32 reads exactly FOUR bytes into a 16-byte value and fills
        // the other twelve bytes with zero. ptr.cast() changes the pointer
        // type; ptr.add(last) advances by last input bytes, not vector widths.
        // SAFETY: 4 <= len < 8, so both four-byte loads stay inside quality.
        // These SSE2 loads permit any alignment and zero the other lanes.
        let prefix = unsafe { _mm_loadu_si32(ptr.cast()) };
        // SAFETY: last is len - 4, leaving four bytes for the unaligned load.
        let suffix = unsafe { _mm_loadu_si32(ptr.add(last).cast()) };
        // unpacklo_epi32 treats each value as four 32-bit groups and
        // interleaves their first two groups. Only each load's first group
        // comes from input: the result is [prefix: 4 B | suffix: 4 B | zeros: 8 B].
        let index = classify_sse2(_mm_unpacklo_epi32(prefix, suffix), bias, max)?;
        // For len = 7, lanes [0,1,2,3 | 4,5,6,7] hold input positions
        // [0,1,2,3 | 3,4,5,6]. Translate the suffix's position and ignore
        // the eight zero-filled lanes, which are not input bytes. Those zeros
        // fail the quality comparison, so an index >= 8 must become None.
        // For example, vector index 6 maps to input index 3 + (6 - 4) = 5.
        return match index {
            0..=3 => Some(index),
            4..=7 => Some(last + (index - 4)),
            _ => None,
        };
    }
    if len < 16 {
        let last = len - 8;
        // loadl_epi64 loads EIGHT bytes into the low half of a 16-byte value
        // and zeroes its upper half. Its pointer type is *const __m128i, but
        // the instruction still reads only eight bytes, with no alignment
        // requirement. The two loads cover both ends of this short input.
        // SAFETY: 8 <= len < 16; both eight-byte loads stay inside quality
        // and permit any alignment. This function enables SSE2.
        let prefix = unsafe { _mm_loadl_epi64(ptr.cast()) };
        // SAFETY: last is len - 8, leaving eight bytes for the unaligned load.
        let suffix = unsafe { _mm_loadl_epi64(ptr.add(last).cast()) };
        // unpacklo_epi64 joins the low eight bytes of prefix and suffix:
        // [prefix: 8 B | suffix: 8 B]. All sixteen lanes now contain input.
        // For len = 15 these are input positions [0..8 | 7..15]; byte 7 is
        // duplicated. An error in the overlap was already present in prefix.
        let index = classify_sse2(_mm_unpacklo_epi64(prefix, suffix), bias, max)?;
        // Lanes 8..16 hold the last eight input bytes, starting at last.
        // With len = 15, vector index 10 means input index 7 + (10 - 8) = 9.
        return Some(if index < 8 { index } else { last + (index - 8) });
    }

    let last = len - 16;
    let mut start = 0;
    // Check full vectors in input order. Reserve a final load at len - 16,
    // which covers the tail even when the input length is not a multiple of 16.
    while start < last {
        // loadu_si128 reads all SIXTEEN bytes starting at ptr + start.
        // The 'u' permits an address that is not aligned to sixteen bytes;
        // it does not permit reading past the end of the slice.
        // SAFETY: start < len - 16 leaves a complete vector inside quality.
        // loadu permits any alignment, and SSE2 is enabled.
        let bytes = unsafe { _mm_loadu_si128(ptr.add(start).cast()) };
        if let Some(index) = classify_sse2(bytes, bias, max) {
            // classify_sse2 returns a position within this vector, so add the
            // vector's input offset to return a position in quality.
            return Some(start + index);
        }
        start += 16;
    }
    // For len = 21, the loop checks 0..16 and this last load checks 5..21.
    // Bytes 5..16 are checked twice; they already passed, so any error found
    // here belongs to the tail. Exactly 16 bytes uses only this final load.
    // SAFETY: len >= 16 and last = len - 16, so this unaligned vector ends
    // exactly at the slice boundary. Its overlap has already passed.
    let bytes = unsafe { _mm_loadu_si128(ptr.add(last).cast()) };
    classify_sse2(bytes, bias, max).map(|index| last + index)
}

// Return the first invalid byte lane, or None when all sixteen lanes pass.
// The caller repeats the bias and maximum once, before scanning input blocks.
// Short-input callers translate the lane index and discard padding results.
#[inline]
#[target_feature(enable = "sse2")]
fn classify_sse2(bytes: __m128i, bias: __m128i, max: __m128i) -> Option<usize> {
    // SSE2 has a SIGNED byte comparison. Move the accepted interval to the
    // start of the signed i8 range so one comparison can reject both ends.
    // bias = 128 - zero. add_epi8 adds it independently in each byte, wrapping
    // at 256. For Phred+33 the bias is 95, giving these signed values:
    //
    // Input                  | After adding 95, viewed as i8
    // -----------------------+-----------------------------
    // 0..=32 (below '!')      | 95..=127
    // 33..=126 ('!'..='~')    | -128..=-35
    // 127..=255 (above '~')   | -34..=94
    //
    // Valid values start at i8::MIN and end at max (-35 for Phred+33
    // or -66 for Phred+64). Invalid values exceed max.
    // cmpgt_epi8 marks each such lane with byte 255 (all bits set);
    // valid lanes become 0. With Phred+33 and [b'!', b' ', b'~', 127], the flags are
    // [0, 255, 0, 255]. This also rejects every non-ASCII input byte.
    let invalid = _mm_cmpgt_epi8(_mm_add_epi8(bytes, bias), max);
    // movemask_epi8 takes each byte's highest bit and places it in bit i
    // of an integer. Only the lowest sixteen bits are used. The example
    // above gives low bits 0b1010, so trailing_zeros() returns position 1.
    // A zero mask means all sixteen lanes passed; then(...) returns None.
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
                        // SAFETY: supported_kernels includes only available CPU features.
                        assert_eq!(unsafe { check(bytes, zero) }, None, "{name}: {bytes:?}");
                    }
                    for index in 0..length {
                        for byte in 0..=u8::MAX {
                            bytes[index] = byte;
                            let expected = (!(zero..=b'~').contains(&byte)).then_some(index);
                            for &(name, check) in &checks {
                                // SAFETY: supported_kernels includes only available CPU features.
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
                                // SAFETY: supported_kernels includes only available CPU features.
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
