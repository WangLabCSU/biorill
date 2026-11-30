use multiversion::{multiversion, target::match_target};

#[cfg(target_arch = "aarch64")]
mod aarch64;
#[cfg(all(target_arch = "arm", target_feature = "v7"))]
mod armv7;
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
mod wasm32;
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
mod x86_64;

// Each compiled version calls its native kernel directly. multiversion handles
// runtime detection and caches the selected version; match_target is resolved
// at compile time. Wasm selects SIMD128 only through compilation target features.
#[multiversion(
    targets(
        "x86_64+avx512bw", "x86+avx512bw",
        "x86_64+avx2", "x86+avx2",
        "x86_64+sse2", "x86+sse2",
        "aarch64+neon", "arm+neon"
    ),
    // When a feature is already part of the target, the generated dispatcher
    // can disappear while leaving an unused target clone.
    attrs(allow(dead_code))
)]
pub(in crate::domain) fn check_quality(quality: &[u8]) -> Option<usize> {
    match_target! {
        "x86_64+avx512bw" | "x86+avx512bw" => {
            // SAFETY: this version enables AVX-512BW, which implies AVX-512F.
            // multiversion selects it only when the compilation target or
            // runtime detection supports its required features.
            unsafe { x86_64::avx512(quality) }
        },
        "x86_64+avx2" | "x86+avx2" => {
            // SAFETY: multiversion establishes AVX2 support for this version.
            unsafe { x86_64::avx2(quality) }
        },
        "x86_64+sse2" | "x86+sse2" => {
            // SAFETY: multiversion establishes SSE2 support for this version.
            unsafe { x86_64::sse2(quality) }
        },
        "aarch64+neon" => {
            // SAFETY: multiversion establishes NEON support for this version.
            unsafe { aarch64::neon(quality) }
        },
        "arm+neon" => {
            // Rust exposes these intrinsics only for ARMv7 compilation targets
            // or later. This cfg controls their availability, not CPU detection.
            #[cfg(target_feature = "v7")]
            // SAFETY: the compilation target enables ARMv7, and multiversion
            // establishes NEON support for this version.
            unsafe { armv7::neon(quality) }

            #[cfg(not(target_feature = "v7"))]
            { check_quality_swar(quality) }
        },
        "wasm32+simd128" => {
            // SAFETY: this branch exists only when the target enables SIMD128.
            unsafe { wasm32::simd128(quality) }
        },
        _ => check_quality_swar(quality),
    }
}

#[inline(always)]
fn check_quality_fallback(quality: &[u8]) -> Option<usize> {
    quality.iter().position(|byte| !byte.is_ascii_graphic())
}

#[inline]
#[allow(
    dead_code,
    reason = "the compilation target may make SIMD unconditional"
)]
fn check_quality_swar(quality: &[u8]) -> Option<usize> {
    // SWAR checks several bytes with ordinary integer operations: one usize
    // holds 8 bytes on a 64-bit target, or 4 on a 32-bit target.
    const WORD_BYTES: usize = (usize::BITS / 8) as usize;
    // Repeat each constant in every byte of the word: the lower bound is
    // '!' (33), the increment is 1, and the high-bit mask is 128
    // (binary 10000000), selecting each byte's highest bit.
    const LOWER_BOUND: usize = usize::from_le_bytes([b'!'; WORD_BYTES]);
    const INCREMENT: usize = usize::from_le_bytes([1; WORD_BYTES]);
    const HIGH_BITS: usize = usize::from_le_bytes([1 << 7; WORD_BYTES]);

    let (chunks, tail) = quality.as_chunks::<WORD_BYTES>();
    for (block_index, chunk) in chunks.iter().enumerate() {
        // Put the first input byte in the least significant byte of the
        // integer, even on big-endian targets. This packs the bytes for
        // arithmetic; it does not parse their text as a number.
        let word = usize::from_le_bytes(*chunk);
        // For a byte b with no incoming borrow/carry, the high bits are:
        //
        // Byte value                | b | b - b'!' | b + 1
        // --------------------------+---+----------+------
        // 0..=32 (below '!')         | 0 |    1     |   0
        // 33..=126 ('!' through '~') | 0 |    0     |   0
        // 127 (ASCII DEL)            | 0 |    0     |   1
        // 128..=255 (non-ASCII)      | 1 |    *     |   *
        //
        // Subtraction wraps bytes below b'!' into 223..=255; adding 1
        // turns 127 into 128. Bytes >=128 already have their high bit set.
        // OR combines these three checks; * means that value is irrelevant.
        //
        // Arithmetic acts on the whole word, so borrows/carries can cross
        // byte boundaries toward more significant bytes. With little-endian
        // packing, these are later input bytes. Bytes before the first
        // invalid byte are valid and generate neither borrow nor carry,
        // so the table applies up to and including that first invalid byte.
        // Later valid bytes may also be flagged, but the lowest set bit of
        // the masked result always belongs to the first invalid byte.
        let invalid = word | word.wrapping_sub(LOWER_BOUND) | word.wrapping_add(INCREMENT);
        let mask = invalid & HIGH_BITS;
        if mask != 0 {
            // Markers occupy bit 7 of each byte: 7, 15, 23, 31, ... .
            // Dividing the first marker's bit index by 8 gives its byte
            // index. For b"III IIII", 31 / 8 = 3; no byte rescan is needed.
            let in_block = (mask.trailing_zeros() / 8) as usize;
            return Some(block_index * WORD_BYTES + in_block);
        }
    }

    // Full blocks passed; only the remaining short tail needs byte checks.
    let offset = quality.len() - tail.len();
    check_quality_fallback(tail).map(|index| offset + index)
}

#[cfg(test)]
mod tests {
    use super::{check_quality, check_quality_swar};

    type CheckFn = unsafe fn(&[u8]) -> Option<usize>;

    fn supported_checks() -> Vec<(&'static str, CheckFn)> {
        let candidates: &[(&str, CheckFn, bool)] = &[
            ("automatic", check_quality, true),
            ("SWAR", check_quality_swar, true),
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            (
                "SSE2",
                super::x86_64::sse2,
                std::is_x86_feature_detected!("sse2"),
            ),
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            (
                "AVX2",
                super::x86_64::avx2,
                std::is_x86_feature_detected!("avx2"),
            ),
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            (
                "AVX-512",
                super::x86_64::avx512,
                std::is_x86_feature_detected!("avx512bw"),
            ),
            #[cfg(target_arch = "aarch64")]
            (
                "NEON",
                super::aarch64::neon,
                std::arch::is_aarch64_feature_detected!("neon"),
            ),
            #[cfg(all(target_arch = "arm", target_feature = "v7"))]
            (
                "NEON",
                super::armv7::neon,
                std::arch::is_arm_feature_detected!("neon"),
            ),
            #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
            ("SIMD128", super::wasm32::simd128, true),
        ];
        candidates
            .iter()
            .filter(|&&(_, _, available)| available)
            .map(|&(name, check, _)| (name, check))
            .collect()
    }

    fn check_backends(bytes: &[u8], checks: &[(&str, CheckFn)]) {
        let expected = bytes.iter().position(|byte| !(b'!'..=b'~').contains(byte));
        for &(name, check) in checks {
            // SAFETY: supported_checks includes only kernels available on this
            // machine. All kernels accept arbitrary slices, including empty ones.
            assert_eq!(unsafe { check(bytes) }, expected, "{name}: {bytes:?}");
        }
    }

    #[test]
    fn every_byte_matches_reference_across_vector_boundaries_and_alignments() {
        let checks = supported_checks();
        for length in 0..=150 {
            for offset in [0, 1, 15, 31, 63] {
                for fill in *b"!~" {
                    let mut storage = vec![fill; length + offset];
                    let bytes = &mut storage[offset..];
                    check_backends(bytes, &checks);
                    for index in 0..length {
                        for byte in 0..=u8::MAX {
                            bytes[index] = byte;
                            check_backends(bytes, &checks);
                        }
                        bytes[index] = fill;
                    }
                }
            }
        }
    }

    #[test]
    fn multiple_errors_are_reported_in_input_order() {
        let checks = supported_checks();
        let positions = [0, 3, 4, 7, 8, 15, 16, 31, 32, 63, 64, 127, 128];
        for length in [4, 7, 8, 15, 16, 31, 32, 63, 64, 129] {
            for &first in positions.iter().filter(|&&index| index < length) {
                for &second in positions
                    .iter()
                    .filter(|&&index| first < index && index < length)
                {
                    for a in [0, b' ', 127, 128, 255] {
                        for b in [0, b' ', 127, 128, 255] {
                            let mut bytes = [b'I'; 129];
                            bytes[first] = a;
                            bytes[second] = b;
                            check_backends(&bytes[..length], &checks);
                        }
                    }
                }
            }
        }
    }
}
