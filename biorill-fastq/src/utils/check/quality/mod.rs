#[cfg(target_arch = "aarch64")]
mod aarch64;
#[cfg(all(feature = "nightly", target_arch = "arm", target_feature = "v7"))]
mod armv7;
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
mod wasm32;
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
mod x86_64;

// On 32-bit ARM, multiversion generates #[target_feature(enable = "neon")] for
// `arm+neon` and uses is_arm_feature_detected!("neon") for runtime dispatch.
// Both require Rust nightly even if the CPU never selects the NEON version.
// Skip the macro and use SWAR directly unless this is ARMv7 with our `nightly` feature.
#[cfg(all(
    target_arch = "arm",
    not(all(feature = "nightly", target_feature = "v7"))
))]
pub(super) use self::check_quality_swar as check_quality;

// match_target selects a kernel at compile time for each generated version.
// When runtime dispatch is needed, multiversion selects the first supported
// target in the list below and caches that choice. If the compilation target
// already supports the first applicable target, runtime dispatch is unnecessary.
// Wasm selects SIMD128 only through compilation target features.
#[cfg(any(
    not(target_arch = "arm"),
    all(feature = "nightly", target_feature = "v7")
))]
#[multiversion::multiversion(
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
pub(super) fn check_quality(quality: &[u8], zero: u8) -> Option<usize> {
    multiversion::target::match_target! {
        "x86_64+avx512bw" | "x86+avx512bw" => {
            // SAFETY: this version enables AVX-512BW, which implies AVX-512F.
            // multiversion selects it only when the compilation target or
            // runtime detection supports its required features.
            unsafe { x86_64::avx512(quality, zero) }
        },
        "x86_64+avx2" | "x86+avx2" => {
            // SAFETY: multiversion establishes AVX2 support for this version.
            unsafe { x86_64::avx2(quality, zero) }
        },
        "x86_64+sse2" | "x86+sse2" => {
            // SAFETY: multiversion establishes SSE2 support for this version.
            unsafe { x86_64::sse2(quality, zero) }
        },
        "aarch64+neon" => {
            // SAFETY: multiversion establishes NEON support for this version.
            unsafe { aarch64::neon(quality, zero) }
        },
        "arm+neon" => {
            // SAFETY: the compilation target enables ARMv7, and multiversion
            // establishes NEON support for this version.
            unsafe { armv7::neon(quality, zero) }
        },
        "wasm32+simd128" => {
            // SAFETY: this branch exists only when the target enables SIMD128.
            unsafe { wasm32::simd128(quality, zero) }
        },
        _ => check_quality_swar(quality, zero),
    }
}

#[inline]
#[allow(
    dead_code,
    reason = "the compilation target may make SIMD unconditional"
)]
pub(super) fn check_quality_swar(quality: &[u8], zero: u8) -> Option<usize> {
    // SWAR checks several bytes with ordinary integer operations: one usize
    // holds 8 bytes on a 64-bit target, or 4 on a 32-bit target.
    const WORD_BYTES: usize = (usize::BITS / 8) as usize;
    // Repeat the encoding's lower bound ('!' or '@') in every byte of the word.
    // The increment is 1, and the high-bit mask is 128
    // (binary 10000000), selecting each byte's highest bit.
    let lower_bound = usize::from_le_bytes([zero; WORD_BYTES]);
    const INCREMENT: usize = usize::from_le_bytes([1; WORD_BYTES]);
    const HIGH_BITS: usize = usize::from_le_bytes([1 << 7; WORD_BYTES]);

    let (chunks, tail) = quality.as_chunks::<WORD_BYTES>();
    for (block_index, chunk) in chunks.iter().enumerate() {
        // Put the first input byte in the least significant byte of the
        // integer, even on big-endian targets. This packs the bytes for
        // arithmetic; it does not parse their text as a number.
        let word = usize::from_le_bytes(*chunk);
        // For Phred+33, a byte b with no incoming borrow/carry has these high bits:
        //
        // Byte value                | b | b - b'!' | b + 1
        // --------------------------+---+----------+------
        // 0..=32 (below '!')         | 0 |    1     |   0
        // 33..=126 ('!' through '~') | 0 |    0     |   0
        // 127 (ASCII DEL)            | 0 |    0     |   1
        // 128..=255 (non-ASCII)      | 1 |    *     |   *
        //
        // Subtraction wraps bytes below the lower bound into the high half; adding 1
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
        let invalid = word | word.wrapping_sub(lower_bound) | word.wrapping_add(INCREMENT);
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
    check_quality_fallback(tail, zero).map(|index| offset + index)
}

#[inline(always)]
fn check_quality_fallback(quality: &[u8], zero: u8) -> Option<usize> {
    quality
        .iter()
        .position(|byte| !(zero..=b'~').contains(byte))
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_byte_is_classified_across_block_boundaries_and_alignments() {
        type Check = fn(&[u8], u8) -> Option<usize>;
        let checks: [(&str, Check); 3] = [
            ("automatic", super::check_quality),
            ("SWAR", super::check_quality_swar),
            ("scalar", super::check_quality_fallback),
        ];
        for length in 0..=150 {
            for offset in [0, 1, 15, 31, 63] {
                for (zero, fill) in [(b'!', b'!'), (b'!', b'~'), (b'@', b'@'), (b'@', b'~')] {
                    let mut storage = vec![fill; length + offset];
                    let bytes = &mut storage[offset..];
                    for &(name, check) in &checks {
                        assert_eq!(check(bytes, zero), None, "{name}: {bytes:?}");
                    }
                    for index in 0..length {
                        for byte in 0..=u8::MAX {
                            bytes[index] = byte;
                            let expected = (!(zero..=b'~').contains(&byte)).then_some(index);
                            for &(name, check) in &checks {
                                assert_eq!(check(bytes, zero), expected, "{name}: {bytes:?}");
                            }
                        }
                        bytes[index] = fill;
                    }
                }
            }
        }
    }

    #[test]
    fn swar_reports_the_first_error_despite_borrows_and_carries() {
        const LENGTH: usize = 2 * size_of::<usize>() + 1;
        let invalid = [0, b'?', 127, 128, 255];
        for fill in *b"@~" {
            for first in 0..LENGTH {
                for second in first + 1..LENGTH {
                    for first_byte in invalid {
                        for second_byte in invalid {
                            let mut quality = [fill; LENGTH];
                            quality[first] = first_byte;
                            quality[second] = second_byte;
                            assert_eq!(super::check_quality_swar(&quality, b'@'), Some(first));
                        }
                    }
                }
            }
        }
    }
}
