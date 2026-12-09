#[cfg(target_arch = "aarch64")]
mod aarch64;
#[cfg(all(feature = "nightly", target_arch = "arm", target_feature = "v7"))]
mod armv7;
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
mod wasm32;
#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
mod x86_64;

// On 32-bit ARM, `multiversion` emits `#[target_feature(enable = "neon")]` and
// `is_arm_feature_detected!("neon")`, both of which require nightly Rust even if
// NEON is never chosen at runtime. Use the SWAR fallback directly unless building
// for ARMv7 with our `nightly` feature enabled.
#[cfg(all(
    target_arch = "arm",
    not(all(feature = "nightly", target_feature = "v7"))
))]
pub(super) use self::check_quality_swar as check_quality;

// `match_target!` picks one SIMD kernel per generated function clone at compile
// time. When runtime dispatch is needed, `multiversion` checks targets in the
// order listed below and caches the first one the CPU supports. If the build
// target already enables the first matching target, no runtime check is emitted.
// On Wasm, SIMD128 is selected at compile time only.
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
            // SAFETY: `multiversion` enters this arm only when AVX-512BW (which
            // implies AVX-512F) is enabled at compile time or confirmed by
            // runtime CPU detection.
            unsafe { x86_64::avx512(quality, zero) }
        },
        "x86_64+avx2" | "x86+avx2" => {
            // SAFETY: `multiversion` confirms AVX2 support before calling this version.
            unsafe { x86_64::avx2(quality, zero) }
        },
        "x86_64+sse2" | "x86+sse2" => {
            // SAFETY: `multiversion` confirms SSE2 support before calling this version.
            unsafe { x86_64::sse2(quality, zero) }
        },
        "aarch64+neon" => {
            // SAFETY: `multiversion` confirms AArch64 NEON support before calling this version.
            unsafe { aarch64::neon(quality, zero) }
        },
        "arm+neon" => {
            // SAFETY: this module is compiled with `target_feature = "v7"` and
            // `multiversion` confirms ARMv7 NEON support before calling this version.
            unsafe { armv7::neon(quality, zero) }
        },
        "wasm32+simd128" => {
            // SAFETY: this arm is compiled only when `target_feature = "simd128"` is enabled.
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
    // SWAR checks one `usize` at a time (8 bytes on 64-bit, 4 bytes on 32-bit).
    const WORD_BYTES: usize = (usize::BITS / 8) as usize;
    // Broadcast the lower bound ('!' or '@'), +1, and the per-byte MSB mask (0x80).
    let lower_bound = usize::from_le_bytes([zero; WORD_BYTES]);
    const INCREMENT: usize = usize::from_le_bytes([1; WORD_BYTES]);
    const HIGH_BITS: usize = usize::from_le_bytes([1 << 7; WORD_BYTES]);

    let (chunks, tail) = quality.as_chunks::<WORD_BYTES>();
    for (block_index, chunk) in chunks.iter().enumerate() {
        // Pack bytes in little-endian order so byte 0 sits in the least
        // significant byte on both little- and big-endian targets.
        let word = usize::from_le_bytes(*chunk);
        // For each byte b (with no incoming borrow or carry), bit 7 behaves as
        // follows (shown for Phred+33, where lower_bound = b'!' = 33):
        //
        // Byte value                 | b | b - b'!' | b + 1
        // ---------------------------+---+----------+------
        // 0..=32 (below '!')         | 0 |    1     |   0
        // 33..=126 ('!' through '~') | 0 |    0     |   0
        // 127 (ASCII DEL)            | 0 |    0     |   1
        // 128..=255 (non-ASCII)      | 1 |    *     |   *
        //
        // Subtracting `lower_bound` sets bit 7 for bytes below `zero`; adding 1
        // turns 127 into 128 (setting bit 7); bytes >= 128 already have bit 7
        // set. ORing all three flags every out-of-range byte (`*` = don't care).
        //
        // Because arithmetic runs across the whole word, a borrow or carry from
        // an invalid byte can spill into higher (later) bytes. Valid bytes
        // before the first invalid byte never produce a borrow or carry, so the
        // lowest set bit in `mask` always identifies the first invalid byte.
        let invalid = word | word.wrapping_sub(lower_bound) | word.wrapping_add(INCREMENT);
        let mask = invalid & HIGH_BITS;
        if mask != 0 {
            // High bits sit at bit positions 7, 15, 23, 31, ..., so
            // `trailing_zeros() / 8` gives the byte index directly
            // (e.g. for `b"III IIII"`, 31 / 8 = 3; no byte rescan needed).
            let in_block = (mask.trailing_zeros() / 8) as usize;
            return Some(block_index * WORD_BYTES + in_block);
        }
    }

    // All full words passed; scan the remaining short tail byte by byte.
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
