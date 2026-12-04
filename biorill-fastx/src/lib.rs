//! Read, edit, and write four-line [FASTQ](fastq) records.
//!
//! With Rust nightly, enable the `nightly` feature to use `Read::read_buf`
//! when filling the reader. On 32-bit ARMv7 targets, this feature also
//! lets FASTQ quality checks use NEON when the CPU supports it.
#![deny(unnameable_types, unreachable_pub)]
#![cfg_attr(
    all(feature = "nightly", target_arch = "arm", target_feature = "v7"),
    feature(
        arm_target_feature,
        stdarch_arm_feature_detection,
        stdarch_arm_neon_intrinsics
    )
)]

pub mod error;
pub mod fastq;
mod header;
mod sequence;

pub use self::header::{Header, HeaderBytesView, HeaderParts, HeaderStrView};
