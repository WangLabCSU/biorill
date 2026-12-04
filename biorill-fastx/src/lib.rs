//! Read, edit, and write [FASTA](fasta) and [FASTQ](fastq) records.
//!
//! FASTQ fields keep the full header; FASTQ parts store the sequence ID and description separately.
//! With Rust nightly, enable the `nightly` feature to use `Read::read_buf`
//! when filling either reader. On 32-bit ARMv7 targets, this feature also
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
pub mod fasta;
pub mod fastq;
mod header;
mod sequence;

pub use self::header::{Header, HeaderBytesView, HeaderParts, HeaderStrView};
