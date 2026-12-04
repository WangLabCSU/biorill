use memchr::memchr;

mod quality;

use crate::fastq::error::{FastqError, LengthMismatch};
use crate::header;
use crate::sequence::iupac_mismatch;

#[inline(always)]
pub(super) fn check_header(header: &[u8]) -> Result<(), FastqError> {
    header::check_header(header)?;
    check_trailing_cr(header, "header")
}

#[inline(always)]
pub(super) fn check_seqid(seqid: &[u8], description: &[u8]) -> Result<(), FastqError> {
    header::check_seqid(seqid)?;
    if description.is_empty() {
        check_trailing_cr(seqid, "seqid")?;
    }
    Ok(())
}

#[inline(always)]
pub(super) fn check_desc(description: &[u8]) -> Result<(), FastqError> {
    if description.is_empty() {
        return Ok(());
    }
    header::check_description(description)?;
    check_trailing_cr(description, "description")
}

#[inline(always)]
pub(super) fn check_sequence(sequence: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = iupac_mismatch(sequence) {
        return Err(FastqError::InvalidSequence {
            index,
            // SAFETY: the scan returns the position of the first invalid byte in this slice.
            byte: unsafe { *sequence.get_unchecked(index) },
        });
    }
    Ok(())
}

#[inline(always)]
pub(super) fn check_sequence_format(sequence: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = memchr(b'\n', sequence) {
        return Err(FastqError::InvalidSequence { index, byte: b'\n' });
    }
    check_trailing_cr(sequence, "sequence")
}

#[inline(always)]
pub(super) fn check_separator(separator: &[u8]) -> Result<(), FastqError> {
    if separator.is_empty() {
        return Ok(());
    }
    if let Some(index) = memchr(b'\n', separator) {
        return Err(FastqError::InvalidSeparator { index, byte: b'\n' });
    }
    check_trailing_cr(separator, "separator")
}

#[inline(always)]
pub(super) fn check_quality(quality: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = quality::check_quality(quality) {
        return Err(FastqError::InvalidQuality {
            index,
            // SAFETY: the scan returns the position of the first invalid byte in this slice.
            byte: unsafe { *quality.get_unchecked(index) },
        });
    }
    Ok(())
}

#[inline(always)]
pub(super) fn check_quality_format(quality: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = memchr(b'\n', quality) {
        return Err(FastqError::InvalidQuality { index, byte: b'\n' });
    }
    check_trailing_cr(quality, "quality")
}

#[inline(always)]
fn check_trailing_cr(bytes: &[u8], field: &'static str) -> Result<(), FastqError> {
    if bytes.last() == Some(&b'\r') {
        return Err(FastqError::TrailingCarriageReturn {
            field,
            index: bytes.len() - 1,
        });
    }
    Ok(())
}

#[inline(always)]
pub(super) fn validate_lengths(sequence: &[u8], quality: &[u8]) -> Result<(), LengthMismatch> {
    if sequence.len() != quality.len() {
        return Err(LengthMismatch::new(sequence.len(), quality.len()));
    }
    Ok(())
}
