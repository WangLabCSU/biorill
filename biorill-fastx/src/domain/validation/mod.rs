use memchr::{memchr, memchr2};

mod quality;
mod sequence;

use crate::error::{FastqError, HeaderError, LengthMismatch};

pub(super) fn check_header(header: &[u8]) -> Result<(), HeaderError> {
    if let Some(index) = memchr(b'\n', header) {
        return Err(HeaderError::InvalidHeader { index, byte: b'\n' });
    }
    Ok(())
}

pub(super) fn check_id(id: &[u8]) -> Result<(), HeaderError> {
    if memchr2(b' ', b'\n', id).is_some() {
        return Err(HeaderError::InvalidId);
    }
    Ok(())
}

pub(super) fn check_description(description: &[u8]) -> Result<(), HeaderError> {
    if let Some(index) = memchr(b'\n', description) {
        return Err(HeaderError::InvalidDescription { index, byte: b'\n' });
    }
    Ok(())
}

#[inline]
pub(super) fn check_sequence(sequence: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = sequence::check_sequence(sequence) {
        return Err(FastqError::InvalidSequence {
            index,
            // SAFETY: the scan returns the position of the first invalid byte in this slice.
            byte: unsafe { *sequence.get_unchecked(index) },
        });
    }
    Ok(())
}

pub(super) fn check_sequence_line(sequence: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = memchr(b'\n', sequence) {
        return Err(FastqError::InvalidSequence { index, byte: b'\n' });
    }
    Ok(())
}

pub(super) fn check_separator(separator: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = memchr(b'\n', separator) {
        return Err(FastqError::InvalidSeparator { index, byte: b'\n' });
    }
    Ok(())
}

#[inline]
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

pub(super) fn check_quality_line(quality: &[u8]) -> Result<(), FastqError> {
    if let Some(index) = memchr(b'\n', quality) {
        return Err(FastqError::InvalidQuality { index, byte: b'\n' });
    }
    Ok(())
}

pub(super) fn validate_lengths(sequence: &[u8], quality: &[u8]) -> Result<(), LengthMismatch> {
    if sequence.len() != quality.len() {
        return Err(LengthMismatch::new(sequence.len(), quality.len()));
    }
    Ok(())
}
