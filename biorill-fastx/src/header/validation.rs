use memchr::{memchr, memchr2};

use crate::error::HeaderError;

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
