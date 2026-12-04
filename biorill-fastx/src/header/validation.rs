use memchr::{memchr, memchr2};

use crate::error::HeaderError;

pub(crate) fn check_header(header: &[u8]) -> Result<(), HeaderError> {
    if let Some(index) = memchr(b'\n', header) {
        return Err(HeaderError::InvalidHeader { index, byte: b'\n' });
    }
    Ok(())
}

pub(crate) fn check_seqid(seqid: &[u8]) -> Result<(), HeaderError> {
    if memchr2(b' ', b'\n', seqid).is_some() {
        return Err(HeaderError::InvalidSeqid);
    }
    Ok(())
}

pub(crate) fn check_description(description: &[u8]) -> Result<(), HeaderError> {
    if let Some(index) = memchr(b'\n', description) {
        return Err(HeaderError::InvalidDescription { index, byte: b'\n' });
    }
    Ok(())
}
