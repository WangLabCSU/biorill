use memchr::{memchr, memchr2};
use stringbytes::StringBytes;

use crate::error::HeaderError;

#[inline(always)]
pub(crate) fn components(header: &[u8]) -> (&[u8], &[u8]) {
    match memchr(b' ', header) {
        // SAFETY: pos indexes the delimiter, so both ranges are in bounds.
        Some(pos) => unsafe { (header.get_unchecked(..pos), header.get_unchecked(pos + 1..)) },
        None => (header, &[]),
    }
}

#[inline(always)]
pub(crate) fn into_components(mut header: Vec<u8>) -> (Vec<u8>, Vec<u8>) {
    let Some(space) = memchr(b' ', &header) else {
        return (header, Vec::new());
    };
    let description = header.split_off(space + 1);
    header.truncate(space);
    (header, description)
}

pub(crate) fn join_vec(seqid: impl StringBytes, description: &[u8]) -> Vec<u8> {
    if description.is_empty() {
        return seqid.into_bytes();
    }
    let seqid = seqid.as_bytes();
    let mut header = Vec::with_capacity(seqid.len() + 1 + description.len());
    header.extend_from_slice(seqid);
    header.push(b' ');
    header.extend_from_slice(description);
    header
}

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

#[cfg(test)]
mod tests {
    use super::{components, join_vec};

    #[test]
    fn only_the_first_ascii_space_separates_the_sequence_id_and_description() {
        for (title, seqid, description) in [
            ("读  样本", "读", " 样本"),
            ("r\tnote", "r\tnote", ""),
            (" note", "", "note"),
            ("r ", "r", ""),
            ("", "", ""),
        ] {
            assert_eq!(
                components(title.as_bytes()),
                (seqid.as_bytes(), description.as_bytes())
            );
        }
    }

    #[test]
    fn join_vec_keeps_the_owned_id_buffer_when_the_description_is_empty() {
        let seqid = b"read1".to_vec();
        let ptr = seqid.as_ptr();
        let header = join_vec(seqid, b"");
        assert_eq!(header, b"read1");
        assert_eq!(header.as_ptr(), ptr);
    }
}
