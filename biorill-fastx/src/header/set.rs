use std::mem;

#[cfg(feature = "bytes")]
use bytes::{Buf, Bytes, BytesMut};
use memchr::memchr;

use super::validation::{check_description, check_seqid};
use super::{Header, HeaderParts};
use crate::error::HeaderError;

impl<'a> Header<&'a [u8]> {
    /// Replaces the ID and borrows the description from its original slice.
    ///
    /// # Errors
    /// A space or line feed in the new ID leaves the header unchanged.
    #[inline]
    pub fn set_id(&mut self, id: &'a [u8]) -> Result<(), HeaderError> {
        check_seqid(id)?;
        let description = match self.0 {
            HeaderParts::Full(header) => match memchr(b' ', header) {
                Some(space) if space + 1 < header.len() => {
                    // SAFETY: the byte after the space is inside this slice.
                    unsafe { header.get_unchecked(space + 1..) }
                }
                _ => &[],
            },
            HeaderParts::Split { description, .. } => description,
        };
        self.0 = HeaderParts::Split { id, description };
        Ok(())
    }

    /// Replaces the description and borrows the original ID. An empty value removes the description.
    ///
    /// # Errors
    /// A line feed in the new description leaves the header unchanged.
    #[inline]
    pub fn set_desc(&mut self, description: &'a [u8]) -> Result<(), HeaderError> {
        check_description(description)?;
        let id = match self.0 {
            HeaderParts::Full(header) => match memchr(b' ', header) {
                // SAFETY: the space is a byte in this slice.
                Some(space) => unsafe { header.get_unchecked(..space) },
                None => header,
            },
            HeaderParts::Split { id, .. } => id,
        };
        self.0 = HeaderParts::Split { id, description };
        Ok(())
    }
}

impl<'a> Header<&'a str> {
    /// Replaces the ID and borrows the description from its original text.
    ///
    /// # Errors
    /// A space or line feed in the new ID leaves the header unchanged.
    #[inline]
    pub fn set_id(&mut self, id: &'a str) -> Result<(), HeaderError> {
        check_seqid(id.as_bytes())?;
        let description = match self.0 {
            HeaderParts::Full(header) => match header.split_once(' ') {
                Some((_, desc)) if !desc.is_empty() => desc,
                _ => "",
            },
            HeaderParts::Split { description, .. } => description,
        };
        self.0 = HeaderParts::Split { id, description };
        Ok(())
    }

    /// Replaces the description and borrows the original ID. An empty value removes the description.
    ///
    /// # Errors
    /// A line feed in the new description leaves the header unchanged.
    #[inline]
    pub fn set_desc(&mut self, description: &'a str) -> Result<(), HeaderError> {
        check_description(description.as_bytes())?;
        let id = match self.0 {
            HeaderParts::Full(header) => header.split_once(' ').map_or(header, |(id, _)| id),
            HeaderParts::Split { id, .. } => id,
        };
        self.0 = HeaderParts::Split { id, description };
        Ok(())
    }
}

impl Header<Vec<u8>> {
    /// Replaces the ID and keeps the description.
    /// Replacing the ID in a complete header takes linear time in the worst case.
    ///
    /// # Errors
    /// A space or line feed in the new ID leaves the header unchanged.
    pub fn set_id(&mut self, id: Vec<u8>) -> Result<(), HeaderError> {
        check_seqid(&id)?;
        match &mut self.0 {
            HeaderParts::Split { id: current, .. } => *current = id,
            HeaderParts::Full(header) => {
                let description = match memchr(b' ', header) {
                    Some(space) if space + 1 < header.len() => {
                        drop(header.drain(..=space));
                        mem::take(header)
                    }
                    _ => Vec::new(),
                };
                self.0 = HeaderParts::Split { id, description };
            }
        }
        Ok(())
    }

    /// Replaces the description and keeps the ID. An empty value removes the description.
    ///
    /// # Errors
    /// A line feed in the new description leaves the header unchanged.
    pub fn set_desc(&mut self, description: Vec<u8>) -> Result<(), HeaderError> {
        check_description(&description)?;
        match &mut self.0 {
            HeaderParts::Split {
                description: current,
                ..
            } => *current = description,
            HeaderParts::Full(header) => {
                if let Some(space) = memchr(b' ', header) {
                    header.truncate(space);
                }
                self.0 = HeaderParts::Split {
                    id: mem::take(header),
                    description,
                };
            }
        }
        Ok(())
    }
}

impl Header<String> {
    /// Replaces the ID and keeps the description.
    /// Replacing the ID in a complete header takes linear time in the worst case.
    ///
    /// # Errors
    /// A space or line feed in the new ID leaves the header unchanged.
    pub fn set_id(&mut self, id: String) -> Result<(), HeaderError> {
        check_seqid(id.as_bytes())?;
        match &mut self.0 {
            HeaderParts::Split { id: current, .. } => *current = id,
            HeaderParts::Full(header) => {
                let description = match memchr(b' ', header.as_bytes()) {
                    Some(space) if space + 1 < header.len() => {
                        drop(header.drain(..=space));
                        mem::take(header)
                    }
                    _ => String::new(),
                };
                self.0 = HeaderParts::Split { id, description };
            }
        }
        Ok(())
    }

    /// Replaces the description and keeps the ID. An empty value removes the description.
    ///
    /// # Errors
    /// A line feed in the new description leaves the header unchanged.
    pub fn set_desc(&mut self, description: String) -> Result<(), HeaderError> {
        check_description(description.as_bytes())?;
        match &mut self.0 {
            HeaderParts::Split {
                description: current,
                ..
            } => *current = description,
            HeaderParts::Full(header) => {
                if let Some(space) = memchr(b' ', header.as_bytes()) {
                    header.truncate(space);
                }
                self.0 = HeaderParts::Split {
                    id: mem::take(header),
                    description,
                };
            }
        }
        Ok(())
    }
}

#[cfg(feature = "bytes")]
impl Header<Bytes> {
    /// Replaces the ID without copying the description.
    ///
    /// # Errors
    /// A space or line feed in the new ID leaves the header unchanged.
    pub fn set_id(&mut self, id: Bytes) -> Result<(), HeaderError> {
        check_seqid(&id)?;
        match &mut self.0 {
            HeaderParts::Split { id: current, .. } => *current = id,
            HeaderParts::Full(header) => {
                let description = match memchr(b' ', header) {
                    Some(space) if space + 1 < header.len() => {
                        header.advance(space + 1);
                        mem::take(header)
                    }
                    _ => Bytes::new(),
                };
                self.0 = HeaderParts::Split { id, description };
            }
        }
        Ok(())
    }

    /// Replaces the description and keeps the ID. An empty value removes the description.
    ///
    /// # Errors
    /// A line feed in the new description leaves the header unchanged.
    pub fn set_desc(&mut self, description: Bytes) -> Result<(), HeaderError> {
        check_description(&description)?;
        match &mut self.0 {
            HeaderParts::Split {
                description: current,
                ..
            } => *current = description,
            HeaderParts::Full(header) => {
                if let Some(space) = memchr(b' ', header) {
                    header.truncate(space);
                }
                self.0 = HeaderParts::Split {
                    id: mem::take(header),
                    description,
                };
            }
        }
        Ok(())
    }
}

#[cfg(feature = "bytes")]
impl Header<BytesMut> {
    /// Replaces the ID without copying the description.
    ///
    /// # Errors
    /// A space or line feed in the new ID leaves the header unchanged.
    pub fn set_id(&mut self, id: BytesMut) -> Result<(), HeaderError> {
        check_seqid(&id)?;
        match &mut self.0 {
            HeaderParts::Split { id: current, .. } => *current = id,
            HeaderParts::Full(header) => {
                let description = match memchr(b' ', header) {
                    Some(space) if space + 1 < header.len() => {
                        header.advance(space + 1);
                        mem::take(header)
                    }
                    _ => BytesMut::new(),
                };
                self.0 = HeaderParts::Split { id, description };
            }
        }
        Ok(())
    }

    /// Replaces the description and keeps the ID. An empty value removes the description.
    ///
    /// # Errors
    /// A line feed in the new description leaves the header unchanged.
    pub fn set_desc(&mut self, description: BytesMut) -> Result<(), HeaderError> {
        check_description(&description)?;
        match &mut self.0 {
            HeaderParts::Split {
                description: current,
                ..
            } => *current = description,
            HeaderParts::Full(header) => {
                if let Some(space) = memchr(b' ', header) {
                    header.truncate(space);
                }
                self.0 = HeaderParts::Split {
                    id: mem::take(header),
                    description,
                };
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #[cfg(feature = "bytes")]
    use bytes::{Bytes, BytesMut};

    use super::{Header, HeaderError, HeaderParts};

    #[test]
    fn set_id_keeps_the_description_in_the_original_vector() {
        let bytes = b"old\t  description".to_vec();
        let allocation = bytes.as_ptr();
        let mut header = Header::new(bytes).unwrap();
        header.set_id(b"new".to_vec()).unwrap();
        let (id, description) = header.components();
        assert_eq!(id, b"new");

        assert_eq!(description, b" description");
        assert_eq!(description.as_ptr(), allocation);
    }

    #[test]
    fn set_id_drops_the_old_vector_when_there_is_no_description() {
        for original in ["old", "old "] {
            let mut header = Header::new(original.as_bytes().to_vec()).unwrap();
            header.set_id(b"new".to_vec()).unwrap();
            let HeaderParts::Split { id, description } = header.into_parts() else {
                panic!("expected split fields after editing the ID");
            };
            assert_eq!(id, b"new");
            assert_eq!(description.capacity(), 0);
        }
    }

    #[test]
    fn set_desc_keeps_the_borrowed_id() {
        let text = "读\t旧 描述";
        let mut header = Header::new(text).unwrap();
        header.set_desc("新").unwrap();
        assert_eq!(header.components(), ("读\t旧".as_bytes(), "新".as_bytes()));
        assert_eq!(header.id().as_ptr(), text.as_ptr());
        header.set_desc("").unwrap();
        assert_eq!(header.components(), ("读\t旧".as_bytes(), b"".as_slice()));
    }

    #[test]
    fn invalid_replacements_leave_the_full_header_intact() {
        let mut header = Header::new("old\tnote").unwrap();
        assert!(matches!(
            header.set_id("bad\nid"),
            Err(HeaderError::InvalidSeqid)
        ));
        assert!(matches!(
            header.set_desc("bad\nline"),
            Err(HeaderError::InvalidDescription {
                index: 3,
                byte: b'\n'
            })
        ));
        assert_eq!(header, Header::new("old\tnote").unwrap());
    }

    #[test]
    fn editing_a_string_returns_independently_owned_fields() {
        let mut header = String::from("旧标识 原描述");
        header.reserve(32);
        let allocation = header.as_ptr();
        let mut header = Header::new(header).unwrap();
        header.set_id(String::from("new")).unwrap();
        let HeaderParts::Split { id, description } = header.0 else {
            panic!("expected split text");
        };

        assert_eq!(id, "new");
        assert_eq!(description, "原描述");
        assert_eq!(description.as_ptr(), allocation);
    }

    #[test]
    fn adding_a_description_after_removal_uses_a_space() {
        let mut header = Header::new("old note").unwrap();
        header.set_desc("").unwrap();
        header.set_desc("new").unwrap();
        assert_eq!(header.to_string(), "old new");
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn set_desc_keeps_the_id_in_shared_bytes() {
        let original = Bytes::from(Vec::from(b"old\tid note"));
        let mut header = Header::new(original.clone()).unwrap();
        header.set_desc(Bytes::from_static(b"new")).unwrap();
        assert_eq!(
            header.components(),
            (b"old\tid".as_slice(), b"new".as_slice())
        );
        assert_eq!(header.id().as_ptr(), original.as_ptr());
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn set_id_keeps_the_description_in_the_original_bytes_mut_buffer() {
        let bytes = BytesMut::from(&b"r \xff"[..]);
        let original = bytes[2..].as_ptr();
        let mut header = Header::new(bytes).unwrap();
        header.set_id(BytesMut::from("new")).unwrap();
        let (id, description) = header.components();
        assert_eq!(id, b"new");

        assert_eq!(description, b"\xff");
        assert_eq!(description.as_ptr(), original);
    }
}
