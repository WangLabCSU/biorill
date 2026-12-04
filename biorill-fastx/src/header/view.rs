use memchr::memchr;

use super::{Header, HeaderParts};

/// A read-only header whose ID and description borrow the source bytes.
/// Borrow one with [`Header::bytes_view`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HeaderBytesView<'a> {
    header: Header<&'a [u8]>,
}

impl<'a> From<Header<&'a [u8]>> for HeaderBytesView<'a> {
    /// Creates a view borrowing the header's original bytes.
    #[inline]
    fn from(header: Header<&'a [u8]>) -> Self {
        Self { header }
    }
}

impl<'a> HeaderBytesView<'a> {
    /// Borrows the ID up to the first ASCII space in a complete header.
    #[inline]
    pub fn id(&self) -> &'a [u8] {
        match self.header.0 {
            HeaderParts::Full(header) => match memchr(b' ', header) {
                None => header,
                // SAFETY: pos indexes a space in this header.
                Some(pos) => unsafe { header.get_unchecked(..pos) },
            },
            HeaderParts::Split { id, .. } => id,
        }
    }

    /// Borrows the bytes after the first ASCII space, or an empty slice if there is no description.
    #[inline]
    pub fn desc(&self) -> &'a [u8] {
        match self.header.0 {
            HeaderParts::Full(header) => match memchr(b' ', header) {
                // SAFETY: pos indexes a space, so the suffix can start at pos + 1.
                Some(pos) => unsafe { header.get_unchecked(pos + 1..) },
                None => b"",
            },
            HeaderParts::Split { description, .. } => description,
        }
    }

    /// Borrows the ID and description as a pair.
    #[inline]
    pub fn components(&self) -> (&'a [u8], &'a [u8]) {
        match self.header.0 {
            HeaderParts::Full(header) => match memchr(b' ', header) {
                // SAFETY: pos indexes the space between the two slices.
                Some(pos) => unsafe {
                    (header.get_unchecked(..pos), header.get_unchecked(pos + 1..))
                },
                None => (header, b""),
            },
            HeaderParts::Split { id, description } => (id, description),
        }
    }
}

/// A read-only header whose ID and description borrow the source text.
/// Borrow one with [`Header::try_str_view`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HeaderStrView<'a> {
    header: Header<&'a str>,
}

impl<'a> From<Header<&'a str>> for HeaderStrView<'a> {
    /// Creates a view borrowing the header's original text.
    #[inline]
    fn from(header: Header<&'a str>) -> Self {
        Self { header }
    }
}

impl<'a> HeaderStrView<'a> {
    /// Borrows the ID up to the first ASCII space in a complete header.
    #[inline]
    pub fn id(&self) -> &'a str {
        match self.header.0 {
            HeaderParts::Full(header) => header.split_once(' ').map_or(header, |(id, _)| id),
            HeaderParts::Split { id, .. } => id,
        }
    }

    /// Borrows the text after the first ASCII space, or an empty string if there is no description.
    #[inline]
    pub fn desc(&self) -> &'a str {
        match self.header.0 {
            HeaderParts::Full(header) => header.split_once(' ').map_or("", |(_, desc)| desc),
            HeaderParts::Split { description, .. } => description,
        }
    }

    /// Borrows the ID and description as a pair.
    #[inline]
    pub fn components(&self) -> (&'a str, &'a str) {
        match self.header.0 {
            HeaderParts::Full(header) => header.split_once(' ').unwrap_or((header, "")),
            HeaderParts::Split { id, description } => (id, description),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Header;

    #[test]
    fn str_view_borrows_separate_fields_verbatim() {
        let header = Header::from_components(String::from("读\t1"), String::from(" 样本")).unwrap();
        let view = header.try_str_view().unwrap();
        assert_eq!(view.components(), ("读\t1", " 样本"));
        assert_eq!(view.id().as_ptr(), header.id().as_ptr());
        assert_eq!(view.desc().as_ptr(), header.desc().as_ptr());
    }
}
