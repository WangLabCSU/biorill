use std::fmt;
use std::ops::Deref;

#[cfg(feature = "bytes")]
use bytes::{Bytes, BytesMut};
use memchr::memchr;
use stringbytes::StringBytes;

mod parts;
mod set;
mod validation;
mod view;

pub use self::parts::HeaderParts;
pub(crate) use self::validation::{check_description, check_header, check_seqid};
pub use self::view::{HeaderBytesView, HeaderStrView};

use crate::error::{FieldFromUtf8Error, FieldUtf8Error, HeaderError};

/// The contents of a FASTA or FASTQ header after its leading `>` or `@`.
///
/// The first ASCII space separates the ID from the description. Tabs remain part
/// of the ID or description. Readers retain the entire header. After
/// editing either field or supplying the fields separately, writing uses one
/// space before a nonempty description.
/// Equality includes the storage form. Use [`Self::components`] to compare the ID and description.
///
/// ```
/// use biorill_fastx::Header;
///
/// let mut header = Header::new("read42  lane=2")?;
/// header.set_id("read43")?;
/// assert_eq!(header.id(), b"read43");
/// assert_eq!(header.desc(), b" lane=2".as_slice());
/// assert_eq!(header.to_string(), "read43  lane=2");
/// header.set_desc("")?;
/// assert_eq!(header.to_string(), "read43");
/// # Ok::<(), biorill_fastx::error::HeaderError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Header<T>(HeaderParts<T>);

impl<T> Header<T> {
    /// Borrows each stored value, returning `Header<&T>`.
    #[inline]
    pub fn as_ref(&self) -> Header<&T> {
        Header(self.0.as_ref())
    }

    /// Returns the stored header parts, consuming the header.
    ///
    /// ```
    /// use biorill_fastx::{Header, HeaderParts};
    ///
    /// let header = Header::new("read1\tlane=2")?;
    /// assert_eq!(header.into_parts(), HeaderParts::Full("read1\tlane=2"));
    /// # Ok::<(), biorill_fastx::error::HeaderError>(())
    /// ```
    pub fn into_parts(self) -> HeaderParts<T> {
        self.0
    }

    /// Changes the storage of each value without revalidating the header.
    ///
    /// # Safety
    /// `map` must preserve the exact byte sequence of every value it converts.
    #[inline(always)]
    unsafe fn map<U>(self, map: impl Fn(T) -> U) -> Header<U> {
        Header(match self.0 {
            HeaderParts::Full(header) => HeaderParts::Full(map(header)),
            HeaderParts::Split { id, description } => HeaderParts::Split {
                id: map(id),
                description: map(description),
            },
        })
    }
}

impl<T: StringBytes> TryFrom<HeaderParts<T>> for Header<T> {
    type Error = HeaderError;

    /// Checks for line feeds and for spaces in a separately supplied ID.
    /// Takes ownership of the supplied parts.
    fn try_from(parts: HeaderParts<T>) -> Result<Self, Self::Error> {
        match parts {
            HeaderParts::Full(header) => Self::new(header),
            HeaderParts::Split { id, description } => Self::from_components(id, description),
        }
    }
}

impl<T: StringBytes> Header<T> {
    /// Creates a header from already validated parts.
    /// Use [`Header::try_from`] to check the parts during construction.
    ///
    /// # Safety
    /// No value may contain a line feed. A separately supplied ID must also be free of ASCII spaces.
    #[inline(always)]
    pub(crate) unsafe fn from_parts(parts: HeaderParts<T>) -> Self {
        Self(parts)
    }

    /// Checks a complete header and preserves its spacing. Omit the marker and line ending.
    ///
    /// # Errors
    /// Returns [`HeaderError::InvalidHeader`] if the header contains a line feed.
    pub fn new(header: T) -> Result<Self, HeaderError> {
        check_header(header.as_bytes())?;
        Ok(Self(HeaderParts::new(header)))
    }

    /// Checks the ID and description and takes them without copying.
    ///
    /// # Errors
    /// Returns [`HeaderError::InvalidSeqid`] for a space or line feed in the ID,
    /// or [`HeaderError::InvalidDescription`] for a line feed in the description.
    pub fn from_components(id: T, description: T) -> Result<Self, HeaderError> {
        check_seqid(id.as_bytes())?;
        check_description(description.as_bytes())?;
        Ok(Self(HeaderParts::from_components(id, description)))
    }

    /// Borrows each stored value through one level of [`Deref`].
    ///
    /// ```
    /// use biorill_fastx::Header;
    ///
    /// let header = Header::new(String::from("r1\tnote"))?;
    /// let view: Header<&str> = header.as_deref();
    /// assert_eq!(view.id(), b"r1\tnote");
    /// # Ok::<(), biorill_fastx::error::HeaderError>(())
    /// ```
    #[inline]
    pub fn as_deref(&self) -> Header<&T::Target>
    where
        T: Deref,
    {
        // StringBytes guarantees that the dereference target borrows the same
        // bytes, so all header values retain their validated contents.
        Header(self.0.as_deref())
    }

    /// Borrows the ID up to the first ASCII space in a complete header.
    #[inline]
    pub fn id(&self) -> &[u8] {
        self.bytes_view().id()
    }

    /// Borrows the description. A header without a description yields an empty slice.
    #[inline]
    pub fn desc(&self) -> &[u8] {
        self.bytes_view().desc()
    }

    /// Borrows the ID and description as a pair.
    #[inline]
    pub fn components(&self) -> (&[u8], &[u8]) {
        self.bytes_view().components()
    }

    /// Borrows the ID and description as byte slices.
    ///
    /// ```
    /// use biorill_fastx::Header;
    ///
    /// let header = Header::new(b"read1 lane 2".as_slice()).unwrap();
    /// let (id, desc) = header.bytes_view().components();
    /// assert_eq!(id, b"read1");
    /// assert_eq!(desc, b"lane 2");
    /// ```
    #[inline]
    pub fn bytes_view(&self) -> HeaderBytesView<'_> {
        self.as_slice_header().into()
    }

    /// Borrows the header as byte slices. A complete header keeps its original
    /// spacing, and a separately supplied ID and description stay separate.
    ///
    /// # Examples
    ///
    /// ```
    /// use biorill_fastx::{Header, HeaderParts};
    ///
    /// let header = Header::new(String::from("r1  note"))?;
    /// let bytes: Header<&[u8]> = header.as_slice_header();
    /// assert_eq!(bytes.into_parts(), HeaderParts::Full(b"r1  note".as_slice()));
    /// # Ok::<(), biorill_fastx::error::HeaderError>(())
    /// ```
    #[inline]
    pub fn as_slice_header(&self) -> Header<&[u8]> {
        // SAFETY: StringBytes::as_bytes borrows the exact bytes of each stored value.
        unsafe { self.as_ref().map(T::as_bytes) }
    }

    /// Converts the stored header values to byte vectors, keeping the full or split form.
    /// Each value reuses or copies its storage according to [`StringBytes::into_bytes`].
    #[inline]
    pub fn into_vec_header(self) -> Header<Vec<u8>> {
        // SAFETY: StringBytes::into_bytes preserves each value's bytes.
        unsafe { self.map(StringBytes::into_bytes) }
    }

    /// Converts the stored header values to boxed byte slices. Reuse follows
    /// [`StringBytes::into_bytes`]. Buffers with spare capacity may be shrunk.
    #[inline]
    pub fn into_boxed_header(self) -> Header<Box<[u8]>> {
        // SAFETY: both conversions preserve the bytes of each value.
        unsafe { self.map(|value| value.into_bytes().into_boxed_slice()) }
    }

    /// Converts the stored header values to [`Bytes`]. Reuse and copying follow
    /// [`StringBytes::into_bytes`]. For `BytesMut` storage, [`Header::freeze`]
    /// keeps the original buffers even when they share an allocation.
    ///
    /// Available with the `bytes` feature.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_header(self) -> Header<Bytes> {
        // SAFETY: Bytes takes the vector returned by into_bytes with its contents intact.
        unsafe { self.map(|value| Bytes::from(value.into_bytes())) }
    }

    /// Converts the stored header values to [`BytesMut`]. Reuse and copying follow
    /// [`StringBytes::into_bytes`].
    ///
    /// Available with the `bytes` feature.
    #[cfg(feature = "bytes")]
    #[inline]
    pub fn into_bytes_mut_header(self) -> Header<BytesMut> {
        // SAFETY: converting the vector to Bytes and then BytesMut preserves its contents.
        unsafe { self.map(|value| BytesMut::from(Bytes::from(value.into_bytes()))) }
    }

    /// Borrows the ID and description as UTF-8 text, checking the stored values as needed.
    ///
    /// # Errors
    /// Returns the name and UTF-8 error of the first invalid field.
    ///
    /// ```
    /// use biorill_fastx::{Header, HeaderStrView};
    ///
    /// let header = Header::new("读1  样本".as_bytes()).unwrap();
    /// let view: HeaderStrView<'_> = header.try_str_view().unwrap();
    /// assert_eq!(view.id(), "读1");
    /// assert_eq!(view.desc(), " 样本");
    /// ```
    #[inline]
    pub fn try_str_view(&self) -> Result<HeaderStrView<'_>, FieldUtf8Error> {
        self.try_str_header().map(HeaderStrView::from)
    }

    /// Borrows the header as UTF-8 text. A complete header stays in one piece.
    /// A separate ID and description are borrowed individually.
    ///
    /// # Errors
    /// Returns [`FieldUtf8Error`] for the first value containing invalid UTF-8.
    ///
    /// ```
    /// use biorill_fastx::Header;
    ///
    /// let header = Header::from_components(b"r1".as_slice(), b"lane 2")?;
    /// let mut text: Header<&str> = header.try_str_header()?;
    /// text.set_desc("lane 3")?;
    /// assert_eq!(text.to_string(), "r1 lane 3");
    /// assert_eq!(header.desc(), b"lane 2");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub fn try_str_header<'a>(&'a self) -> Result<Header<&'a str>, FieldUtf8Error> {
        let try_borrow_str = |field, value: &'a T| {
            value
                .try_borrow_str()
                .map_err(|source| FieldUtf8Error { field, source })
        };
        let parts = match &self.0 {
            HeaderParts::Full(header) => HeaderParts::Full(try_borrow_str("header", header)?),
            HeaderParts::Split { id, description } => HeaderParts::Split {
                id: try_borrow_str("identifier", id)?,
                description: try_borrow_str("description", description)?,
            },
        };
        Ok(Header(parts))
    }

    /// Converts the header to owned UTF-8 text, reusing storage where possible.
    ///
    /// # Errors
    /// Returns the name and original storage of the first invalid field.
    #[inline]
    pub fn try_into_string_header(self) -> Result<Header<String>, FieldFromUtf8Error<T>> {
        let try_into_string = |field, value: T| {
            value
                .try_into_string()
                .map_err(|source| FieldFromUtf8Error { field, source })
        };
        match self.0 {
            HeaderParts::Full(header) => {
                try_into_string("header", header).map(|header| Header(HeaderParts::Full(header)))
            }
            HeaderParts::Split { id, description } => Ok(Header(HeaderParts::Split {
                id: try_into_string("identifier", id)?,
                description: try_into_string("description", description)?,
            })),
        }
    }
}

#[cfg(feature = "bytes")]
impl Header<BytesMut> {
    /// Converts the stored buffers to immutable [`Bytes`] without copying their contents.
    ///
    /// Available with the `bytes` feature.
    pub fn freeze(self) -> Header<Bytes> {
        // SAFETY: BytesMut::freeze retains the same visible bytes in each buffer.
        unsafe { self.map(BytesMut::freeze) }
    }
}

#[cfg(feature = "bytes")]
impl From<Header<BytesMut>> for Header<Bytes> {
    /// Freezes the header without copying, as in [`Header::freeze`].
    fn from(header: Header<BytesMut>) -> Self {
        header.freeze()
    }
}

impl<T: StringBytes + fmt::Display> fmt::Display for Header<T> {
    /// Formats the complete header. Specifying width or precision buffers the text
    /// so padding and truncation apply to the entire header.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut write = |text: fmt::Arguments<'_>| {
            if f.width().is_some() || f.precision().is_some() {
                f.pad(&fmt::format(text))
            } else {
                f.write_fmt(text)
            }
        };
        match &self.0 {
            HeaderParts::Full(header) => write(format_args!("{header}")),
            HeaderParts::Split { id, description } if description.as_bytes().is_empty() => {
                write(format_args!("{id}"))
            }
            HeaderParts::Split {
                id,
                description: desc,
            } => write(format_args!("{id} {desc}")),
        }
    }
}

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

#[cfg(test)]
mod tests {
    #[cfg(feature = "bytes")]
    use bytes::{Bytes, BytesMut};

    use super::{components, join_vec, Header, HeaderError, HeaderParts};

    #[test]
    fn constructors_reject_invalid_header_delimiters() {
        assert!(matches!(
            Header::new("r\nnote"),
            Err(HeaderError::InvalidHeader {
                index: 1,
                byte: b'\n'
            })
        ));
        for id in ["r note", "r\nnote"] {
            assert!(matches!(
                Header::from_components(id, ""),
                Err(HeaderError::InvalidSeqid)
            ));
        }
        assert!(matches!(
            Header::from_components("r", "note\n"),
            Err(HeaderError::InvalidDescription {
                index: 4,
                byte: b'\n'
            })
        ));
    }

    #[test]
    fn full_header_accessors_split_at_the_first_space() {
        for (header, id, description) in [
            ("read", "read", ""),
            ("read ", "read", ""),
            ("r  ", "r", " "),
            ("r  note", "r", " note"),
            ("read\t", "read\t", ""),
            ("read\t ", "read\t", ""),
            ("\t  note", "\t", " note"),
            ("", "", ""),
        ] {
            let header = Header::new(header).unwrap();
            let expected_desc = description.as_bytes();
            assert_eq!(header.id(), id.as_bytes());
            assert_eq!(header.desc(), expected_desc);
            assert_eq!(header.components(), (id.as_bytes(), expected_desc));
            let text = header.try_str_view().unwrap();
            assert_eq!(text.id(), id);
            assert_eq!(text.desc(), description);
            assert_eq!(text.components(), (id, description));
        }
    }

    #[test]
    fn split_header_accessors_preserve_an_empty_description() {
        let header = Header::from_components("r", "").unwrap();
        assert_eq!(header.id(), b"r");
        assert_eq!(header.desc(), b"".as_slice());
        assert_eq!(header.components(), (b"r".as_slice(), b"".as_slice()));
    }

    #[test]
    fn full_header_keeps_its_allocation_between_boxed_and_vector_storage() {
        let header = Box::<[u8]>::from(b"r\t \xff".as_slice());
        let address = header.as_ptr();
        let header = Header::new(header).unwrap().into_vec_header();
        assert_eq!(header.id().as_ptr(), address);
        let HeaderParts::Full(header) = header.into_boxed_header().into_parts() else {
            panic!("expected a full header");
        };
        assert_eq!(&*header, b"r\t \xff");
        assert_eq!(header.as_ptr(), address);
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn bytes_conversions_preserve_a_split_header_with_an_empty_description() {
        let id = b"read".to_vec();
        let address = id.as_ptr();
        let header = Header::from_components(id, Vec::new()).unwrap();
        let header = header.into_bytes_mut_header().into_bytes_header();
        assert_eq!(header.id().as_ptr(), address);
        assert_eq!(header.components(), (b"read".as_slice(), b"".as_slice()));
    }

    #[cfg(feature = "bytes")]
    #[test]
    fn freezing_keeps_both_regions_of_a_shared_allocation() {
        let mut id = BytesMut::from("readnote");
        let description = id.split_off(4);
        let id_address = id.as_ptr();
        let desc_address = description.as_ptr();
        let header = Header::from_components(id, description).unwrap();
        let frozen: Header<Bytes> = header.into();
        let (id, description) = frozen.components();

        assert_eq!((id, description), (b"read".as_slice(), b"note".as_slice()));
        assert_eq!(id.as_ptr(), id_address);
        assert_eq!(description.as_ptr(), desc_address);
    }

    #[test]
    fn try_str_view_reports_invalid_utf8_in_the_description() {
        let error = {
            let description = [b'A', 255];
            let header = Header::from_components(b"id".as_slice(), description.as_slice()).unwrap();
            header.try_str_view().unwrap_err()
        };
        assert_eq!(error.field, "description");
        assert_eq!(error.source.valid_up_to(), 1);
    }

    #[test]
    fn edited_header_views_borrow_the_split_fields() {
        for (header, replace_id, expected) in [
            (b"\xff note".as_slice(), true, ("new", "note")),
            (b"old \xff".as_slice(), false, ("old", "new")),
        ] {
            let mut edited = Header::new(header).unwrap();
            if replace_id {
                edited.set_id(b"new").unwrap();
            } else {
                edited.set_desc(b"new").unwrap();
            }

            let (id, desc) = edited.components();
            let (text_id, text_desc) = edited.try_str_view().unwrap().components();

            assert_eq!((text_id, text_desc), expected);
            assert_eq!(text_id.as_ptr(), id.as_ptr());
            assert_eq!(text_desc.as_ptr(), desc.as_ptr());
            if replace_id {
                assert_eq!(text_desc.as_ptr(), header[2..].as_ptr());
            } else {
                assert_eq!(text_id.as_ptr(), header.as_ptr());
            }
        }
    }

    #[test]
    fn owned_text_reuses_the_original_vector_after_editing() {
        for replace_id in [true, false] {
            let header = "标识 说明".as_bytes().to_vec();
            let ptr = header.as_ptr();
            let mut header = Header::new(header).unwrap();
            if replace_id {
                header.set_id(b"new".to_vec()).unwrap();
            } else {
                header.set_desc(b"new".to_vec()).unwrap();
            }
            let super::HeaderParts::Split {
                id,
                description: desc,
            } = header.try_into_string_header().unwrap().0
            else {
                panic!("expected split text");
            };
            let retained = if replace_id { desc } else { id };
            assert_eq!(retained, if replace_id { "说明" } else { "标识" });
            assert_eq!(retained.as_ptr(), ptr);
        }
    }

    #[test]
    fn display_formats_the_complete_header_in_both_storage_forms() {
        use std::rc::Rc;
        use std::sync::Arc;

        let text = |s: &str| Rc::new(Arc::new(s.to_owned()));
        for header in [
            Header::new(text("读1 说明")).unwrap(),
            Header::from_components(text("读1"), text("说明")).unwrap(),
        ] {
            assert_eq!(header.to_string(), "读1 说明");
            assert_eq!(format!("{header:*>8.4}"), "****读1 说");
        }
    }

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
