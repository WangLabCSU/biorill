use std::ops::Deref;

use crate::HeaderParts;

/// FASTQ fields that can be edited directly.
///
/// Convert the parts to [`crate::fastq::FastqField`] to check the header, the other
/// lines and the sequence and quality lengths.
/// Converting to [`crate::fastq::FastqRecord`] also copies and encodes them into a new
/// buffer containing a complete FASTQ record.
/// Use [`crate::fastq::FastqField::into_parts`] to take fields out for further editing.
///
/// ```
/// use biorill_fastx::fastq::{FastqField, FastqParts};
/// use biorill_fastx::HeaderParts;
///
/// let mut parts = FastqParts::new(HeaderParts::new("read1"), "AC", "", "12");
/// parts.header = HeaderParts::from_components("read1", "UMI:AC");
/// parts.sequence = "C";
/// parts.quality = "2";
/// let field = FastqField::try_from(parts)?;
/// assert_eq!(*field.sequence(), "C");
/// # Ok::<(), biorill_fastx::fastq::error::FastqError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqParts<T> {
    /// The complete header or the separately supplied ID and description.
    pub header: HeaderParts<T>,
    /// Sequence.
    pub sequence: T,
    /// Content after the separator line's `+`. Use an empty value for a bare `+` line.
    pub separator: T,
    /// Quality scores corresponding to the sequence.
    pub quality: T,
}

impl<T> FastqParts<T> {
    /// Takes a header, sequence, separator and quality without checking or copying them.
    /// Supply `separator` without the leading `+`.
    pub fn new(header: HeaderParts<T>, sequence: T, separator: T, quality: T) -> Self {
        Self {
            header,
            sequence,
            separator,
            quality,
        }
    }

    /// Borrows each field, returning `FastqParts<&T>`.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqParts;
    /// use biorill_fastx::HeaderParts;
    ///
    /// let parts = FastqParts::new(
    ///     HeaderParts::new(String::from("read1\tnote")), String::from("AC"),
    ///     String::new(), String::from("12"),
    /// );
    /// let borrowed: FastqParts<&String> = parts.as_ref();
    /// assert!(std::ptr::eq(borrowed.sequence, &parts.sequence));
    /// ```
    pub fn as_ref(&self) -> FastqParts<&T> {
        FastqParts {
            header: self.header.as_ref(),
            sequence: &self.sequence,
            separator: &self.separator,
            quality: &self.quality,
        }
    }

    /// Borrows each field through [`Deref`].
    /// For example, `FastqParts<String>` becomes `FastqParts<&str>`.
    ///
    /// ```
    /// use biorill_fastx::fastq::FastqParts;
    /// use biorill_fastx::HeaderParts;
    ///
    /// let parts = FastqParts::new(
    ///     HeaderParts::new(String::from("read1")), String::from("AC"),
    ///     String::new(), String::from("12"),
    /// );
    /// let text: FastqParts<&str> = parts.as_deref();
    /// assert_eq!(text.sequence, "AC");
    /// ```
    pub fn as_deref(&self) -> FastqParts<&T::Target>
    where
        T: Deref,
    {
        FastqParts {
            header: self.header.as_deref(),
            sequence: self.sequence.deref(),
            separator: self.separator.deref(),
            quality: self.quality.deref(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{FastqParts, HeaderParts};

    #[test]
    fn as_ref_borrows_the_original_components() {
        let header = String::from("read\tnote");
        let header_ptr = header.as_ptr();
        let parts = FastqParts::new(
            HeaderParts::Full(header),
            "A".to_owned(),
            String::new(),
            "!".to_owned(),
        );
        let view = parts.as_ref();
        assert!(std::ptr::eq(&parts.sequence, view.sequence));
        assert!(std::ptr::eq(&parts.separator, view.separator));
        assert!(std::ptr::eq(&parts.quality, view.quality));
        assert!(matches!(view.header, HeaderParts::Full(header) if header.as_ptr() == header_ptr));
    }

    #[test]
    fn as_deref_borrows_text_without_validating_fastq_contents() {
        for description in ["", "more notes"] {
            let id = String::from("read 1");
            let desc = String::from(description);
            let id_ptr = id.as_ptr();
            let desc_ptr = desc.as_ptr();
            let parts = FastqParts::new(
                HeaderParts::from_components(id, desc),
                String::from("AC"),
                String::new(),
                String::from("1"),
            );
            let view = parts.as_deref();
            assert_eq!(
                view,
                FastqParts::new(
                    HeaderParts::from_components("read 1", description),
                    "AC",
                    "",
                    "1"
                )
            );
            let HeaderParts::Split { id, description } = view.header else {
                panic!("expected a separately supplied ID and description");
            };
            assert_eq!(id.as_ptr(), id_ptr);
            assert_eq!(description.as_ptr(), desc_ptr);
            for (original, borrowed) in [
                (&parts.sequence, view.sequence),
                (&parts.separator, view.separator),
                (&parts.quality, view.quality),
            ] {
                assert_eq!(original.as_ptr(), borrowed.as_ptr());
            }
        }
    }

    #[test]
    fn as_deref_accepts_sized_targets() {
        let parts = FastqParts::new(
            HeaderParts::new(Box::new(*b"r")),
            Box::new(*b"A"),
            Box::new(*b"+"),
            Box::new(*b"!"),
        );
        let view: FastqParts<&[u8; 1]> = parts.as_deref();
        assert_eq!(
            view,
            FastqParts::new(HeaderParts::new(b"r"), b"A", b"+", b"!")
        );
        assert!(std::ptr::eq(view.sequence, parts.sequence.as_ref()));
    }
}
