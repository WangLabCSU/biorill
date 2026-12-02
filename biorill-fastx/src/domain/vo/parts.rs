use std::ops::Deref;

/// FASTQ fields that can be edited directly.
///
/// Creating or editing parts does not check their contents. Convert them to
/// [`crate::FastqField`] to validate the field format and sequence/quality lengths.
/// Converting to [`crate::FastqRecord`] also copies and encodes them into a new
/// buffer containing a complete FASTQ record.
/// Use [`crate::FastqField::into_parts`] to take fields out for further editing.
///
/// ```
/// use biorill_fastx::{FastqField, FastqParts};
///
/// let mut parts = FastqParts::new("read1", None, "AC", "", "12");
/// parts.description = Some("UMI:AC");
/// parts.sequence = "C";
/// parts.quality = "2";
/// let field = FastqField::try_from(parts)?;
/// assert_eq!(*field.sequence(), "C");
/// # Ok::<(), biorill_fastx::FastqFieldError<_>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastqParts<T> {
    /// Identifier, excluding the leading `@` and description.
    pub id: T,
    /// Description, excluding the first space or tab after the identifier.
    /// Additional leading whitespace belongs to the description.
    pub description: Option<T>,
    /// Sequence.
    pub sequence: T,
    /// Content after the separator line's `+`. Use an empty value for a bare `+` line.
    pub separator: T,
    /// Quality scores corresponding to the sequence.
    pub quality: T,
}

impl<T> FastqParts<T> {
    /// Creates parts from the supplied values without validation.
    /// Supply `separator` without the line's leading `+`; values are kept as-is.
    pub fn new(id: T, description: Option<T>, sequence: T, separator: T, quality: T) -> Self {
        Self {
            id,
            description,
            sequence,
            separator,
            quality,
        }
    }

    /// Borrows each field, returning `FastqParts<&T>`.
    ///
    /// ```
    /// use biorill_fastx::FastqParts;
    ///
    /// let parts = FastqParts::new(
    ///     String::from("read1"), None, String::from("AC"),
    ///     String::new(), String::from("12"),
    /// );
    /// let borrowed: FastqParts<&String> = parts.as_ref();
    /// assert_eq!(borrowed.id, "read1");
    /// ```
    pub fn as_ref(&self) -> FastqParts<&T> {
        FastqParts {
            id: &self.id,
            description: self.description.as_ref(),
            sequence: &self.sequence,
            separator: &self.separator,
            quality: &self.quality,
        }
    }

    /// Borrows each field through [`Deref`].
    /// For example, `FastqParts<String>` becomes `FastqParts<&str>`.
    ///
    /// ```
    /// use biorill_fastx::FastqParts;
    ///
    /// let parts = FastqParts::new(
    ///     String::from("read1"), None, String::from("AC"),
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
            id: self.id.deref(),
            description: self.description.as_deref(),
            sequence: self.sequence.deref(),
            separator: self.separator.deref(),
            quality: self.quality.deref(),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::cell::Cell;
    use std::ops::Deref;

    use super::FastqParts;

    #[test]
    fn parts_as_ref_borrows_components_without_calling_their_traits() {
        struct Component {
            value: i32,
            derefs: Cell<usize>,
        }

        impl Deref for Component {
            type Target = i32;

            fn deref(&self) -> &i32 {
                self.derefs.set(self.derefs.get() + 1);
                &self.value
            }
        }

        let component = |value| Component {
            value,
            derefs: Cell::new(0),
        };
        for description in [None, Some(5)] {
            let parts = FastqParts::new(
                component(1),
                description.map(component),
                component(2),
                component(3),
                component(4),
            );
            let borrowed: FastqParts<&Component> = parts.as_ref();
            let once: FastqParts<&Component> = borrowed.as_deref();
            for view in [&borrowed, &once] {
                for (original, reference) in [
                    (&parts.id, view.id),
                    (&parts.sequence, view.sequence),
                    (&parts.separator, view.separator),
                    (&parts.quality, view.quality),
                ] {
                    assert!(std::ptr::eq(original, reference));
                    assert_eq!(original.derefs.get(), 0);
                }
                assert_eq!(view.description.is_some(), description.is_some());
                if let Some(original) = &parts.description {
                    assert!(std::ptr::eq(original, view.description.unwrap()));
                    assert_eq!(original.derefs.get(), 0);
                }
            }
        }
    }

    #[test]
    fn as_deref_borrows_text_without_validating_fastq_contents() {
        for description in [None, Some(""), Some("note\nextra")] {
            let parts = FastqParts::new(
                String::from("read 1"),
                description.map(String::from),
                String::from("AC"),
                String::new(),
                String::from("1"),
            );
            let view = parts.as_deref();
            assert_eq!(view, FastqParts::new("read 1", description, "AC", "", "1"));
            for (original, borrowed) in [
                (&parts.id, view.id),
                (&parts.sequence, view.sequence),
                (&parts.separator, view.separator),
                (&parts.quality, view.quality),
            ] {
                assert_eq!(original.as_ptr(), borrowed.as_ptr());
            }
            if let Some(original) = &parts.description {
                assert_eq!(original.as_ptr(), view.description.unwrap().as_ptr());
            }
        }
    }

    #[test]
    fn as_deref_accepts_sized_targets() {
        let parts = FastqParts::new(Box::new(1), None, Box::new(2), Box::new(3), Box::new(4));
        let view: FastqParts<&i32> = parts.as_deref();
        assert_eq!(view, FastqParts::new(&1, None, &2, &3, &4));
        assert!(std::ptr::eq(view.id, parts.id.as_ref()));
    }
}
