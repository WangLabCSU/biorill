use std::ops::Deref;

/// Unchecked header contents, excluding the FASTA or FASTQ marker and the line ending.
/// Convert to [`crate::Header`] to validate the contents and access the ID and description.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum HeaderParts<T> {
    /// The whole header, including its original spacing.
    Full(T),
    /// An ID and description supplied separately.
    Split { id: T, description: T },
}

impl<T> HeaderParts<T> {
    /// Takes a complete header with its original spacing.
    pub fn new(header: T) -> Self {
        Self::Full(header)
    }

    /// Takes the ID and description separately without checking or copying them.
    pub fn from_components(id: T, description: T) -> Self {
        Self::Split { id, description }
    }

    /// Borrows each stored value, returning `HeaderParts<&T>`.
    #[inline]
    pub fn as_ref(&self) -> HeaderParts<&T> {
        match self {
            HeaderParts::Full(header) => HeaderParts::Full(header),
            HeaderParts::Split { id, description } => HeaderParts::Split { id, description },
        }
    }

    /// Borrows each stored value through one level of [`Deref`], keeping the
    /// full or split representation.
    ///
    /// ```
    /// use biorill_fastx::HeaderParts;
    ///
    /// let header = HeaderParts::new(String::from("r1\tnote"));
    /// assert_eq!(header.as_deref(), HeaderParts::Full("r1\tnote"));
    /// ```
    #[inline]
    pub fn as_deref(&self) -> HeaderParts<&T::Target>
    where
        T: Deref,
    {
        match self {
            HeaderParts::Full(header) => HeaderParts::Full(header.deref()),
            HeaderParts::Split { id, description } => HeaderParts::Split {
                id: id.deref(),
                description: description.deref(),
            },
        }
    }
}
