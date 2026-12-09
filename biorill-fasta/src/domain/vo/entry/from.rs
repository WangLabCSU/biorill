use bytes::{Bytes, BytesMut};
use stringbytes::{AsBytes, FromUtf8Error, Utf8Error};

use super::FastaEntry;

impl<'a, T: AsBytes> From<&'a FastaEntry<T>> for FastaEntry<&'a [u8]> {
    /// Borrows the record buffer as `&[u8]` without allocating or copying.
    ///
    /// ```
    /// use biorill_fasta::{FastaReader, FastaEntry};
    ///
    /// let mut reader = FastaReader::new(b">r\r\nAC\r\nGU\r\n".as_slice());
    /// let record = reader.owned_entry()?.unwrap();
    /// let view: FastaEntry<&[u8]> = (&record).into();
    /// assert_eq!(view.into_parts().0, b">r\r\nAC\r\nGU\r\n");
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    fn from(record: &'a FastaEntry<T>) -> Self {
        record.as_byte_slice_entry()
    }
}

impl<'a, T: AsBytes> TryFrom<&'a FastaEntry<T>> for FastaEntry<&'a str> {
    type Error = Utf8Error;

    /// Borrows the record buffer as UTF-8 text without allocating or copying.
    ///
    /// # Errors
    /// Returns [`Utf8Error`] with the byte offset in the full record buffer if it is not valid UTF-8.
    ///
    /// ```
    /// use biorill_fasta::{FastaReader, FastaEntry};
    ///
    /// let mut reader = FastaReader::new(b">r\r\nAC\r\nGU\r\n".as_slice());
    /// let record = reader.owned_entry()?.unwrap();
    /// let view: FastaEntry<&str> = (&record).try_into()?;
    /// assert_eq!(view.into_parts().0, ">r\r\nAC\r\nGU\r\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from(record: &'a FastaEntry<T>) -> Result<Self, Self::Error> {
        record.try_str_entry()
    }
}

impl_cow_conversions!(
    FastaEntry::into_cow_entry,
    [u8] => Vec<u8>,
    str => String,
    |entry| Self {
        buf: entry.buf.into(),
        layout: entry.layout,
    },
);

macro_rules! impl_vec_entry_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastaEntry<$storage>> for FastaEntry<Vec<u8>> {
                /// Converts the record buffer into a `Vec<u8>`, reusing owned allocations where possible.
                #[inline]
                fn from(entry: FastaEntry<$storage>) -> Self {
                    Self {
                        buf: Vec::from(entry.buf),
                        layout: entry.layout,
                    }
                }
            }
        )+
    };
}

impl_vec_entry_from!(Box<[u8]>, String, Bytes, BytesMut);

macro_rules! try_string_entry_from {
    ($($source:ty),+) => {
        $(
            impl TryFrom<FastaEntry<$source>> for FastaEntry<String> {
                type Error = FromUtf8Error<$source>;

                /// Converts the record buffer into a `String`, returning the original buffer on a UTF-8 error.
                #[inline]
                fn try_from(entry: FastaEntry<$source>) -> Result<Self, Self::Error> {
                    entry.try_into_string_entry()
                }
            }
        )+
    };
}

try_string_entry_from!(Vec<u8>, Box<[u8]>, Bytes, BytesMut);

macro_rules! impl_bytes_entry_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastaEntry<$storage>> for FastaEntry<Bytes> {
                /// Converts the record buffer to [`Bytes`] while keeping the record's layout.
                fn from(entry: FastaEntry<$storage>) -> Self {
                    Self {
                        buf: Bytes::from(entry.buf),
                        layout: entry.layout,
                    }
                }
            }

            impl From<FastaEntry<$storage>> for FastaEntry<BytesMut> {
                /// Converts the record buffer to [`BytesMut`] while keeping the record's layout.
                ///
                /// Owned buffers are reused; static slices are copied.
                fn from(entry: FastaEntry<$storage>) -> Self {
                    FastaEntry::<Bytes>::from(entry).into()
                }
            }
        )+
    };
}

impl_bytes_entry_from!(Vec<u8>, String, Box<[u8]>, &'static [u8], &'static str);

impl From<FastaEntry<Bytes>> for FastaEntry<BytesMut> {
    /// Reuses uniquely owned storage; shared or static [`Bytes`] are copied.
    fn from(entry: FastaEntry<Bytes>) -> Self {
        Self {
            buf: BytesMut::from(entry.buf),
            layout: entry.layout,
        }
    }
}

impl From<FastaEntry<BytesMut>> for FastaEntry<Bytes> {
    /// Converts the entry to shared [`Bytes`] without copying.
    fn from(entry: FastaEntry<BytesMut>) -> Self {
        Self {
            buf: Bytes::from(entry.buf),
            layout: entry.layout,
        }
    }
}
