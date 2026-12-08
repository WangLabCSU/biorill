use bytes::{Bytes, BytesMut};
use stringbytes::{AsBytes, FromUtf8Error, Utf8Error};

use super::FastqEntry;

impl<'a, T: AsBytes> From<&'a FastqEntry<T>> for FastqEntry<&'a [u8]> {
    /// Borrows the complete record as byte storage, without allocating or copying.
    ///
    /// ```
    /// use biorill_fastq::{FastqReader, FastqEntry};
    ///
    /// let mut reader = FastqReader::new(b"@r\r\nAC\r\n+\r\n12\r\n".as_slice());
    /// let record = reader.owned_entry()?.unwrap();
    /// let view: FastqEntry<&[u8]> = (&record).into();
    /// assert_eq!(view.into_parts().0, b"@r\r\nAC\r\n+\r\n12\r\n");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    fn from(record: &'a FastqEntry<T>) -> Self {
        record.as_byte_slice_entry()
    }
}

impl<'a, T: AsBytes> TryFrom<&'a FastqEntry<T>> for FastqEntry<&'a str> {
    type Error = Utf8Error;

    /// Borrows the complete record as UTF-8 text.
    /// Checks UTF-8 where needed, without allocating or copying.
    ///
    /// # Errors
    /// Returns [`Utf8Error`] with the byte offset in the complete record.
    ///
    /// ```
    /// use biorill_fastq::{FastqReader, FastqEntry};
    ///
    /// let mut reader = FastqReader::new(b"@r\r\nAC\r\n+\r\n12\r\n".as_slice());
    /// let record = reader.owned_entry()?.unwrap();
    /// let view: FastqEntry<&str> = (&record).try_into()?;
    /// assert_eq!(view.into_parts().0, "@r\r\nAC\r\n+\r\n12\r\n");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    fn try_from(record: &'a FastqEntry<T>) -> Result<Self, Self::Error> {
        record.try_str_entry()
    }
}

impl_cow_conversions!(
    FastqEntry::into_cow_entry,
    [u8] => Vec<u8>,
    str => String,
    |entry| Self {
        buf: entry.buf.into(),
        ranges: entry.ranges,
    },
);

macro_rules! impl_vec_entry_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastqEntry<$storage>> for FastqEntry<Vec<u8>> {
                /// Takes the buffer with [`Vec::from`] and keeps its field ranges.
                /// Strings and boxed slices transfer their allocation. Shared or static bytes are copied.
                #[inline]
                fn from(entry: FastqEntry<$storage>) -> Self {
                    Self {
                        buf: Vec::from(entry.buf),
                        ranges: entry.ranges,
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
            impl TryFrom<FastqEntry<$source>> for FastqEntry<String> {
                type Error = FromUtf8Error<$source>;

                /// Checks the complete buffer for UTF-8. An error retains the original buffer.
                #[inline]
                fn try_from(entry: FastqEntry<$source>) -> Result<Self, Self::Error> {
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
            impl From<FastqEntry<$storage>> for FastqEntry<Bytes> {
                /// Takes the buffer as [`Bytes`] and keeps its field ranges.
                fn from(entry: FastqEntry<$storage>) -> Self {
                    Self {
                        buf: Bytes::from(entry.buf),
                        ranges: entry.ranges,
                    }
                }
            }

            impl From<FastqEntry<$storage>> for FastqEntry<BytesMut> {
                /// Takes the buffer as [`BytesMut`] and keeps its field ranges.
                /// Owned storage is reused. Static input is copied.
                fn from(entry: FastqEntry<$storage>) -> Self {
                    FastqEntry::<Bytes>::from(entry).into()
                }
            }
        )+
    };
}

impl_bytes_entry_from!(Vec<u8>, String, Box<[u8]>, &'static [u8], &'static str);

impl From<FastqEntry<Bytes>> for FastqEntry<BytesMut> {
    /// Reuses uniquely owned mutable storage. Shared and static bytes are copied.
    fn from(entry: FastqEntry<Bytes>) -> Self {
        Self {
            buf: BytesMut::from(entry.buf),
            ranges: entry.ranges,
        }
    }
}

impl From<FastqEntry<BytesMut>> for FastqEntry<Bytes> {
    /// Shares the entry's buffer without copying its bytes or changing its field ranges.
    fn from(entry: FastqEntry<BytesMut>) -> Self {
        Self {
            buf: Bytes::from(entry.buf),
            ranges: entry.ranges,
        }
    }
}
