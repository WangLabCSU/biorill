use bytes::{Bytes, BytesMut};
use stringbytes::{AsBytes, FromUtf8Error, Utf8Error};

use super::KrakenOutputEntry;

impl<'a, T: AsBytes> From<&'a KrakenOutputEntry<T>> for KrakenOutputEntry<&'a [u8]> {
    /// Borrows the complete record as a byte slice without copying.
    #[inline]
    fn from(record: &'a KrakenOutputEntry<T>) -> Self {
        record.as_byte_slice_entry()
    }
}

impl<'a, T: AsBytes> TryFrom<&'a KrakenOutputEntry<T>> for KrakenOutputEntry<&'a str> {
    type Error = Utf8Error;

    /// Borrows the complete record as UTF-8 text without copying.
    #[inline]
    fn try_from(record: &'a KrakenOutputEntry<T>) -> Result<Self, Self::Error> {
        record.try_str_entry()
    }
}

impl_cow_conversions!(
    KrakenOutputEntry::into_cow_entry,
    [u8] => Vec<u8>,
    str => String,
    |entry| Self {
        line: entry.line.into(),
        layout: entry.layout,
    },
);

macro_rules! impl_vec_entry_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<KrakenOutputEntry<$storage>> for KrakenOutputEntry<Vec<u8>> {
                /// Converts the record buffer with [`Vec::from`] and keeps its layout.
                #[inline]
                fn from(entry: KrakenOutputEntry<$storage>) -> Self {
                    Self {
                        line: Vec::from(entry.line),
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
            impl TryFrom<KrakenOutputEntry<$source>> for KrakenOutputEntry<String> {
                type Error = FromUtf8Error<$source>;

                /// Checks the complete buffer for UTF-8. An error retains the original buffer.
                #[inline]
                fn try_from(entry: KrakenOutputEntry<$source>) -> Result<Self, Self::Error> {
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
            impl From<KrakenOutputEntry<$storage>> for KrakenOutputEntry<Bytes> {
                /// Takes the buffer as [`Bytes`] and keeps its layout.
                #[inline]
                fn from(entry: KrakenOutputEntry<$storage>) -> Self {
                    Self {
                        line: Bytes::from(entry.line),
                        layout: entry.layout,
                    }
                }
            }

            impl From<KrakenOutputEntry<$storage>> for KrakenOutputEntry<BytesMut> {
                /// Takes the buffer as [`BytesMut`] and keeps its layout.
                #[inline]
                fn from(entry: KrakenOutputEntry<$storage>) -> Self {
                    KrakenOutputEntry::<Bytes>::from(entry).into()
                }
            }
        )+
    };
}

impl_bytes_entry_from!(Vec<u8>, String, Box<[u8]>, &'static [u8], &'static str);

impl From<KrakenOutputEntry<Bytes>> for KrakenOutputEntry<BytesMut> {
    /// Reuses uniquely owned mutable storage. Shared and static bytes are copied.
    #[inline]
    fn from(entry: KrakenOutputEntry<Bytes>) -> Self {
        Self {
            line: BytesMut::from(entry.line),
            layout: entry.layout,
        }
    }
}

impl From<KrakenOutputEntry<BytesMut>> for KrakenOutputEntry<Bytes> {
    /// Shares the entry's buffer without copying its bytes or changing its layout.
    #[inline]
    fn from(entry: KrakenOutputEntry<BytesMut>) -> Self {
        Self {
            line: Bytes::from(entry.line),
            layout: entry.layout,
        }
    }
}
