use bytes::{Bytes, BytesMut};
use stringbytes::AsBytes;

use super::FastqParts;
use crate::error::FieldFromUtf8Error;

impl<'a, T: AsBytes> From<&'a FastqParts<T>> for FastqParts<&'a [u8]> {
    fn from(parts: &'a FastqParts<T>) -> Self {
        parts.as_byte_slice_parts()
    }
}

impl_cow_conversions!(
    FastqParts::into_cow_parts,
    [u8] => Vec<u8>,
    str => String,
    |parts| parts.map_fields(Into::into),
);

impl From<FastqParts<BytesMut>> for FastqParts<Bytes> {
    /// Converts each field to shared [`Bytes`] without copying.
    #[inline]
    fn from(parts: FastqParts<BytesMut>) -> Self {
        parts.map_fields(Bytes::from)
    }
}

macro_rules! impl_vec_parts_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastqParts<$storage>> for FastqParts<Vec<u8>> {
                /// Converts each field into a `Vec<u8>`, reusing owned allocations where possible.
                #[inline]
                fn from(parts: FastqParts<$storage>) -> Self {
                    parts.map_fields(Vec::from)
                }
            }
        )+
    };
}

impl_vec_parts_from!(Box<[u8]>, String, Bytes, BytesMut);

macro_rules! impl_bytes_parts_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastqParts<$storage>> for FastqParts<Bytes> {
                /// Converts each field to shared [`Bytes`] without copying.
                #[inline]
                fn from(parts: FastqParts<$storage>) -> Self {
                    parts.map_fields(Bytes::from)
                }
            }

            impl From<FastqParts<$storage>> for FastqParts<BytesMut> {
                /// Converts each field to mutable [`BytesMut`] without copying.
                #[inline]
                fn from(parts: FastqParts<$storage>) -> Self {
                    parts.map_fields(|value| BytesMut::from(Bytes::from(value)))
                }
            }
        )+
    };
}

impl_bytes_parts_from!(Vec<u8>, Box<[u8]>, String);

impl From<FastqParts<Bytes>> for FastqParts<BytesMut> {
    /// Converts each field to [`BytesMut`], reusing uniquely owned storage and copying shared or static bytes.
    #[inline]
    fn from(parts: FastqParts<Bytes>) -> Self {
        parts.map_fields(BytesMut::from)
    }
}

macro_rules! try_string_from {
    ($($source:ty),+) => {
        $(
            impl TryFrom<FastqParts<$source>> for FastqParts<String> {
                type Error = FieldFromUtf8Error<$source>;

                /// Converts each field to a `String`, checking UTF-8. On error, returns the first invalid field.
                #[inline]
                fn try_from(parts: FastqParts<$source>) -> Result<Self, Self::Error> {
                    parts.try_into_string_parts()
                }
            }
        )+
    };
}

try_string_from!(Vec<u8>, Box<[u8]>, Bytes, BytesMut);
