use bytes::{Bytes, BytesMut};
use stringbytes::AsBytes;

use super::FastaParts;
use crate::error::FieldFromUtf8Error;

impl<'a, T: AsBytes> From<&'a FastaParts<T>> for FastaParts<&'a [u8]> {
    fn from(parts: &'a FastaParts<T>) -> Self {
        parts.as_byte_slice_parts()
    }
}

impl_cow_conversions!(
    FastaParts::into_cow_parts,
    [u8] => Vec<u8>,
    str => String,
    |parts| parts.map_fields(Into::into),
);

impl From<FastaParts<BytesMut>> for FastaParts<Bytes> {
    /// Takes each mutable component as shared bytes without copying its contents.
    #[inline]
    fn from(parts: FastaParts<BytesMut>) -> Self {
        parts.map_fields(Bytes::from)
    }
}

macro_rules! impl_vec_parts_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastaParts<$storage>> for FastaParts<Vec<u8>> {
                /// Converts each field with [`Vec::from`]. Strings and boxed slices
                /// transfer their allocation. Shared or static bytes are copied.
                #[inline]
                fn from(parts: FastaParts<$storage>) -> Self {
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
            impl From<FastaParts<$storage>> for FastaParts<Bytes> {
                /// Takes each field as shared bytes without copying.
                #[inline]
                fn from(parts: FastaParts<$storage>) -> Self {
                    parts.map_fields(Bytes::from)
                }
            }

            impl From<FastaParts<$storage>> for FastaParts<BytesMut> {
                /// Takes each field as mutable bytes without copying.
                #[inline]
                fn from(parts: FastaParts<$storage>) -> Self {
                    parts.map_fields(|value| BytesMut::from(Bytes::from(value)))
                }
            }
        )+
    };
}

impl_bytes_parts_from!(Vec<u8>, Box<[u8]>, String);

impl From<FastaParts<Bytes>> for FastaParts<BytesMut> {
    /// Reuses uniquely owned mutable storage. Shared or static bytes are copied.
    #[inline]
    fn from(parts: FastaParts<Bytes>) -> Self {
        parts.map_fields(BytesMut::from)
    }
}

macro_rules! try_string_from {
    ($($source:ty),+) => {
        $(
            impl TryFrom<FastaParts<$source>> for FastaParts<String> {
                type Error = FieldFromUtf8Error<$source>;

                /// Checks each field for UTF-8. An error retains the first invalid field.
                #[inline]
                fn try_from(parts: FastaParts<$source>) -> Result<Self, Self::Error> {
                    parts.try_into_string_parts()
                }
            }
        )+
    };
}

try_string_from!(Vec<u8>, Box<[u8]>, Bytes, BytesMut);
