use bytes::{Bytes, BytesMut};
use stringbytes::AsBytes;

use super::KrakenOutputFields;
use crate::output::error::FieldFromUtf8Error;

impl<'a, T: AsBytes> From<&'a KrakenOutputFields<T>> for KrakenOutputFields<&'a [u8]> {
    /// Borrows all text storage as byte slices without copying.
    /// Decoded [`Hits::Single`](crate::output::Hits::Single) and
    /// [`Hits::Paired`](crate::output::Hits::Paired) lists are cloned.
    #[inline]
    fn from(fields: &'a KrakenOutputFields<T>) -> Self {
        fields.as_byte_slice_fields()
    }
}

impl From<KrakenOutputFields<BytesMut>> for KrakenOutputFields<Bytes> {
    /// Takes each mutable text field as shared bytes without copying its contents.
    #[inline]
    fn from(fields: KrakenOutputFields<BytesMut>) -> Self {
        // SAFETY: `Bytes::from` freezes `BytesMut` without altering its bytes.
        unsafe { fields.map_fields(Bytes::from) }
    }
}

macro_rules! impl_vec_fields_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<KrakenOutputFields<$storage>> for KrakenOutputFields<Vec<u8>> {
                /// Converts each text field into a `Vec<u8>`, reusing owned allocations where possible.
                #[inline]
                fn from(fields: KrakenOutputFields<$storage>) -> Self {
                    // SAFETY: `Vec::from` preserves the exact underlying bytes.
                    unsafe { fields.map_fields(Vec::from) }
                }
            }
        )+
    };
}

impl_vec_fields_from!(Box<[u8]>, String, Bytes, BytesMut);

macro_rules! impl_bytes_fields_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<KrakenOutputFields<$storage>> for KrakenOutputFields<Bytes> {
                /// Takes each text field as shared bytes without copying.
                #[inline]
                fn from(fields: KrakenOutputFields<$storage>) -> Self {
                    // SAFETY: `Bytes::from` preserves the exact underlying bytes.
                    unsafe { fields.map_fields(Bytes::from) }
                }
            }

            impl From<KrakenOutputFields<$storage>> for KrakenOutputFields<BytesMut> {
                /// Takes each text field as mutable bytes without copying.
                #[inline]
                fn from(fields: KrakenOutputFields<$storage>) -> Self {
                    // SAFETY: Converting through `Bytes` into `BytesMut` preserves the exact bytes.
                    unsafe { fields.map_fields(|value| BytesMut::from(Bytes::from(value))) }
                }
            }
        )+
    };
}

impl_bytes_fields_from!(Vec<u8>, Box<[u8]>, String);

impl From<KrakenOutputFields<Bytes>> for KrakenOutputFields<BytesMut> {
    /// Reuses uniquely owned mutable storage. Shared or static bytes are copied.
    #[inline]
    fn from(fields: KrakenOutputFields<Bytes>) -> Self {
        // SAFETY: `BytesMut::from` preserves the exact underlying bytes.
        unsafe { fields.map_fields(BytesMut::from) }
    }
}

macro_rules! try_string_from {
    ($($source:ty),+) => {
        $(
            impl TryFrom<KrakenOutputFields<$source>> for KrakenOutputFields<String> {
                type Error = FieldFromUtf8Error<$source>;

                /// Checks each text field for UTF-8. An error retains the first invalid field.
                #[inline]
                fn try_from(fields: KrakenOutputFields<$source>) -> Result<Self, Self::Error> {
                    fields.try_into_string_fields()
                }
            }
        )+
    };
}

try_string_from!(Vec<u8>, Box<[u8]>, Bytes, BytesMut);
