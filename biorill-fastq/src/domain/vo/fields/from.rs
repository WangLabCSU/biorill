use bytes::{Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastqFields;
use crate::error::FieldFromUtf8Error;

impl<'a, T: StringBytes> From<&'a FastqFields<T>> for FastqFields<&'a [u8]> {
    /// Borrows the fields as byte slices without allocating or copying.
    /// Replacing fields in the result does not change `field`.
    ///
    /// ```
    /// use biorill_fastq::FastqFields;
    ///
    /// let fields = FastqFields::new("r", "AC", "", "12");
    /// let view: FastqFields<&[u8]> = (&fields).into();
    /// assert_eq!(view.seq, b"AC");
    /// assert_eq!(view.seq.as_ptr(), fields.seq.as_ptr());
    /// ```
    fn from(fields: &'a FastqFields<T>) -> Self {
        fields.as_byte_slice_fields()
    }
}

impl From<FastqFields<BytesMut>> for FastqFields<Bytes> {
    /// Takes each mutable field as shared bytes without copying its contents.
    ///
    /// ```
    /// use biorill_fastq::{FastqFields, FastqReader};
    /// use bytes::{Bytes, BytesMut};
    ///
    /// let mut reader = FastqReader::new(b"@r\nAC\n+\n12\n".as_slice());
    /// let fields: FastqFields<BytesMut> = reader.bytes_mut_entry()?.unwrap().into();
    /// let shared = FastqFields::<Bytes>::from(fields);
    /// assert_eq!(shared.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fastq::error::FastqReadError>(())
    /// ```
    #[inline]
    fn from(fields: FastqFields<BytesMut>) -> Self {
        fields.map_fields(Bytes::from)
    }
}

macro_rules! impl_vec_fields_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastqFields<$storage>> for FastqFields<Vec<u8>> {
                /// Converts each field with [`Vec::from`]. Strings and boxed slices
                /// transfer their allocation. Shared or static bytes are copied.
                #[inline]
                fn from(fields: FastqFields<$storage>) -> Self {
                    fields.map_fields(Vec::from)
                }
            }
        )+
    };
}

impl_vec_fields_from!(Box<[u8]>, String, Bytes, BytesMut);

macro_rules! impl_bytes_fields_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastqFields<$storage>> for FastqFields<Bytes> {
                /// Takes each field as shared bytes without copying.
                #[inline]
                fn from(fields: FastqFields<$storage>) -> Self {
                    fields.map_fields(Bytes::from)
                }
            }

            impl From<FastqFields<$storage>> for FastqFields<BytesMut> {
                /// Takes each field as mutable bytes without copying.
                #[inline]
                fn from(fields: FastqFields<$storage>) -> Self {
                    fields.map_fields(|value| BytesMut::from(Bytes::from(value)))
                }
            }
        )+
    };
}

impl_bytes_fields_from!(Vec<u8>, Box<[u8]>, String);

impl From<FastqFields<Bytes>> for FastqFields<BytesMut> {
    /// Reuses uniquely owned mutable storage. Shared or static bytes are copied.
    #[inline]
    fn from(fields: FastqFields<Bytes>) -> Self {
        fields.map_fields(BytesMut::from)
    }
}

macro_rules! try_string_from {
    ($($source:ty),+) => {
        $(
            impl TryFrom<FastqFields<$source>> for FastqFields<String> {
                type Error = FieldFromUtf8Error<$source>;

                /// Checks each field for UTF-8. An error retains the first invalid field.
                #[inline]
                fn try_from(fields: FastqFields<$source>) -> Result<Self, Self::Error> {
                    fields.try_into_string_fields()
                }
            }
        )+
    };
}

try_string_from!(Vec<u8>, Box<[u8]>, Bytes, BytesMut);
