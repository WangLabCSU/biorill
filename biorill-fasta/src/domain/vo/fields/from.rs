use bytes::{Bytes, BytesMut};
use stringbytes::StringBytes;

use super::FastaFields;
use crate::error::FieldFromUtf8Error;

impl<'a, T: StringBytes> From<&'a FastaFields<T>> for FastaFields<&'a [u8]> {
    /// Borrows the fields as byte slices without allocating or copying.
    /// Replacing fields in the result does not change `fields`.
    ///
    /// ```
    /// use biorill_fasta::FastaFields;
    ///
    /// let fields = FastaFields::new("r", "AC");
    /// let view: FastaFields<&[u8]> = (&fields).into();
    /// assert_eq!(view.seq, b"AC");
    /// assert_eq!(view.seq.as_ptr(), fields.seq.as_ptr());
    /// ```
    fn from(fields: &'a FastaFields<T>) -> Self {
        fields.as_byte_slice_fields()
    }
}

impl From<FastaFields<BytesMut>> for FastaFields<Bytes> {
    /// Takes each mutable field as shared bytes without copying its contents.
    ///
    /// ```
    /// use biorill_fasta::{FastaFields, FastaReader};
    /// use bytes::{Bytes, BytesMut};
    ///
    /// let mut reader = FastaReader::new(b">r\nAC".as_slice());
    /// let fields: FastaFields<BytesMut> = reader.bytes_mut_entry()?.unwrap().into();
    /// let shared = FastaFields::<Bytes>::from(fields);
    /// assert_eq!(shared.seq.as_ref(), b"AC");
    /// # Ok::<(), biorill_fasta::error::FastaReadError>(())
    /// ```
    #[inline]
    fn from(fields: FastaFields<BytesMut>) -> Self {
        fields.map_fields(Bytes::from)
    }
}

macro_rules! impl_vec_fields_from {
    ($($storage:ty),+ $(,)?) => {
        $(
            impl From<FastaFields<$storage>> for FastaFields<Vec<u8>> {
                /// Converts each field with [`Vec::from`]. Strings and boxed slices
                /// transfer their allocation. Shared or static bytes are copied.
                #[inline]
                fn from(fields: FastaFields<$storage>) -> Self {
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
            impl From<FastaFields<$storage>> for FastaFields<Bytes> {
                /// Takes each field as shared bytes without copying.
                #[inline]
                fn from(fields: FastaFields<$storage>) -> Self {
                    fields.map_fields(Bytes::from)
                }
            }

            impl From<FastaFields<$storage>> for FastaFields<BytesMut> {
                /// Takes each field as mutable bytes without copying.
                #[inline]
                fn from(fields: FastaFields<$storage>) -> Self {
                    fields.map_fields(|value| BytesMut::from(Bytes::from(value)))
                }
            }
        )+
    };
}

impl_bytes_fields_from!(Vec<u8>, Box<[u8]>, String);

impl From<FastaFields<Bytes>> for FastaFields<BytesMut> {
    /// Reuses uniquely owned mutable storage. Shared or static bytes are copied.
    #[inline]
    fn from(fields: FastaFields<Bytes>) -> Self {
        fields.map_fields(BytesMut::from)
    }
}

macro_rules! try_string_from {
    ($($source:ty),+) => {
        $(
            impl TryFrom<FastaFields<$source>> for FastaFields<String> {
                type Error = FieldFromUtf8Error<$source>;

                /// Checks each field for UTF-8. An error retains the first invalid field.
                #[inline]
                fn try_from(fields: FastaFields<$source>) -> Result<Self, Self::Error> {
                    fields.try_into_string_fields()
                }
            }
        )+
    };
}

try_string_from!(Vec<u8>, Box<[u8]>, Bytes, BytesMut);
