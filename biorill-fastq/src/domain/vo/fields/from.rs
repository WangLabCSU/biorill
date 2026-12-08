use bytes::{Bytes, BytesMut};
use stringbytes::AsBytes;

use super::FastqFields;
use crate::error::FieldFromUtf8Error;

impl<'a, T: AsBytes> From<&'a FastqFields<T>> for FastqFields<&'a [u8]> {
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

impl_cow_conversions!(
    FastqFields::into_cow_fields,
    [u8] => Vec<u8>,
    str => String,
    |fields| fields.map_fields(Into::into),
);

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

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::FastqFields;

    #[test]
    fn owned_sequence_keeps_its_allocation_through_cow_text_fields() {
        let seq = String::from("AC");
        let ptr = seq.as_ptr();
        let fields = FastqFields::new(String::from("r"), seq, String::new(), String::from("12"));
        let mut fields: FastqFields<Cow<'_, str>> = fields.into();
        assert!(matches!(fields.seq, Cow::Owned(_)));

        fields.header = Cow::Borrowed("renamed");
        let owned: FastqFields<String> = fields.into();
        assert_eq!(owned.header, "renamed");
        assert_eq!(owned.seq.as_ptr(), ptr);
    }
}
