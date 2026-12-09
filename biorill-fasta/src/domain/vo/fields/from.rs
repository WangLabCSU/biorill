use bytes::{Bytes, BytesMut};
use stringbytes::AsBytes;

use super::FastaFields;
use crate::error::FieldFromUtf8Error;

impl<'a, T: AsBytes> From<&'a FastaFields<T>> for FastaFields<&'a [u8]> {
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

impl_cow_conversions!(
    FastaFields::into_cow_fields,
    [u8] => Vec<u8>,
    str => String,
    |fields| fields.map_fields(Into::into),
);

impl From<FastaFields<BytesMut>> for FastaFields<Bytes> {
    /// Converts each field to shared [`Bytes`] without copying.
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
                /// Converts each field into a `Vec<u8>`, reusing owned allocations where possible.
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
                /// Converts each field to shared [`Bytes`] without copying.
                #[inline]
                fn from(fields: FastaFields<$storage>) -> Self {
                    fields.map_fields(Bytes::from)
                }
            }

            impl From<FastaFields<$storage>> for FastaFields<BytesMut> {
                /// Converts each field to mutable [`BytesMut`] without copying.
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
    /// Reuses uniquely owned storage; shared or static [`Bytes`] are copied.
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

                /// Converts each field to a `String`, returning the first invalid field's original storage on a UTF-8 error.
                #[inline]
                fn try_from(fields: FastaFields<$source>) -> Result<Self, Self::Error> {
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

    use super::FastaFields;

    #[test]
    fn owned_sequence_keeps_its_allocation_through_cow_text_fields() {
        let seq = String::from("AC");
        let ptr = seq.as_ptr();
        let fields = FastaFields::new(String::from("r"), seq);
        let mut fields: FastaFields<Cow<'_, str>> = fields.into();
        assert!(matches!(fields.seq, Cow::Owned(_)));

        fields.header = Cow::Borrowed("renamed");
        let owned: FastaFields<String> = fields.into();
        assert_eq!(owned.header, "renamed");
        assert_eq!(owned.seq.as_ptr(), ptr);
    }
}
