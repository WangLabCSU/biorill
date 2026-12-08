macro_rules! impl_cow_conversions {
    ($record:ident::$into_cow:ident, $($slice:ty => $owned:ty,)+ |$value:ident| $into_owned:expr $(,)?) => {
        $(
            impl<'a> From<$record<&'a $slice>> for $record<std::borrow::Cow<'a, $slice>> {
                /// Keeps the input borrowed without copying.
                #[inline]
                fn from($value: $record<&'a $slice>) -> Self {
                    $value.$into_cow()
                }
            }

            impl<'a> From<$record<$owned>> for $record<std::borrow::Cow<'a, $slice>> {
                /// Moves the owned storage into the result, preserving its allocation.
                #[inline]
                fn from($value: $record<$owned>) -> Self {
                    $value.$into_cow()
                }
            }

            impl<'a> From<$record<std::borrow::Cow<'a, $slice>>> for $record<$owned> {
                /// Takes owned storage as-is and copies borrowed data into owned storage.
                #[inline]
                fn from($value: $record<std::borrow::Cow<'a, $slice>>) -> Self {
                    $into_owned
                }
            }
        )+
    };
}

mod encode;
mod entry;
mod fields;
mod parts;
mod quality;

pub use self::entry::{FastqEntry, RecordLayout};
pub use self::fields::FastqFields;
pub use self::parts::FastqParts;
pub use self::quality::{Quality, QualityEncoding};
