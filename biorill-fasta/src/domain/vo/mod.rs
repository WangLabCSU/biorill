macro_rules! impl_cow_conversions {
    ($record:ident, $($slice:ty => $owned:ty,)+ |$value:ident| $convert:expr $(,)?) => {
        $(
            impl<'a> From<$record<&'a $slice>> for $record<std::borrow::Cow<'a, $slice>> {
                /// Keeps the input borrowed without copying.
                #[inline]
                fn from($value: $record<&'a $slice>) -> Self {
                    $convert
                }
            }

            impl<'a> From<$record<$owned>> for $record<std::borrow::Cow<'a, $slice>> {
                /// Moves the owned storage into the result, preserving its allocation.
                #[inline]
                fn from($value: $record<$owned>) -> Self {
                    $convert
                }
            }

            impl<'a> From<$record<std::borrow::Cow<'a, $slice>>> for $record<$owned> {
                /// Takes owned storage as-is and copies borrowed data into owned storage.
                #[inline]
                fn from($value: $record<std::borrow::Cow<'a, $slice>>) -> Self {
                    $convert
                }
            }
        )+
    };
}

mod encode;
mod entry;
mod fields;
mod parts;
mod sequence;

pub use self::entry::{FastaEntry, RecordLayout};
pub use self::fields::FastaFields;
pub use self::parts::FastaParts;
pub use self::sequence::FastaSequence;
