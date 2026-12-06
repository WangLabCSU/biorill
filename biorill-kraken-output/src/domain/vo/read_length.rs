use crate::error::KrakenOutputParseError;

/// A value for one read or a value for each mate in input order.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Ends<T> {
    /// A single read.
    Single(T),
    /// The first and second mates, respectively.
    Paired(T, T),
}

/// The length of each read in base pairs.
pub type ReadLength = Ends<u64>;

impl Ends<u64> {
    pub(in crate::domain) fn parse(bytes: &[u8]) -> Result<Self, KrakenOutputParseError> {
        use KrakenOutputParseError::InvalidLength;

        let mut first = None;
        let mut length: Option<u64> = None;
        for &byte in bytes {
            match byte {
                b'0'..=b'9' => {
                    let digit = u64::from(byte - b'0');
                    length = Some(
                        length
                            .unwrap_or(0)
                            .checked_mul(10)
                            .and_then(|n| n.checked_add(digit))
                            .ok_or(InvalidLength)?,
                    );
                }
                b'|' if first.is_none() => first = Some(length.take().ok_or(InvalidLength)?),
                _ => return Err(InvalidLength),
            }
        }
        let last = length.ok_or(InvalidLength)?;
        Ok(match first {
            Some(first) => Self::Paired(first, last),
            None => Self::Single(last),
        })
    }
}
