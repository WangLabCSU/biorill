use std::fmt;
use std::str::FromStr;

use crate::output::error::KrakenOutputError;

/// Kraken's classification code for one read or read pair.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum Status {
    /// Kraken assigned a nonzero taxonomy ID (`C`).
    Classified,
    /// Kraken assigned taxonomy ID zero (`U`).
    Unclassified,
}

impl Status {
    /// Returns the single-byte Kraken status code (`b'C'` or `b'U'`).
    #[inline]
    pub const fn as_byte(&self) -> u8 {
        match self {
            Self::Classified => b'C',
            Self::Unclassified => b'U',
        }
    }

    /// Returns the Kraken status code as a static byte slice (`b"C"` or `b"U"`).
    #[inline]
    pub const fn as_bytes(&self) -> &'static [u8] {
        match self {
            Self::Classified => b"C",
            Self::Unclassified => b"U",
        }
    }

    /// Returns the single-character Kraken status code (`"C"` or `"U"`).
    #[inline]
    pub const fn as_str(&self) -> &'static str {
        match self {
            Self::Classified => "C",
            Self::Unclassified => "U",
        }
    }

    /// Returns `true` for [`Self::Classified`].
    #[inline]
    pub const fn is_classified(&self) -> bool {
        matches!(self, Self::Classified)
    }

    /// Returns `true` for [`Self::Unclassified`].
    #[inline]
    pub const fn is_unclassified(&self) -> bool {
        matches!(self, Self::Unclassified)
    }

    #[inline]
    pub(crate) fn parse(code: &[u8]) -> Result<Self, KrakenOutputError> {
        match code {
            b"C" => Ok(Self::Classified),
            b"U" => Ok(Self::Unclassified),
            _ => Err(KrakenOutputError::InvalidStatus),
        }
    }
}

impl fmt::Display for Status {
    #[inline]
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl FromStr for Status {
    type Err = KrakenOutputError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse(s.as_bytes())
    }
}

impl TryFrom<&[u8]> for Status {
    type Error = KrakenOutputError;

    #[inline]
    fn try_from(value: &[u8]) -> Result<Self, Self::Error> {
        Self::parse(value)
    }
}
