use crate::error::FastqError;
use crate::utils::check::check_quality;

/// The ASCII encoding of Phred scores in a FASTQ quality field.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QualityEncoding {
    /// Phred+33: `!` (33) encodes score 0, valid bytes `!`..=`~` (scores 0–93).
    Phred33,
    /// Phred+64: `@` (64) encodes score 0, valid bytes `@`..=`~` (scores 0–62).
    Phred64,
}

impl QualityEncoding {
    /// Returns the ASCII byte that encodes a Phred score of zero.
    ///
    /// ```
    /// use biorill_fastq::QualityEncoding;
    ///
    /// assert_eq!(QualityEncoding::Phred33.zero(), b'!');
    /// assert_eq!(QualityEncoding::Phred64.zero(), b'@');
    /// ```
    #[inline]
    pub const fn zero(&self) -> u8 {
        match self {
            Self::Phred33 => b'!',
            Self::Phred64 => b'@',
        }
    }
}

/// A borrowed FASTQ quality field validated for its Phred encoding.
///
/// ```
/// use biorill_fastq::{FastqFields, QualityEncoding};
///
/// let fields = FastqFields::new("r", "AC", "", "@I");
/// let quality = fields.quality(QualityEncoding::Phred33)?;
/// assert!(quality.scores().eq([31, 40]));
///
/// let quality = fields.quality(QualityEncoding::Phred64)?;
/// assert!(quality.scores().eq([0, 9]));
/// # Ok::<(), biorill_fastq::error::FastqError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Quality<'a> {
    bytes: &'a [u8],
    encoding: QualityEncoding,
}

impl<'a> Quality<'a> {
    /// Checks the encoded bytes and borrows them without copying.
    ///
    /// Phred+33 accepts `!` through `~`, and Phred+64 accepts `@` through `~`.
    /// Both accept an empty quality field.
    ///
    /// # Errors
    /// Returns [`FastqError::Quality`] with the first invalid byte and its
    /// zero-based offset in the field.
    #[inline]
    pub fn new(bytes: &'a [u8], encoding: QualityEncoding) -> Result<Self, FastqError> {
        check_quality(bytes, &encoding)?;
        Ok(Self { bytes, encoding })
    }

    /// Yields numeric Phred scores in sequence order without allocating.
    #[inline]
    pub fn scores(&self) -> impl DoubleEndedIterator<Item = u8> + ExactSizeIterator + 'a {
        let zero = self.encoding.zero();
        // `Quality::new` verified every byte is in `zero..=b'~'`, so `*byte - zero` cannot underflow.
        self.bytes.iter().map(move |byte| *byte - zero)
    }
}

#[cfg(test)]
mod tests {
    use super::{FastqError, Quality, QualityEncoding};

    #[test]
    fn phred33_rejects_an_invalid_suffix_at_construction() {
        assert_eq!(
            Quality::new(b"!~ ", QualityEncoding::Phred33),
            Err(FastqError::Quality {
                index: 2,
                byte: b' '
            })
        );
    }

    #[test]
    fn phred64_reports_the_first_byte_outside_its_range() {
        assert_eq!(
            Quality::new(b"@~?!", QualityEncoding::Phred64),
            Err(FastqError::Quality {
                index: 2,
                byte: b'?'
            })
        );
        assert_eq!(
            Quality::new(&[b'@', 127], QualityEncoding::Phred64),
            Err(FastqError::Quality {
                index: 1,
                byte: 127
            })
        );
    }

    #[test]
    fn scores_decode_both_ends_of_each_encoding() {
        let standard = Quality::new(b"!~", QualityEncoding::Phred33).unwrap();
        let legacy = Quality::new(b"@~", QualityEncoding::Phred64).unwrap();
        assert!(standard.scores().eq([0, 93]));
        assert!(legacy.scores().eq([0, 62]));
    }
}
