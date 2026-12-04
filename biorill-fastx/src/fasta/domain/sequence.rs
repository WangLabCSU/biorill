use memchr::memchr_iter;
use stringbytes::StringBytes;

use super::lines;
use crate::fasta::error::FastaError;
use crate::sequence::iupac_mismatch;

/// The sequence of one FASTA record, including any original line endings.
///
/// Protein and nucleotide sequences are both accepted. Use [`Self::check`]
/// to check the whole sequence, or call it on a single line returned by [`Self::lines`].
///
/// ```
/// use biorill_fastx::fasta::{error::FastaError, FastaSequence};
///
/// let sequence = FastaSequence::new("AC\r\nG*\n");
/// let mut lines = sequence.lines();
/// let first = lines.next().unwrap();
/// assert_eq!(first.as_bytes(), b"AC");
/// first.check()?;
/// let second = lines.next().unwrap();
/// assert!(matches!(second.check(),
///     Err(FastaError::InvalidSequence { index: 1, byte: b'*' })));
/// # Ok::<(), FastaError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastaSequence<T>(T);

impl<T> FastaSequence<T> {
    /// Returns the original storage, consuming the sequence.
    pub fn into_inner(self) -> T {
        self.0
    }

    /// Takes the sequence as supplied, including any line endings.
    pub fn new(sequence: T) -> Self {
        Self(sequence)
    }
}

impl<T> AsRef<T> for FastaSequence<T> {
    /// Borrows the original storage.
    fn as_ref(&self) -> &T {
        &self.0
    }
}

impl<T: StringBytes> FastaSequence<T> {
    /// Checks for a FASTA header marker at the beginning of a sequence line.
    ///
    /// # Errors
    /// Returns [`FastaError::InvalidSequence`] if a line starts with `>`.
    pub fn check_format(&self) -> Result<(), FastaError> {
        let bytes = self.as_bytes();
        for i in memchr_iter(b'>', bytes) {
            if i == 0 || bytes[i - 1] == b'\n' {
                let index = lines(&bytes[..i]).map(<[u8]>::len).sum();
                return Err(FastaError::InvalidSequence { index, byte: b'>' });
            }
        }
        Ok(())
    }

    /// Borrows the stored bytes, including line endings.
    pub fn as_bytes(&self) -> &[u8] {
        self.0.as_bytes()
    }

    /// Borrows each line as a sequence, removing its LF or CRLF terminator.
    /// Empty lines yield empty sequences. A final terminator adds no extra line.
    pub fn lines(&self) -> impl Iterator<Item = FastaSequence<&[u8]>> {
        lines(self.as_bytes()).map(FastaSequence)
    }

    /// Copies the sequence into one vector, removing LF and CRLF line endings.
    /// All other bytes, including spaces and unpaired carriage returns, are retained.
    pub fn to_unwrapped_vec(&self) -> Vec<u8> {
        let mut sequence = Vec::with_capacity(self.as_bytes().len());
        for line in lines(self.as_bytes()) {
            sequence.extend_from_slice(line);
        }
        sequence
    }

    /// Checks for IUPAC DNA or RNA nucleotides, ignoring ASCII case and line endings.
    ///
    /// # Errors
    /// Returns the first invalid byte and its zero-based offset in this sequence,
    /// excluding line endings. When called on a single line the offset is local to it.
    pub fn check(&self) -> Result<(), FastaError> {
        let mut offset = 0;
        for line in lines(self.as_bytes()) {
            if let Some(index) = iupac_mismatch(line) {
                return Err(FastaError::InvalidSequence {
                    index: offset + index,
                    byte: line[index],
                });
            }
            offset += line.len();
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::FastaSequence;
    use crate::fasta::error::FastaError;

    #[test]
    fn borrowed_lines_can_be_checked_independently() {
        let bytes = b"AC\r\n\nG*\nUU";
        let sequence = FastaSequence::new(bytes.as_slice());
        let mut lines = sequence.lines();
        assert_eq!(lines.next().unwrap().into_inner(), b"AC");
        assert_eq!(lines.next().unwrap().into_inner(), b"");
        let third = lines.next().unwrap();
        assert_eq!(third.as_bytes().as_ptr(), bytes[5..].as_ptr());
        assert!(matches!(
            third.check(),
            Err(FastaError::InvalidSequence {
                index: 1,
                byte: b'*'
            })
        ));
        assert!(lines.next().unwrap().check().is_ok());
        assert!(lines.next().is_none());
        assert!(matches!(
            sequence.check(),
            Err(FastaError::InvalidSequence {
                index: 3,
                byte: b'*'
            })
        ));
    }

    #[test]
    fn wrapped_nucleotide_check_reports_the_first_invalid_byte_after_many_lf_lines() {
        let mut sequence = b"acgturyswkmbdhvn\n".repeat(16);
        sequence.extend_from_slice(b"*X");
        assert!(matches!(
            FastaSequence::new(sequence).check(),
            Err(FastaError::InvalidSequence {
                index: 256,
                byte: b'*'
            })
        ));
    }

    #[test]
    fn wrapped_nucleotide_check_rejects_a_literal_carriage_return() {
        for sequence in [b"AC\nGU\r".as_slice(), b"AC\r\nGU\rA", b"AC\nGU\r\r\n"] {
            assert!(matches!(
                FastaSequence::new(sequence).check(),
                Err(FastaError::InvalidSequence {
                    index: 4,
                    byte: b'\r'
                })
            ));
        }
    }
}
