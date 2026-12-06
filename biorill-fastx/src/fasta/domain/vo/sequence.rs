use std::iter::FusedIterator;

use memchr::memchr;

/// An iterator over the lines of a FASTA sequence.
///
/// Each item borrows a line without its LF or CRLF terminator. Blank lines yield
/// empty slices. A final terminator adds no extra line.
///
/// ```
/// use biorill_fastx::fasta::FastaField;
///
/// let field = FastaField::new("r1", "AC\r\n\nGU");
/// assert_eq!(field.seq, "AC\r\n\nGU");
/// let mut lines = field.seq_lines();
/// assert_eq!(lines.next(), Some(b"AC".as_slice()));
/// assert!(lines.eq([b"".as_slice(), b"GU"]));
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FastaSequence<'a> {
    buf: &'a [u8],
}

impl<'a> FastaSequence<'a> {
    #[inline]
    pub(super) fn new(buf: &'a [u8]) -> Self {
        Self { buf }
    }

    // With a final LF and no CR, the remaining bytes already contain every
    // line and its output terminator, including any empty lines.
    #[inline]
    pub(super) fn lf_terminated_bytes(&self) -> Option<&'a [u8]> {
        (self.buf.ends_with(b"\n") && memchr(b'\r', self.buf).is_none()).then_some(self.buf)
    }

    /// Returns the number of source bytes remaining, including line endings.
    ///
    /// ```
    /// use biorill_fastx::fasta::FastaField;
    ///
    /// let field = FastaField::new("r", "AC\r\nGT");
    /// let mut lines = field.seq_lines();
    /// assert_eq!(lines.len(), 6);
    /// assert_eq!(lines.next(), Some(b"AC".as_slice()));
    /// assert_eq!(lines.len(), 2);
    /// ```
    #[inline]
    pub fn len(&self) -> usize {
        self.buf.len()
    }

    /// Returns `true` when there are no more lines to yield.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.buf.is_empty()
    }
}

impl<'a> Iterator for FastaSequence<'a> {
    type Item = &'a [u8];

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        let buf = self.buf;
        if buf.is_empty() {
            return None;
        }
        let Some(lf) = memchr(b'\n', buf) else {
            self.buf = &[];
            return Some(buf);
        };
        // For an empty line, this points at LF itself, so the CR check is false.
        let previous = lf.saturating_sub(1);
        // SAFETY: previous <= lf, and memchr found LF at lf in buf.
        let end = if unsafe { *buf.get_unchecked(previous) } == b'\r' {
            previous
        } else {
            lf
        };
        // SAFETY: end <= lf < buf.len(), so both slices are in bounds.
        let (line, rest) = unsafe { (buf.get_unchecked(..end), buf.get_unchecked(lf + 1..)) };
        self.buf = rest;
        Some(line)
    }
}

impl FusedIterator for FastaSequence<'_> {}

#[cfg(test)]
mod tests {
    use super::FastaSequence;

    #[test]
    fn a_final_newline_ends_the_last_line() {
        let mut lines = FastaSequence::new(b"AC\n\r\n");
        assert_eq!(lines.next().unwrap(), b"AC");
        assert_eq!(lines.next().unwrap(), b"");
        assert!(lines.next().is_none());
        assert!(lines.next().is_none());
    }

    #[test]
    fn lines_borrow_the_original_bytes() {
        let bytes = b"AC\r\n\nG*\nUU";
        let mut lines = FastaSequence::new(bytes);
        assert_eq!(lines.next().unwrap(), b"AC");
        assert_eq!(lines.next().unwrap(), b"");
        let third = lines.next().unwrap();
        assert_eq!(third, b"G*");
        assert_eq!(third.as_ptr(), bytes[5..].as_ptr());
        assert_eq!(lines.next().unwrap(), b"UU");
        assert!(lines.next().is_none());
    }
}
