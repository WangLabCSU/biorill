use std::iter::FusedIterator;

use memchr::memchr;

/// An iterator over the lines of a FASTA sequence.
///
/// Each item borrows a line without its trailing LF (`\n`) or CRLF (`\r\n`).
/// Blank lines yield empty slices, and a trailing line ending adds no extra item
/// (for example, `b"AC\n\r\n"` yields `b"AC"` and `b""`).
///
/// ```
/// use biorill_fasta::FastaFields;
///
/// let fields = FastaFields::new("r1", "AC\r\n\nGU");
/// assert_eq!(fields.seq, "AC\r\n\nGU");
/// let mut lines = fields.seq_lines();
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

    // Fast path for encoders: if the sequence ends with '\n' and contains no '\r'
    // (e.g. `b"AC\n\nGT\n"`), its bytes are already LF-normalized and can be copied verbatim.
    #[inline]
    pub(super) fn lf_terminated_bytes(&self) -> Option<&'a [u8]> {
        (self.buf.ends_with(b"\n") && memchr(b'\r', self.buf).is_none()).then_some(self.buf)
    }

    /// Returns the number of remaining sequence bytes, including line endings.
    ///
    /// ```
    /// use biorill_fasta::FastaFields;
    ///
    /// let fields = FastaFields::new("r", "AC\r\nGT");
    /// let mut lines = fields.seq_lines();
    /// assert_eq!(lines.len(), 6);
    /// assert_eq!(lines.next(), Some(b"AC".as_slice()));
    /// assert_eq!(lines.len(), 2);
    /// ```
    #[inline]
    pub fn len(&self) -> usize {
        self.buf.len()
    }

    /// Returns `true` when no sequence bytes remain to yield.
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
        // Final line has no trailing '\n' (ends at EOF): yield the remaining bytes and stop.
        let Some(lf) = memchr(b'\n', buf) else {
            self.buf = &[];
            return Some(buf);
        };
        // Strip '\r' for CRLF (`\r\n`). For an empty line (`lf == 0`, e.g. `b"\nAC"`),
        // `previous` saturates to 0 (pointing at '\n'), so the `== b'\r'` check is false
        // and `end` stays 0.
        let previous = lf.saturating_sub(1);
        // SAFETY: memchr found b'\n' at `lf`, so `previous <= lf < buf.len()`.
        let end = if unsafe { *buf.get_unchecked(previous) } == b'\r' {
            previous
        } else {
            lf
        };
        // Advance past '\n' (`lf + 1..`); if '\n' was the final byte, `rest` is empty so
        // the trailing newline does not yield an extra empty line.
        // SAFETY: `end <= lf < buf.len()`, so `..end` and `lf + 1..` (`lf + 1 <= buf.len()`) are in bounds.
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
