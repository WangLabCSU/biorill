use std::io::{self, Write};

use bytes::BufMut;

use super::FastaSequence;

// Shared FASTA encoders. Callers with an unsplit header (`FastaEntry`, `FastaFields`)
// pass `(header, b"")`; `FastaParts` passes `(seqid, description)` so a single space
// is emitted only when `maybe_desc` is nonempty.

#[inline]
pub(super) fn write<W: Write + ?Sized>(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    seq: FastaSequence<'_>,
    writer: &mut W,
) -> io::Result<()> {
    writer.write_all(b">")?;
    writer.write_all(maybe_seqid)?;
    if !maybe_desc.is_empty() {
        writer.write_all(b" ")?;
        writer.write_all(maybe_desc)?;
    }
    writer.write_all(b"\n")?;
    // Fast path: write already LF-normalized sequence bytes in one call.
    if let Some(body) = seq.lf_terminated_bytes() {
        return writer.write_all(body);
    }
    for line in seq {
        writer.write_all(line)?;
        writer.write_all(b"\n")?;
    }
    Ok(())
}

#[inline]
pub(super) fn encode_into_vec(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    seq: FastaSequence<'_>,
    buf: &mut Vec<u8>,
) {
    let body = seq.lf_terminated_bytes();
    // Reserve an upper bound: 2 bytes for '>' and the header '\n', optional ' ' before a
    // nonempty description, `seq.len()`, plus 1 byte if a nonempty sequence lacks a trailing
    // '\n' (e.g. `b"AC"` -> `b"AC\n"`). Normalizing `\r\n` to `\n` only shortens the output.
    let extra_lf = if body.is_none() && !seq.is_empty() {
        1
    } else {
        0
    };
    let record_len = 2
        + maybe_seqid.len()
        + if maybe_desc.is_empty() { 0 } else { 1 }
        + maybe_desc.len()
        + seq.len()
        + extra_lf;
    buf.reserve(record_len);
    buf.push(b'>');
    buf.extend_from_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.push(b' ');
        buf.extend_from_slice(maybe_desc);
    }
    buf.push(b'\n');
    // Fast path: copy already LF-normalized sequence bytes in one slice append.
    if let Some(body) = body {
        buf.extend_from_slice(body);
        return;
    }
    for line in seq {
        buf.extend_from_slice(line);
        buf.push(b'\n');
    }
}

#[inline]
pub(super) fn encode_into_buf<B: BufMut + ?Sized>(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    seq: FastaSequence<'_>,
    buf: &mut B,
) {
    buf.put_slice(b">");
    buf.put_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.put_u8(b' ');
        buf.put_slice(maybe_desc);
    }
    buf.put_slice(b"\n");
    if let Some(body) = seq.lf_terminated_bytes() {
        // Fall back to line-by-line writes if a fixed-capacity buffer cannot fit the whole
        // sequence at once, so every line that fits is written before panicking.
        if buf.remaining_mut() >= body.len() {
            buf.put_slice(body);
            return;
        }
    }
    for line in seq {
        buf.put_slice(line);
        buf.put_slice(b"\n");
    }
}

#[cfg(test)]
mod tests {
    use super::{encode_into_buf, FastaSequence};

    #[test]
    fn a_full_fixed_buffer_keeps_the_completed_header() {
        let mut out = [0; 3];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            encode_into_buf(
                b"r",
                b"",
                FastaSequence::new(b"ACG"),
                &mut out.as_mut_slice(),
            );
        }));
        assert!(result.is_err());
        assert_eq!(&out, b">r\n");
    }

    #[test]
    fn a_short_fixed_buffer_keeps_the_lines_that_fit() {
        let mut out = [0; 6];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            encode_into_buf(
                b"r",
                b"",
                FastaSequence::new(b"AC\nGT\n"),
                &mut out.as_mut_slice(),
            );
        }));
        assert!(result.is_err());
        assert_eq!(&out, b">r\nAC\n");
    }
}
