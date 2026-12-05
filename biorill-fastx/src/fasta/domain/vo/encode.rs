use std::io::{self, Write};

#[cfg(feature = "bytes")]
use bytes::BufMut;

use super::FastaSequence;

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
    // '>', the header LF, and a possible final LF take at most three extra bytes.
    let record_len = 3
        + maybe_seqid.len()
        + if maybe_desc.is_empty() { 0 } else { 1 }
        + maybe_desc.len()
        + seq.len();
    buf.reserve(record_len);
    buf.push(b'>');
    buf.extend_from_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.push(b' ');
        buf.extend_from_slice(maybe_desc);
    }
    buf.push(b'\n');
    for line in seq {
        buf.extend_from_slice(line);
        buf.push(b'\n');
    }
}

#[cfg(feature = "bytes")]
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
    for line in seq {
        buf.put_slice(line);
        buf.put_slice(b"\n");
    }
}

#[cfg(all(test, feature = "bytes"))]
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
}
