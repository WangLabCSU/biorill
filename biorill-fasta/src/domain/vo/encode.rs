use std::io::{self, Write};
use std::ptr;

use bytes::BufMut;
use memchr::memchr;

use super::FastaSequence;

// Shared FASTA encoders. Callers with an unsplit header (`FastaEntry`, `FastaFields`)
// pass `(header, b"")`; `FastaParts` passes `(seqid, description)` so a single space
// is emitted only when `maybe_desc` is nonempty.

// Keep the common LF path inlined into `FastaFields::write` and `FastaParts::write`
// so `FastaFields` constant-folds the empty description branch and skips call overhead.
#[inline(always)]
pub(super) fn write<W: Write + ?Sized>(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    seq: &[u8],
    writer: &mut W,
) -> io::Result<()> {
    writer.write_all(b">")?;
    writer.write_all(maybe_seqid)?;
    if !maybe_desc.is_empty() {
        writer.write_all(b" ")?;
        writer.write_all(maybe_desc)?;
    }
    writer.write_all(b"\n")?;
    // Fast path: without '\r', the sequence is already LF-normalized and needs at most
    // one trailing '\n' when nonempty and unterminated.
    if memchr(b'\r', seq).is_none() {
        if !seq.is_empty() {
            writer.write_all(seq)?;
            if !seq.ends_with(b"\n") {
                writer.write_all(b"\n")?;
            }
        }
        return Ok(());
    }
    write_lines(FastaSequence::new(seq), writer)
}

// Non-inlined entry point for `FastaEntry::write`'s slow path (CRLF or unterminated EOF).
// Without this wrapper, `#[inline(always)]` on `write` would inline all field writes into
// `FastaEntry::write` and bloat its single-`write_all` fast path.
#[cold]
#[inline(never)]
pub(super) fn write_cold<W: Write + ?Sized>(
    header: &[u8],
    seq: &[u8],
    writer: &mut W,
) -> io::Result<()> {
    write(header, b"", seq, writer)
}

// Rare CRLF fallback: kept out-of-line so the per-line `memchr` loop does not bloat
// the inlined LF fast path of `write`.
#[cold]
#[inline(never)]
fn write_lines<W: Write + ?Sized>(seq: FastaSequence<'_>, writer: &mut W) -> io::Result<()> {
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
    seq: &[u8],
    buf: &mut Vec<u8>,
) {
    if memchr(b'\r', seq).is_some() {
        encode_crlf_into_vec(maybe_seqid, maybe_desc, seq, buf);
        return;
    }
    // Fast path: already LF-normalized sequence — reserve once and write directly into
    // spare capacity to avoid repeated length/capacity checks per field.
    let trailing_lf = usize::from(!seq.is_empty() && !seq.ends_with(b"\n"));
    let sep_len = usize::from(!maybe_desc.is_empty());
    let record_len = 2usize
        .saturating_add(maybe_seqid.len())
        .saturating_add(sep_len)
        .saturating_add(maybe_desc.len())
        .saturating_add(seq.len())
        .saturating_add(trailing_lf);
    buf.reserve(record_len);
    let old_len = buf.len();
    // SAFETY: `buf.reserve(record_len)` panics if `old_len + record_len > isize::MAX as usize`,
    // so returning guarantees no `saturating_add` saturated and `spare_capacity_mut()` has at
    // least `record_len` writable bytes. Each write advances `dst` by its exact length, summing
    // to `record_len`, and the input slices cannot overlap `buf`'s uninitialized spare tail.
    unsafe {
        let mut dst = buf.spare_capacity_mut().as_mut_ptr().cast::<u8>();
        dst.write(b'>');
        dst = dst.add(1);
        ptr::copy_nonoverlapping(maybe_seqid.as_ptr(), dst, maybe_seqid.len());
        dst = dst.add(maybe_seqid.len());
        if !maybe_desc.is_empty() {
            dst.write(b' ');
            dst = dst.add(1);
            ptr::copy_nonoverlapping(maybe_desc.as_ptr(), dst, maybe_desc.len());
            dst = dst.add(maybe_desc.len());
        }
        dst.write(b'\n');
        dst = dst.add(1);
        ptr::copy_nonoverlapping(seq.as_ptr(), dst, seq.len());
        if trailing_lf != 0 {
            dst.add(seq.len()).write(b'\n');
        }
        buf.set_len(old_len + record_len);
    }
}

// Rare CRLF fallback: kept out-of-line so `encode_into_vec` stays small enough to inline
// into `FastaFields::encode_into_vec` and `FastaParts::encode_into_vec`.
#[cold]
#[inline(never)]
fn encode_crlf_into_vec(maybe_seqid: &[u8], maybe_desc: &[u8], seq: &[u8], buf: &mut Vec<u8>) {
    let sep_len = usize::from(!maybe_desc.is_empty());
    let extra_lf = usize::from(!seq.is_empty());
    let record_len = 2 + maybe_seqid.len() + sep_len + maybe_desc.len() + seq.len() + extra_lf;
    buf.reserve(record_len);
    buf.push(b'>');
    buf.extend_from_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.push(b' ');
        buf.extend_from_slice(maybe_desc);
    }
    buf.push(b'\n');
    for line in FastaSequence::new(seq) {
        buf.extend_from_slice(line);
        buf.push(b'\n');
    }
}

#[inline]
pub(super) fn encode_into_buf<B: BufMut + ?Sized>(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    seq: &[u8],
    buf: &mut B,
) {
    buf.put_slice(b">");
    buf.put_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.put_u8(b' ');
        buf.put_slice(maybe_desc);
    }
    buf.put_slice(b"\n");
    // Fall back to line-by-line writes if a fixed-capacity buffer cannot fit the whole
    // sequence at once, so every line that fits is written before panicking.
    if memchr(b'\r', seq).is_none() {
        let trailing_lf = usize::from(!seq.is_empty() && !seq.ends_with(b"\n"));
        if buf.remaining_mut() >= seq.len().saturating_add(trailing_lf) {
            buf.put_slice(seq);
            if trailing_lf != 0 {
                buf.put_u8(b'\n');
            }
            return;
        }
    }
    for line in FastaSequence::new(seq) {
        buf.put_slice(line);
        buf.put_slice(b"\n");
    }
}

#[cfg(test)]
mod tests {
    use bytes::BytesMut;

    use super::{encode_into_buf, encode_into_vec, write};

    #[test]
    fn all_encoders_match_across_lf_unterminated_empty_and_crlf_sequences() {
        let cases = [
            (
                b"r".as_slice(),
                b"".as_slice(),
                b"".as_slice(),
                b">r\n".as_slice(),
            ),
            (b"r", b"desc", b"", b">r desc\n"),
            (b"r", b"", b"\n", b">r\n\n"),
            (b"r", b"", b"AC", b">r\nAC\n"),
            (b"r", b"desc", b"AC\nGT", b">r desc\nAC\nGT\n"),
            (b"r", b"", b"AC\n\nGT\n", b">r\nAC\n\nGT\n"),
            (b"r", b"desc", b"AC\r\nGT\r\n", b">r desc\nAC\nGT\n"),
            (b"r", b"", b"AC\r\nGT", b">r\nAC\nGT\n"),
        ];
        for (id, desc, seq, expected) in cases {
            let mut written = Vec::new();
            write(id, desc, seq, &mut written).unwrap();
            assert_eq!(written, expected);

            let mut vec_out = b"p\n".to_vec();
            encode_into_vec(id, desc, seq, &mut vec_out);
            assert_eq!(&vec_out[2..], expected);

            let mut buf_out = BytesMut::from("p\n");
            encode_into_buf(id, desc, seq, &mut buf_out);
            assert_eq!(&buf_out[2..], expected);
        }
    }

    #[test]
    fn a_full_fixed_buffer_keeps_the_completed_header() {
        let mut out = [0; 3];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            encode_into_buf(b"r", b"", b"ACG", &mut out.as_mut_slice());
        }));
        assert!(result.is_err());
        assert_eq!(&out, b">r\n");
    }

    #[test]
    fn a_short_fixed_buffer_keeps_the_lines_that_fit() {
        let mut out = [0; 6];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            encode_into_buf(b"r", b"", b"AC\nGT\n", &mut out.as_mut_slice());
        }));
        assert!(result.is_err());
        assert_eq!(&out, b">r\nAC\n");
    }
}
