use std::io::{self, Write};

use bytes::BufMut;

// Shared FASTQ LF encoders used by `FastqEntry`, `FastqFields`, and `FastqParts`.
// `FastqEntry` and `FastqFields` pass `(header, b"")` so no extra space is
// inserted; `FastqParts` passes `(seqid, description)` and inserts a single
// ASCII space only when `maybe_desc` is non-empty.

#[inline]
pub(super) fn write<W: Write + ?Sized>(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    seq: &[u8],
    sep: &[u8],
    qual: &[u8],
    writer: &mut W,
) -> io::Result<()> {
    writer.write_all(b"@")?;
    writer.write_all(maybe_seqid)?;
    if !maybe_desc.is_empty() {
        writer.write_all(b" ")?;
        writer.write_all(maybe_desc)?;
    }
    writer.write_all(b"\n")?;
    writer.write_all(seq)?;
    writer.write_all(b"\n+")?;
    writer.write_all(sep)?;
    writer.write_all(b"\n")?;
    writer.write_all(qual)?;
    writer.write_all(b"\n")
}

#[inline]
pub(super) fn encode_into_vec(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    seq: &[u8],
    sep: &[u8],
    qual: &[u8],
    buf: &mut Vec<u8>,
) {
    // '@', '+', and the four '\n' line endings add 6 fixed bytes.
    let record_len = 6
        + maybe_seqid.len()
        + if maybe_desc.is_empty() { 0 } else { 1 }
        + maybe_desc.len()
        + seq.len()
        + sep.len()
        + qual.len();
    buf.reserve(record_len);
    buf.push(b'@');
    buf.extend_from_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.push(b' ');
        buf.extend_from_slice(maybe_desc);
    }
    buf.push(b'\n');
    buf.extend_from_slice(seq);
    buf.extend_from_slice(b"\n+");
    buf.extend_from_slice(sep);
    buf.push(b'\n');
    buf.extend_from_slice(qual);
    buf.push(b'\n');
}

#[inline]
pub(super) fn encode_into_buf<B: BufMut + ?Sized>(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    seq: &[u8],
    sep: &[u8],
    qual: &[u8],
    buf: &mut B,
) {
    buf.put_slice(b"@");
    buf.put_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.put_u8(b' ');
        buf.put_slice(maybe_desc);
    }
    buf.put_slice(b"\n");
    buf.put_slice(seq);
    buf.put_slice(b"\n+");
    buf.put_slice(sep);
    buf.put_slice(b"\n");
    buf.put_slice(qual);
    buf.put_slice(b"\n");
}
