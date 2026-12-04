use std::io::{self, Write};

#[cfg(feature = "bytes")]
use bytes::BufMut;

#[inline]
pub(super) fn write<W: Write + ?Sized>(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    sequence: &[u8],
    separator: &[u8],
    quality: &[u8],
    writer: &mut W,
) -> io::Result<()> {
    writer.write_all(b"@")?;
    writer.write_all(maybe_seqid)?;
    if !maybe_desc.is_empty() {
        writer.write_all(b" ")?;
        writer.write_all(maybe_desc)?;
    }
    writer.write_all(b"\n")?;
    writer.write_all(sequence)?;
    writer.write_all(b"\n+")?;
    writer.write_all(separator)?;
    writer.write_all(b"\n")?;
    writer.write_all(quality)?;
    writer.write_all(b"\n")
}

#[inline]
pub(super) fn encode_into_vec(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    sequence: &[u8],
    separator: &[u8],
    quality: &[u8],
    buf: &mut Vec<u8>,
) {
    // '@', '+', and the four line endings take six bytes.
    let record_len = 6
        + maybe_seqid.len()
        + if maybe_desc.is_empty() { 0 } else { 1 }
        + maybe_desc.len()
        + sequence.len()
        + separator.len()
        + quality.len();
    buf.reserve(record_len);
    buf.push(b'@');
    buf.extend_from_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.push(b' ');
        buf.extend_from_slice(maybe_desc);
    }
    buf.push(b'\n');
    buf.extend_from_slice(sequence);
    buf.extend_from_slice(b"\n+");
    buf.extend_from_slice(separator);
    buf.push(b'\n');
    buf.extend_from_slice(quality);
    buf.push(b'\n');
}

#[cfg(feature = "bytes")]
#[inline]
pub(super) fn encode_into_buf<B: BufMut + ?Sized>(
    maybe_seqid: &[u8],
    maybe_desc: &[u8],
    sequence: &[u8],
    separator: &[u8],
    quality: &[u8],
    buf: &mut B,
) {
    buf.put_slice(b"@");
    buf.put_slice(maybe_seqid);
    if !maybe_desc.is_empty() {
        buf.put_u8(b' ');
        buf.put_slice(maybe_desc);
    }
    buf.put_slice(b"\n");
    buf.put_slice(sequence);
    buf.put_slice(b"\n+");
    buf.put_slice(separator);
    buf.put_slice(b"\n");
    buf.put_slice(quality);
    buf.put_slice(b"\n");
}
