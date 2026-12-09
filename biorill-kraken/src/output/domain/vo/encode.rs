use std::convert::Infallible;
use std::io::{self, Write};

use bytes::BufMut;
use stringbytes::AsBytes;

use super::{FragmentHits, Lca, LcaList, Mapping, ReadLength, TaxonLabel};

pub(super) trait ByteSink {
    type Err;

    fn push_slice(&mut self, bytes: &[u8]) -> Result<(), Self::Err>;

    #[inline]
    fn push_byte(&mut self, byte: u8) -> Result<(), Self::Err> {
        self.push_slice(&[byte])
    }

    #[inline]
    fn push_u64(&mut self, value: u64) -> Result<(), Self::Err> {
        let mut buf = [0u8; 20];
        let digits = format_u64(value, &mut buf);
        self.push_slice(digits)
    }
}

pub(super) struct VecSink<'a>(pub(super) &'a mut Vec<u8>);

impl ByteSink for VecSink<'_> {
    type Err = Infallible;

    #[inline]
    fn push_slice(&mut self, bytes: &[u8]) -> Result<(), Self::Err> {
        self.0.extend_from_slice(bytes);
        Ok(())
    }

    #[inline]
    fn push_byte(&mut self, byte: u8) -> Result<(), Self::Err> {
        self.0.push(byte);
        Ok(())
    }
}

pub(super) struct BufMutSink<'a, B: BufMut + ?Sized>(pub(super) &'a mut B);

impl<B: BufMut + ?Sized> ByteSink for BufMutSink<'_, B> {
    type Err = Infallible;

    #[inline]
    fn push_slice(&mut self, bytes: &[u8]) -> Result<(), Self::Err> {
        self.0.put_slice(bytes);
        Ok(())
    }

    #[inline]
    fn push_byte(&mut self, byte: u8) -> Result<(), Self::Err> {
        self.0.put_u8(byte);
        Ok(())
    }
}

#[inline]
pub(super) fn write_columns<W: Write + ?Sized>(
    status: &[u8],
    seqid: &[u8],
    taxon: &[u8],
    length: &[u8],
    hitlist: &[u8],
    writer: &mut W,
) -> io::Result<()> {
    writer.write_all(status)?;
    writer.write_all(b"\t")?;
    writer.write_all(seqid)?;
    writer.write_all(b"\t")?;
    writer.write_all(taxon)?;
    writer.write_all(b"\t")?;
    writer.write_all(length)?;
    writer.write_all(b"\t")?;
    writer.write_all(hitlist)?;
    writer.write_all(b"\n")
}

#[inline]
pub(super) fn encode_columns_into_vec(
    status: &[u8],
    seqid: &[u8],
    taxon: &[u8],
    length: &[u8],
    hitlist: &[u8],
    buf: &mut Vec<u8>,
) {
    let record_len = 5 + status.len() + seqid.len() + taxon.len() + length.len() + hitlist.len();
    buf.reserve(record_len);
    buf.extend_from_slice(status);
    buf.push(b'\t');
    buf.extend_from_slice(seqid);
    buf.push(b'\t');
    buf.extend_from_slice(taxon);
    buf.push(b'\t');
    buf.extend_from_slice(length);
    buf.push(b'\t');
    buf.extend_from_slice(hitlist);
    buf.push(b'\n');
}

#[inline]
pub(super) fn encode_columns_into_buf<B: BufMut + ?Sized>(
    status: &[u8],
    seqid: &[u8],
    taxon: &[u8],
    length: &[u8],
    hitlist: &[u8],
    buf: &mut B,
) {
    buf.put_slice(status);
    buf.put_u8(b'\t');
    buf.put_slice(seqid);
    buf.put_u8(b'\t');
    buf.put_slice(taxon);
    buf.put_u8(b'\t');
    buf.put_slice(length);
    buf.put_u8(b'\t');
    buf.put_slice(hitlist);
    buf.put_u8(b'\n');
}

pub(super) fn encode_taxon_label<S: ByteSink, T: AsBytes>(
    label: &TaxonLabel<T>,
    sink: &mut S,
) -> Result<(), S::Err> {
    if let Some(term) = label.term() {
        sink.push_slice(term)?;
        sink.push_slice(b" (taxid ")?;
        sink.push_u64(label.taxid().as_u64())?;
        sink.push_byte(b')')
    } else {
        sink.push_u64(label.taxid().as_u64())
    }
}

pub(super) fn encode_read_length<S: ByteSink>(
    length: ReadLength,
    sink: &mut S,
) -> Result<(), S::Err> {
    match length {
        ReadLength::Single(len) => sink.push_u64(len),
        ReadLength::Paired(first, second) => {
            sink.push_u64(first)?;
            sink.push_byte(b'|')?;
            sink.push_u64(second)
        }
    }
}

pub(super) fn encode_fragment_hitlist<S: ByteSink>(
    hits: &FragmentHits,
    sink: &mut S,
) -> Result<(), S::Err> {
    match hits {
        FragmentHits::Single(read) => encode_lca_list(read.hitlist(), sink),
        FragmentHits::Paired(first, second) => {
            encode_lca_list(first.hitlist(), sink)?;
            sink.push_slice(b" |:| ")?;
            encode_lca_list(second.hitlist(), sink)
        }
        FragmentHits::Quick { taxid, .. } => {
            sink.push_u64(taxid.as_u64())?;
            sink.push_slice(b":Q")
        }
    }
}

pub(super) fn encode_lca_list<S: ByteSink>(list: &LcaList, sink: &mut S) -> Result<(), S::Err> {
    if list.is_empty() && !list.is_translated() {
        return sink.push_slice(b"0:0");
    }
    let mut need_space = false;
    for (frame_index, frame) in list.frames().enumerate() {
        if frame_index > 0 {
            if need_space {
                sink.push_byte(b' ')?;
            }
            sink.push_slice(b"-:-")?;
            need_space = true;
        }
        for run in frame {
            if need_space {
                sink.push_byte(b' ')?;
            }
            encode_lca(*run, sink)?;
            need_space = true;
        }
    }
    Ok(())
}

fn encode_lca<S: ByteSink>(run: Lca, sink: &mut S) -> Result<(), S::Err> {
    match run.mapping() {
        Mapping::Taxon(taxid) => {
            if run.is_marked_unique() {
                sink.push_byte(b'*')?;
            }
            sink.push_u64(taxid.as_u64())?;
        }
        Mapping::Ambiguous => sink.push_byte(b'A')?,
        Mapping::NoHit => sink.push_byte(b'0')?,
    }
    sink.push_byte(b':')?;
    sink.push_u64(run.kmer_count())
}

// Formats `value` as ASCII decimal digits from right to left into a 20-byte stack buffer.
#[inline]
fn format_u64(mut value: u64, buf: &mut [u8; 20]) -> &[u8] {
    if value == 0 {
        return b"0";
    }
    let mut pos = buf.len();
    while value > 0 {
        pos -= 1;
        // SAFETY: `u64::MAX` has 20 decimal digits, so at most 20 iterations run
        // and `0 <= pos < buf.len() == 20`.
        unsafe {
            *buf.get_unchecked_mut(pos) = b'0' + (value % 10) as u8;
        }
        value /= 10;
    }
    // SAFETY: `value > 0` ran at least once, so `0 <= pos < buf.len() == 20`.
    unsafe { buf.get_unchecked(pos..) }
}
