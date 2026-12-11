use std::convert::Infallible;
use std::io::{self, Write};

use bytes::BufMut;
use stringbytes::AsBytes;

use super::{Hits, KrakenOutputFields, Lca, LcaList, Mapping, ReadLength, Status, TaxonLabel};

#[inline]
pub(super) fn write_fields<T: AsBytes, W: Write + ?Sized>(
    fields: &KrakenOutputFields<T>,
    writer: &mut W,
) -> io::Result<()> {
    encode_fields(fields, &mut WriteSink(writer))
}

#[inline]
pub(super) fn encode_fields_into_vec<T: AsBytes>(
    fields: &KrakenOutputFields<T>,
    buf: &mut Vec<u8>,
) {
    buf.reserve(fields_encoded_len(fields));
    encode_fields_into_buf(fields, buf);
}

#[inline]
pub(super) fn encode_fields_into_buf<T: AsBytes, B: BufMut + ?Sized>(
    fields: &KrakenOutputFields<T>,
    buf: &mut B,
) {
    let Ok(()) = encode_fields(fields, &mut BufSink(buf));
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

trait Sink {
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

struct BufSink<'a, B: BufMut + ?Sized>(&'a mut B);

impl<B: BufMut + ?Sized> Sink for BufSink<'_, B> {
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

struct WriteSink<'a, W: Write + ?Sized>(&'a mut W);

impl<W: Write + ?Sized> Sink for WriteSink<'_, W> {
    type Err = io::Error;

    #[inline]
    fn push_slice(&mut self, bytes: &[u8]) -> Result<(), Self::Err> {
        self.0.write_all(bytes)
    }
}

fn encode_fields<S: Sink, T: AsBytes>(
    fields: &KrakenOutputFields<T>,
    sink: &mut S,
) -> Result<(), S::Err> {
    let status = match fields.status {
        Status::Classified => b'C',
        Status::Unclassified => b'U',
    };
    sink.push_byte(status)?;
    sink.push_byte(b'\t')?;
    sink.push_slice(fields.seqid.as_bytes())?;
    sink.push_byte(b'\t')?;
    encode_taxon_label(&fields.taxon, sink)?;
    sink.push_byte(b'\t')?;
    encode_hits(&fields.hits, sink)?;
    sink.push_byte(b'\n')
}

fn encode_taxon_label<S: Sink, T: AsBytes>(
    label: &TaxonLabel<T>,
    sink: &mut S,
) -> Result<(), S::Err> {
    if let Some(term) = label.term() {
        sink.push_slice(term.as_bytes())?;
        sink.push_slice(b" (taxid ")?;
        sink.push_u64(u64::from(label.taxid()))?;
        sink.push_byte(b')')
    } else {
        sink.push_u64(u64::from(label.taxid()))
    }
}

fn encode_hits<S: Sink, T: AsBytes>(hits: &Hits<T>, sink: &mut S) -> Result<(), S::Err> {
    match hits {
        Hits::Raw(length, raw) => {
            encode_read_length(*length, sink)?;
            sink.push_byte(b'\t')?;
            sink.push_slice(raw.as_bytes())
        }
        Hits::Single(len, list) => {
            sink.push_u64(*len)?;
            sink.push_byte(b'\t')?;
            encode_lca_list(list, sink)
        }
        Hits::Paired((first_len, first), (second_len, second)) => {
            sink.push_u64(*first_len)?;
            sink.push_byte(b'|')?;
            sink.push_u64(*second_len)?;
            sink.push_byte(b'\t')?;
            encode_lca_list(first, sink)?;
            sink.push_slice(b" |:| ")?;
            encode_lca_list(second, sink)
        }
        Hits::Quick(length, taxid) => {
            encode_read_length(*length, sink)?;
            sink.push_byte(b'\t')?;
            sink.push_u64(u64::from(*taxid))?;
            sink.push_slice(b":Q")
        }
    }
}

fn encode_read_length<S: Sink>(length: ReadLength, sink: &mut S) -> Result<(), S::Err> {
    match length {
        ReadLength::Single(len) => sink.push_u64(len),
        ReadLength::Paired(first, second) => {
            sink.push_u64(first)?;
            sink.push_byte(b'|')?;
            sink.push_u64(second)
        }
    }
}

fn encode_lca_list<S: Sink>(list: &LcaList, sink: &mut S) -> Result<(), S::Err> {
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

fn encode_lca<S: Sink>(run: Lca, sink: &mut S) -> Result<(), S::Err> {
    match run.mapping() {
        Mapping::Taxon(taxid) => {
            if run.is_marked_unique() {
                sink.push_byte(b'*')?;
            }
            sink.push_u64(u64::from(taxid))?;
        }
        Mapping::Ambiguous => sink.push_byte(b'A')?,
        Mapping::NoHit => sink.push_byte(b'0')?,
    }
    sink.push_byte(b':')?;
    sink.push_u64(run.kmer_count())
}

#[inline]
fn fields_encoded_len<T: AsBytes>(fields: &KrakenOutputFields<T>) -> usize {
    // 1 status byte + 3 tabs before hits + 1 trailing LF = 5 fixed bytes;
    // `hits_encoded_len` includes the tab between length and hitlist.
    5 + fields.seqid.as_bytes().len()
        + taxon_label_encoded_len(&fields.taxon)
        + hits_encoded_len(&fields.hits)
}

#[inline]
fn taxon_label_encoded_len<T: AsBytes>(label: &TaxonLabel<T>) -> usize {
    let digits = decimal_len(u64::from(label.taxid()));
    match label.term() {
        // `term` + ` (taxid ` (8 bytes) + digits + `)` (1 byte)
        Some(term) => term.as_bytes().len() + 9 + digits,
        None => digits,
    }
}

#[inline]
fn hits_encoded_len<T: AsBytes>(hits: &Hits<T>) -> usize {
    match hits {
        Hits::Raw(length, raw) => read_length_encoded_len(*length) + 1 + raw.as_bytes().len(),
        Hits::Single(len, list) => decimal_len(*len) + 1 + lca_list_encoded_len(list),
        Hits::Paired((first_len, first), (second_len, second)) => {
            decimal_len(*first_len)
                + 1
                + decimal_len(*second_len)
                + 1
                + lca_list_encoded_len(first)
                + 5
                + lca_list_encoded_len(second)
        }
        Hits::Quick(length, taxid) => {
            read_length_encoded_len(*length) + 1 + decimal_len(u64::from(*taxid)) + 2
        }
    }
}

#[inline]
fn read_length_encoded_len(length: ReadLength) -> usize {
    match length {
        ReadLength::Single(len) => decimal_len(len),
        ReadLength::Paired(first, second) => decimal_len(first) + 1 + decimal_len(second),
    }
}

fn lca_list_encoded_len(list: &LcaList) -> usize {
    if list.is_empty() && !list.is_translated() {
        return 3;
    }
    let mut len = 0;
    let mut need_space = false;
    for (frame_index, frame) in list.frames().enumerate() {
        if frame_index > 0 {
            if need_space {
                len += 1;
            }
            len += 3;
            need_space = true;
        }
        for &run in frame {
            if need_space {
                len += 1;
            }
            len += lca_encoded_len(run);
            need_space = true;
        }
    }
    len
}

#[inline]
fn lca_encoded_len(run: Lca) -> usize {
    let label_len = match run.mapping() {
        Mapping::Taxon(taxid) => {
            usize::from(run.is_marked_unique()) + decimal_len(u64::from(taxid))
        }
        Mapping::Ambiguous | Mapping::NoHit => 1,
    };
    label_len + 1 + decimal_len(run.kmer_count())
}

#[inline]
fn decimal_len(value: u64) -> usize {
    if value == 0 {
        1
    } else {
        value.ilog10() as usize + 1
    }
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

#[cfg(test)]
mod tests {
    use bytes::BytesMut;

    use super::fields_encoded_len;
    use crate::output::{Hits, KrakenOutputFields, Lca, LcaList, ReadLength, Status, TaxonLabel};
    use crate::{Taxid, TaxonTerm};

    #[test]
    fn fields_encoders_reserve_exact_length_for_typed_and_raw_hits() {
        let ecoli = Taxid::new(562);
        let fields = KrakenOutputFields::new(
            Status::Classified,
            "read1",
            TaxonLabel::with_term(TaxonTerm::new("Escherichia coli").unwrap(), ecoli),
            Hits::Paired(
                (
                    98,
                    LcaList::from_runs([Lca::marked_taxon(ecoli, 13).unwrap()]),
                ),
                (
                    94,
                    LcaList::from_frames([
                        vec![],
                        vec![Lca::ambiguous(4).unwrap(), Lca::no_hit(2).unwrap()],
                    ]),
                ),
            ),
        );
        let expected = b"C\tread1\tEscherichia coli (taxid 562)\t98|94\t*562:13 |:| -:- A:4 0:2\n";
        assert_eq!(fields_encoded_len(&fields), expected.len());

        let mut written = Vec::new();
        fields.write(&mut written).unwrap();
        assert_eq!(written, expected);

        let mut vec_buf = Vec::new();
        fields.encode_into_vec(&mut vec_buf);
        assert_eq!(vec_buf, expected);
        assert_eq!(vec_buf.capacity(), expected.len());

        let raw_fields = KrakenOutputFields::new(
            Status::Classified,
            "read1",
            TaxonLabel::with_term(TaxonTerm::new("Escherichia coli").unwrap(), ecoli),
            Hits::Raw(ReadLength::Paired(98, 94), "*562:13 |:| -:- A:4 0:2"),
        );
        let mut bytes_buf = BytesMut::new();
        raw_fields.encode_into_buf(&mut bytes_buf);
        assert_eq!(&bytes_buf[..], expected);
    }
}
