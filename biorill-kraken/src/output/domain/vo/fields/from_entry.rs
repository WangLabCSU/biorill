use bytes::{Buf, Bytes, BytesMut};
use stringbytes::AsBytes;

use super::KrakenOutputFields;
use crate::output::error::KrakenOutputError;
use crate::output::{Hits, KrakenOutputEntry, ReadLength, Status, TaxonLabel};
use crate::{Taxid, TaxonTerm};

impl<T> KrakenOutputFields<T> {
    /// Consumes an entry, parses its lightweight header columns (`status`, `taxon`, `length`),
    /// and exposes editable fields with the hit list kept unparsed in [`Hits::Raw`].
    ///
    /// Choosing `Vec<u8>` copies `seqid`, any taxon name, and the raw hit list into
    /// independent vectors. With [`Bytes`] or [`BytesMut`], those text payloads reuse
    /// the entry's buffer without copying.
    ///
    /// # Errors
    /// Returns [`KrakenOutputError`] if `status`, `taxon`, or `length` is malformed.
    #[inline]
    pub fn try_from_entry<S>(entry: KrakenOutputEntry<S>) -> Result<Self, KrakenOutputError>
    where
        Self: TryFrom<KrakenOutputEntry<S>, Error = KrakenOutputError>,
    {
        Self::try_from(entry)
    }
}

impl<'a, T: AsBytes> TryFrom<&'a KrakenOutputEntry<T>> for KrakenOutputFields<&'a [u8]> {
    type Error = KrakenOutputError;

    /// Parses the lightweight header columns and borrows `seqid`, any taxon name,
    /// and the raw hit list from the entry without copying.
    #[inline]
    fn try_from(entry: &'a KrakenOutputEntry<T>) -> Result<Self, Self::Error> {
        entry.try_fields()
    }
}

impl<'a> TryFrom<KrakenOutputEntry<&'a [u8]>> for KrakenOutputFields<&'a [u8]> {
    type Error = KrakenOutputError;

    /// Parses the lightweight header columns and borrows `seqid`, any taxon name,
    /// and the raw hit list directly from the input slice.
    #[inline]
    fn try_from(entry: KrakenOutputEntry<&'a [u8]>) -> Result<Self, Self::Error> {
        let (line, layout) = entry.into_parts();
        // SAFETY: `KrakenOutputEntry::from_parsed` guarantees
        // `0 <= status_end < seqid_end < taxon_end < length_end < hitlist_end <= line.len()`,
        // so all five column ranges below are in bounds.
        let slice = |range| unsafe { line.get_unchecked(range) };
        let status = Status::parse(slice(0..layout.status_end))?;
        let taxon = TaxonLabel::parse(slice(layout.seqid_end + 1..layout.taxon_end))?;
        let length = ReadLength::parse(slice(layout.taxon_end + 1..layout.length_end))?;
        let seqid = slice(layout.status_end + 1..layout.seqid_end);
        let hitlist = slice(layout.length_end + 1..layout.hitlist_end);
        Ok(Self::new(status, seqid, taxon, Hits::Raw(length, hitlist)))
    }
}

impl<T: AsBytes> TryFrom<KrakenOutputEntry<T>> for KrakenOutputFields<Vec<u8>> {
    type Error = KrakenOutputError;

    /// Parses the lightweight header columns and copies `seqid`, any taxon name,
    /// and the raw hit list into independent byte vectors.
    #[inline]
    fn try_from(entry: KrakenOutputEntry<T>) -> Result<Self, Self::Error> {
        entry
            .try_fields()
            .map(KrakenOutputFields::into_byte_vec_fields)
    }
}

impl TryFrom<&KrakenOutputEntry<Bytes>> for KrakenOutputFields<Bytes> {
    type Error = KrakenOutputError;

    /// Parses the lightweight header columns and shares `seqid`, any taxon name,
    /// and the raw hit list with the entry without copying their bytes.
    fn try_from(entry: &KrakenOutputEntry<Bytes>) -> Result<Self, Self::Error> {
        let (status, taxid, term_len, length) = parse_header(entry)?;
        let (buf, layout) = entry.as_ref().into_parts();
        let seqid = buf.slice(layout.status_end + 1..layout.seqid_end);
        let taxon = match term_len {
            Some(len) => {
                let start = layout.seqid_end + 1;
                // SAFETY: `parse_header` validated these exact `start..start + len` bytes as a `TaxonTerm`.
                let term = unsafe { TaxonTerm::new_unchecked(buf.slice(start..start + len)) };
                TaxonLabel::with_term(term, taxid)
            }
            None => TaxonLabel::new(taxid),
        };
        let hitlist = buf.slice(layout.length_end + 1..layout.hitlist_end);
        Ok(Self::new(status, seqid, taxon, Hits::Raw(length, hitlist)))
    }
}

impl<T: AsBytes> TryFrom<KrakenOutputEntry<T>> for KrakenOutputFields<Bytes>
where
    KrakenOutputEntry<Bytes>: From<KrakenOutputEntry<T>>,
{
    type Error = KrakenOutputError;

    /// Parses the lightweight header columns and slices `seqid`, any taxon name,
    /// and the raw hit list as shared [`Bytes`] without copying their bytes.
    fn try_from(entry: KrakenOutputEntry<T>) -> Result<Self, Self::Error> {
        let (status, taxid, term_len, length) = parse_header(&entry)?;
        let (mut buf, layout) = KrakenOutputEntry::<Bytes>::from(entry).into_parts();
        buf.truncate(layout.hitlist_end);

        let seqid = buf.slice(layout.status_end + 1..layout.seqid_end);
        let taxon = match term_len {
            Some(len) => {
                let start = layout.seqid_end + 1;
                // SAFETY: `parse_header` validated these exact `start..start + len` bytes as a `TaxonTerm`.
                let term = unsafe { TaxonTerm::new_unchecked(buf.slice(start..start + len)) };
                TaxonLabel::with_term(term, taxid)
            }
            None => TaxonLabel::new(taxid),
        };
        let hitlist_start = layout.length_end + 1;
        // Give the original handle to the final suffix unless it is empty, so an
        // empty hit list never keeps the entry's allocation alive.
        let hitlist = if hitlist_start == layout.hitlist_end {
            Bytes::new()
        } else {
            buf.advance(hitlist_start);
            buf
        };
        Ok(Self::new(status, seqid, taxon, Hits::Raw(length, hitlist)))
    }
}

impl<T: AsBytes> TryFrom<KrakenOutputEntry<T>> for KrakenOutputFields<BytesMut>
where
    KrakenOutputEntry<BytesMut>: From<KrakenOutputEntry<T>>,
{
    type Error = KrakenOutputError;

    /// Parses the lightweight header columns and splits `seqid`, any taxon name,
    /// and the raw hit list into disjoint [`BytesMut`] handles without copying
    /// uniquely owned storage.
    fn try_from(entry: KrakenOutputEntry<T>) -> Result<Self, Self::Error> {
        let (status, taxid, term_len, length) = parse_header(&entry)?;
        let (mut buf, layout) = KrakenOutputEntry::<BytesMut>::from(entry).into_parts();
        // Split from the end so earlier offsets remain valid in the remaining prefix.
        let hitlist = if layout.length_end + 1 == layout.hitlist_end {
            BytesMut::new()
        } else {
            let mut hitlist = buf.split_off(layout.length_end + 1);
            hitlist.truncate(layout.hitlist_end - (layout.length_end + 1));
            hitlist
        };
        // `TaxonLabel::parse` always slices `term` as a prefix starting at byte 0 of
        // the taxon column (`layout.seqid_end + 1`), so `term_len` slices the exact name.
        let taxon = match term_len {
            Some(len) => {
                let mut term = buf.split_off(layout.seqid_end + 1);
                term.truncate(len);
                // SAFETY: `parse_header` validated these exact bytes as a `TaxonTerm`.
                let term = unsafe { TaxonTerm::new_unchecked(term) };
                TaxonLabel::with_term(term, taxid)
            }
            None => TaxonLabel::new(taxid),
        };
        let mut seqid = buf.split_off(layout.status_end + 1);
        seqid.truncate(layout.seqid_end - (layout.status_end + 1));

        Ok(Self::new(status, seqid, taxon, Hits::Raw(length, hitlist)))
    }
}

fn parse_header<T: AsBytes>(
    entry: &KrakenOutputEntry<T>,
) -> Result<(Status, Taxid, Option<usize>, ReadLength), KrakenOutputError> {
    let status = entry.parse_status()?;
    let taxon = entry.parse_taxon()?;
    let length = entry.parse_lengths()?;
    let term_len = taxon.term().map(|term| term.as_bytes().len());
    Ok((status, taxon.taxid(), term_len, length))
}

#[cfg(test)]
mod tests {
    use bytes::{Bytes, BytesMut};

    use super::KrakenOutputFields;
    use crate::output::error::KrakenOutputError;
    use crate::output::{Hits, KrakenOutputEntry, KrakenOutputReader, Lca, ReadLength, Status};
    use crate::Taxid;

    #[test]
    fn try_from_entry_parses_header_and_defers_hit_decoding() {
        let input = b"C\tread\xff\tGroup (A) (taxid 42949672960)\t0|151\t0:0 |:| A:3 -:- 2:8";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let entry = reader.owned_entry().unwrap().unwrap();
        let mut fields = KrakenOutputFields::<&[u8]>::try_from(&entry).unwrap();
        assert_eq!(fields.status, Status::Classified);
        assert_eq!(fields.seqid, b"read\xff");
        assert_eq!(fields.taxon.term().unwrap(), b"Group (A)".as_slice());
        assert_eq!(fields.taxon.taxid(), Taxid::new(42949672960));
        assert_eq!(fields.hits.length(), ReadLength::Paired(0, 151));
        assert_eq!(
            fields.hits.as_raw().copied(),
            Some(b"0:0 |:| A:3 -:- 2:8".as_slice())
        );

        let Hits::Paired((first_len, first), (second_len, second)) = fields.hits.decode().unwrap()
        else {
            panic!("expected one hit list for each mate");
        };
        assert_eq!((*first_len, *second_len), (0, 151));
        assert!(first.is_empty());
        let runs = [
            Lca::ambiguous(3).unwrap(),
            Lca::taxon(Taxid::new(2), 8).unwrap(),
        ];
        assert_eq!(
            second.frames().collect::<Vec<_>>(),
            [&runs[..1], &runs[1..]]
        );
        assert_eq!(
            entry.parse_hits().unwrap(),
            Hits::Paired((0, first.clone()), (151, second.clone()))
        );
    }

    #[test]
    fn bytes_and_bytes_mut_fields_reuse_the_entry_allocation() {
        let input = b"C\tread1\tBacteria (taxid 2)\t98|94\t2:13 |:| 0:2\r\n";
        let entry = KrakenOutputReader::new(input.as_slice())
            .bytes_mut_entry()
            .unwrap()
            .unwrap();
        let ptr = entry.as_ref().into_parts().0.as_ptr();
        let mut fields = KrakenOutputFields::<BytesMut>::try_from(entry).unwrap();
        assert_eq!(fields.seqid.as_ptr(), ptr.wrapping_add(2));
        assert_eq!(
            fields.taxon.term().unwrap().as_bytes().as_ptr(),
            ptr.wrapping_add(8)
        );
        assert_eq!(fields.hits.as_raw().unwrap().as_ptr(), ptr.wrapping_add(33));
        fields.seqid.extend_from_slice(b"/1");
        let mut out = Vec::new();
        fields.write(&mut out).unwrap();
        assert_eq!(
            out,
            b"C\tread1/1\tBacteria (taxid 2)\t98|94\t2:13 |:| 0:2\n"
        );

        let shared_entry: KrakenOutputEntry<Bytes> = KrakenOutputReader::new(input.as_slice())
            .bytes_mut_entry()
            .unwrap()
            .unwrap()
            .into();
        let shared_ptr = shared_entry.as_ref().into_parts().0.as_ptr();
        let shared_fields = KrakenOutputFields::<Bytes>::try_from(&shared_entry).unwrap();
        assert_eq!(shared_fields.seqid.as_ptr(), shared_ptr.wrapping_add(2));
        assert_eq!(
            shared_fields.taxon.term().unwrap().as_bytes().as_ptr(),
            shared_ptr.wrapping_add(8)
        );
        assert_eq!(
            shared_fields.hits.as_raw().unwrap().as_ptr(),
            shared_ptr.wrapping_add(33)
        );

        let moved_fields = KrakenOutputFields::<Bytes>::try_from(shared_entry).unwrap();
        assert_eq!(moved_fields.seqid.as_ptr(), shared_ptr.wrapping_add(2));
        assert_eq!(
            moved_fields.taxon.term().unwrap().as_bytes().as_ptr(),
            shared_ptr.wrapping_add(8)
        );
        assert_eq!(
            moved_fields.hits.as_raw().unwrap().as_ptr(),
            shared_ptr.wrapping_add(33)
        );
    }

    #[test]
    fn owned_fields_outlive_a_borrowed_entry_and_reject_invalid_headers() {
        let mut fields = {
            let mut reader = KrakenOutputReader::new(b"U\tread\xff\t0\t42\t0:Q\n".as_slice());
            let entry = reader.borrowed_entry().unwrap().unwrap();
            KrakenOutputFields::<Vec<u8>>::try_from_entry(entry).unwrap()
        };
        assert_eq!(fields.seqid, b"read\xff");
        assert_eq!(fields.taxon.taxid(), Taxid::UNCLASSIFIED);
        assert_eq!(fields.hits.length(), ReadLength::Single(42));
        assert_eq!(
            fields.hits.decode().unwrap(),
            &mut Hits::Quick(ReadLength::Single(42), Taxid::UNCLASSIFIED)
        );

        let bad_entry = KrakenOutputReader::new(b"X\tr1\t0\t42\t0:Q\n".as_slice())
            .owned_entry()
            .unwrap()
            .unwrap();
        assert_eq!(
            KrakenOutputFields::<Vec<u8>>::try_from_entry(bad_entry),
            Err(KrakenOutputError::InvalidStatus)
        );
    }
}
