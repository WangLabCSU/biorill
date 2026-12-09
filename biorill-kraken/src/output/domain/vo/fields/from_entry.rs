use bytes::{Buf, Bytes, BytesMut};
use stringbytes::AsBytes;

use super::KrakenOutputFields;
use crate::output::KrakenOutputEntry;

impl<T> KrakenOutputFields<T> {
    /// Consumes an entry and exposes its five columns as editable fields without parsing them.
    /// Choosing `Vec<u8>` copies each column into its own vector.
    /// With [`Bytes`] or [`BytesMut`], the columns reuse the entry's buffer without copying.
    #[inline]
    pub fn from_entry<S>(entry: KrakenOutputEntry<S>) -> Self
    where
        Self: From<KrakenOutputEntry<S>>,
    {
        Self::from(entry)
    }
}

impl<'a, T: AsBytes> From<&'a KrakenOutputEntry<T>> for KrakenOutputFields<&'a [u8]> {
    #[inline]
    fn from(entry: &'a KrakenOutputEntry<T>) -> Self {
        entry.fields()
    }
}

impl<'a> From<KrakenOutputEntry<&'a [u8]>> for KrakenOutputFields<&'a [u8]> {
    /// Borrows all five columns from the original input slice without parsing them.
    #[inline]
    fn from(entry: KrakenOutputEntry<&'a [u8]>) -> Self {
        let (line, layout) = entry.into_parts();
        // SAFETY: `KrakenOutputEntry::from_parsed` guarantees
        // `0 <= status_end < seqid_end < taxon_end < length_end < hitlist_end <= line.len()`,
        // so all five column ranges below are in bounds.
        let slice = |range| unsafe { line.get_unchecked(range) };
        Self::new(
            slice(0..layout.status_end),
            slice(layout.status_end + 1..layout.seqid_end),
            slice(layout.seqid_end + 1..layout.taxon_end),
            slice(layout.taxon_end + 1..layout.length_end),
            slice(layout.length_end + 1..layout.hitlist_end),
        )
    }
}

impl<T: AsBytes> From<KrakenOutputEntry<T>> for KrakenOutputFields<Vec<u8>> {
    /// Copies all five columns into independent byte vectors without parsing them.
    #[inline]
    fn from(entry: KrakenOutputEntry<T>) -> Self {
        entry.fields().into_byte_vec_fields()
    }
}

impl From<&KrakenOutputEntry<Bytes>> for KrakenOutputFields<Bytes> {
    /// Shares the five columns with the entry without copying their bytes.
    fn from(entry: &KrakenOutputEntry<Bytes>) -> Self {
        let (buf, layout) = entry.as_ref().into_parts();
        Self::new(
            buf.slice(0..layout.status_end),
            buf.slice(layout.status_end + 1..layout.seqid_end),
            buf.slice(layout.seqid_end + 1..layout.taxon_end),
            buf.slice(layout.taxon_end + 1..layout.length_end),
            buf.slice(layout.length_end + 1..layout.hitlist_end),
        )
    }
}

impl<T> From<KrakenOutputEntry<T>> for KrakenOutputFields<Bytes>
where
    KrakenOutputEntry<Bytes>: From<KrakenOutputEntry<T>>,
{
    /// Converts the entry into shared [`Bytes`] columns without copying their bytes.
    fn from(entry: KrakenOutputEntry<T>) -> Self {
        let (mut buf, layout) = KrakenOutputEntry::<Bytes>::from(entry).into_parts();
        buf.truncate(layout.hitlist_end);

        let status = buf.slice(0..layout.status_end);
        let seqid = buf.slice(layout.status_end + 1..layout.seqid_end);
        let taxon = buf.slice(layout.seqid_end + 1..layout.taxon_end);
        let length = buf.slice(layout.taxon_end + 1..layout.length_end);
        let hitlist_start = layout.length_end + 1;
        // Give the original handle to the final suffix unless it is empty, so an
        // empty hit list never keeps the entry's allocation alive.
        let hitlist = if hitlist_start == layout.hitlist_end {
            Bytes::new()
        } else {
            buf.advance(hitlist_start);
            buf
        };
        Self::new(status, seqid, taxon, length, hitlist)
    }
}

impl<T> From<KrakenOutputEntry<T>> for KrakenOutputFields<BytesMut>
where
    KrakenOutputEntry<BytesMut>: From<KrakenOutputEntry<T>>,
{
    /// Converts the entry into five disjoint [`BytesMut`] columns without copying uniquely owned storage.
    fn from(entry: KrakenOutputEntry<T>) -> Self {
        let (mut buf, layout) = KrakenOutputEntry::<BytesMut>::from(entry).into_parts();
        // Split from the end so earlier offsets remain valid in the remaining prefix.
        let mut hitlist = buf.split_off(layout.length_end + 1);
        hitlist.truncate(layout.hitlist_end - (layout.length_end + 1));
        let mut length = buf.split_off(layout.taxon_end + 1);
        length.truncate(layout.length_end - (layout.taxon_end + 1));
        let mut taxon = buf.split_off(layout.seqid_end + 1);
        taxon.truncate(layout.taxon_end - (layout.seqid_end + 1));
        let mut seqid = buf.split_off(layout.status_end + 1);
        seqid.truncate(layout.seqid_end - (layout.status_end + 1));
        buf.truncate(layout.status_end);

        Self::new(buf, seqid, taxon, length, hitlist)
    }
}

#[cfg(test)]
mod tests {
    use bytes::{Bytes, BytesMut};

    use super::KrakenOutputFields;
    use crate::output::{FragmentHits, KrakenOutputEntry, KrakenOutputReader, Lca, Status};
    use crate::Taxid;

    #[test]
    fn paired_hits_are_decoded_with_their_frame_boundaries() {
        let input = b"C\tread\xff\tGroup (A) (taxid 42949672960)\t0|151\t0:0 |:| A:3 -:- 2:8";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let entry = reader.owned_entry().unwrap().unwrap();
        let fields = KrakenOutputFields::<&[u8]>::from(&entry);
        assert_eq!(fields.parse_status().unwrap(), Status::Classified);
        assert_eq!(fields.seqid, b"read\xff");
        let taxon = fields.parse_taxon().unwrap();
        assert_eq!(taxon.term(), Some(b"Group (A)".as_slice()));
        assert_eq!(taxon.taxid(), Taxid::new(42949672960));

        let hits = fields.parse_hits().unwrap();
        assert_eq!(entry.parse_hits().unwrap(), hits);
        let FragmentHits::Paired(first, second) = hits else {
            panic!("expected one hit list for each mate");
        };
        assert_eq!((first.length(), second.length()), (0, 151));
        assert!(first.hitlist().is_empty());
        let runs = [
            Lca::ambiguous(3).unwrap(),
            Lca::taxon(Taxid::new(2), 8).unwrap(),
        ];
        assert_eq!(
            second.hitlist().frames().collect::<Vec<_>>(),
            [&runs[..1], &runs[1..]]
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
        let mut fields = KrakenOutputFields::<BytesMut>::from(entry);
        assert_eq!(fields.seqid.as_ptr(), ptr.wrapping_add(2));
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
        let shared_fields = KrakenOutputFields::<Bytes>::from(shared_entry);
        assert_eq!(shared_fields.seqid.as_ptr(), shared_ptr.wrapping_add(2));
    }

    #[test]
    fn owned_fields_outlive_a_borrowed_entry() {
        let fields = {
            let mut reader = KrakenOutputReader::new(b"U\tread\xff\t0\t42\t0:Q\n".as_slice());
            let entry = reader.borrowed_entry().unwrap().unwrap();
            KrakenOutputFields::<Vec<u8>>::from_entry(entry)
        };
        assert_eq!(fields.seqid, b"read\xff");
        assert_eq!(fields.parse_taxon().unwrap().taxid(), Taxid::UNCLASSIFIED);
        assert_eq!(
            fields.parse_hits().unwrap(),
            FragmentHits::quick_single(42, Taxid::UNCLASSIFIED)
        );
    }
}
