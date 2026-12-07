use std::ops::{Deref, Range};
use std::str;

use stringbytes::{FromUtf8Error, StringBytes, Utf8Error};

use super::read_hits::parse_hits;
use super::{KrakenOutputFields, ReadHits, SequenceEnds, Status};
use crate::error::HitListError;

/// A classification for one sequence or read pair in standard Kraken output.
///
/// The sequence ID, optional scientific name, and hit list can be borrowed as bytes.
/// Paired hit lists expose each mate separately when Kraken supplies both.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct KrakenOutputRecord<T> {
    line: T,
    layout: RecordLayout,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct RecordLayout {
    pub status: Status,
    pub seqid_end: usize,
    pub taxid: Range<usize>,
    pub read_length: SequenceEnds<u64>,
    pub term: Option<Range<usize>>,
    pub hits: Range<usize>,
}

impl<'a> KrakenOutputRecord<&'a [u8]> {
    /// Splits the hit list by mate and borrows the fields from the original input buffer.
    /// Returns an error if the mate separators disagree with the read lengths.
    #[inline]
    pub fn into_fields(self) -> Result<KrakenOutputFields<&'a [u8]>, HitListError> {
        self.layout.fields(self.line)
    }
}

impl<T> KrakenOutputRecord<T> {
    /// Borrows the record's storage.
    #[inline]
    pub fn as_ref(&self) -> KrakenOutputRecord<&T> {
        KrakenOutputRecord {
            line: &self.line,
            layout: self.layout.clone(),
        }
    }

    /// Takes the complete input line, including its original line ending if present.
    #[inline]
    pub fn into_inner(self) -> T {
        self.line
    }
}

impl<T: StringBytes> KrakenOutputRecord<T> {
    /// Assembles a record from a validated input line and its layout.
    ///
    /// # Safety
    /// The layout must refer to this line. Its taxid range must select only
    /// ASCII digits; the remaining ranges must identify the parsed columns.
    #[inline]
    pub(crate) unsafe fn from_parsed(line: T, layout: RecordLayout) -> Self {
        Self { line, layout }
    }

    /// Borrows the storage through [`Deref`], for example from `String` to `&str`.
    #[inline]
    pub fn as_deref(&self) -> KrakenOutputRecord<&T::Target>
    where
        T: Deref,
    {
        KrakenOutputRecord {
            line: self.line.deref(),
            layout: self.layout.clone(),
        }
    }

    /// Borrows the fields and splits the hit list by mate. Returns an error if
    /// the mate separators disagree with the read lengths.
    #[inline]
    pub fn fields(&self) -> Result<KrakenOutputFields<&[u8]>, HitListError> {
        self.layout.fields(self.line.as_bytes())
    }

    /// The classification code for this read or pair.
    #[inline]
    pub fn status(&self) -> &Status {
        &self.layout.status
    }

    /// Returns whether Kraken classified this read or read pair.
    #[inline]
    pub fn is_classified(&self) -> bool {
        self.status() == &Status::Classified
    }

    /// Borrows the sequence ID exactly as Kraken wrote it.
    #[inline]
    pub fn seqid(&self) -> &[u8] {
        // SAFETY: the ID starts after the code and first tab and ends at the second tab.
        unsafe { self.line.as_bytes().get_unchecked(2..self.layout.seqid_end) }
    }

    /// Borrows the decimal taxonomy ID. Unclassified reads have ID `"0"`.
    #[inline]
    pub fn taxid(&self) -> &str {
        // SAFETY: the parser validated this range within the taxon column as ASCII digits.
        unsafe {
            str::from_utf8_unchecked(
                self.line
                    .as_bytes()
                    .get_unchecked(self.layout.taxid.clone()),
            )
        }
    }

    /// Borrows the name from `--use-names` output, or returns `None` for a numeric taxon column.
    #[inline]
    pub fn term(&self) -> Option<&[u8]> {
        self.layout.term.as_ref().map(|range| {
            // SAFETY: the parser bounded the name within this record's taxon column.
            unsafe { self.line.as_bytes().get_unchecked(range.clone()) }
        })
    }

    /// Returns the length of the read or the lengths of both mates.
    #[inline]
    pub fn read_length(&self) -> &SequenceEnds<u64> {
        &self.layout.read_length
    }

    /// Borrows the fifth column as written, including any mate and frame separators.
    #[inline]
    pub fn hitlist(&self) -> &[u8] {
        // SAFETY: the parser saved the range from the fourth tab to the end of the line content.
        unsafe { self.line.as_bytes().get_unchecked(self.layout.hits.clone()) }
    }

    /// Scans the hit list for mate separators and pairs each read length with its hits.
    /// Quick-mode reads retain their lengths and have no hit list. A `0:0` column
    /// returns each read's length with an empty [`LcaList::lcas`](crate::LcaList::lcas) iterator.
    /// Invalid mate boundaries return an error.
    pub fn parse_hits(&self) -> Result<SequenceEnds<ReadHits<&[u8]>>, HitListError> {
        parse_hits(self.read_length(), self.taxid(), self.hitlist())
    }

    /// Borrows the complete line as bytes without copying.
    #[inline]
    pub fn as_byte_slice_record(&self) -> KrakenOutputRecord<&[u8]> {
        KrakenOutputRecord {
            line: self.line.as_bytes(),
            layout: self.layout.clone(),
        }
    }

    /// Takes the complete line as a byte vector, reusing storage where possible.
    /// Borrowed bytes are copied. See [`StringBytes::into_bytes`].
    #[inline]
    pub fn into_byte_vec_record(self) -> KrakenOutputRecord<Vec<u8>> {
        KrakenOutputRecord {
            line: self.line.into_bytes(),
            layout: self.layout,
        }
    }

    /// Takes the complete line as a boxed byte slice. Excess capacity may be released.
    #[inline]
    pub fn into_boxed_slice_record(self) -> KrakenOutputRecord<Box<[u8]>> {
        KrakenOutputRecord {
            line: self.line.into_bytes().into_boxed_slice(),
            layout: self.layout,
        }
    }

    /// Borrows the complete line as text. Returns the first UTF-8 error in the line.
    #[inline]
    pub fn try_str_record(&self) -> Result<KrakenOutputRecord<&str>, Utf8Error> {
        Ok(KrakenOutputRecord {
            line: self.line.try_borrow_str()?,
            layout: self.layout.clone(),
        })
    }

    /// Takes the complete line as a string, reusing storage where possible.
    /// On invalid UTF-8 the error retains the original buffer.
    #[inline]
    pub fn try_into_string_record(self) -> Result<KrakenOutputRecord<String>, FromUtf8Error<T>> {
        Ok(KrakenOutputRecord {
            line: self.line.try_into_string()?,
            layout: self.layout,
        })
    }
}

impl RecordLayout {
    #[inline]
    fn fields<'a>(&self, line: &'a [u8]) -> Result<KrakenOutputFields<&'a [u8]>, HitListError> {
        // SAFETY: the parser located each range within this line and verified the
        // one-byte status, first tab, and ASCII taxonomy ID.
        unsafe {
            let taxid = line.get_unchecked(self.taxid.clone());
            let read_hits = parse_hits(
                &self.read_length,
                str::from_utf8_unchecked(taxid),
                line.get_unchecked(self.hits.clone()),
            )?;
            Ok(KrakenOutputFields::new(
                self.status.clone(),
                line.get_unchecked(2..self.seqid_end),
                taxid,
                self.term
                    .as_ref()
                    .map(|range| line.get_unchecked(range.clone())),
                read_hits,
            ))
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::KrakenOutputReader;
    use crate::{SequenceEnds, Status};

    #[test]
    fn owned_text_record_reuses_the_buffer_and_preserves_the_original_line() {
        let input = b"C\tr\tGroup (taxid 2)\t001|2\t2:Q\r\n";
        let record = KrakenOutputReader::new(input.as_slice())
            .owned_record()
            .unwrap()
            .unwrap();
        let ptr = record.as_byte_slice_record().into_inner().as_ptr();
        let record = record.try_into_string_record().unwrap();
        assert_eq!(record.as_deref().into_inner().as_ptr(), ptr);
        assert_eq!(record.try_str_record().unwrap().taxid(), "2");
        assert_eq!(
            record.fields().unwrap().read_length(),
            SequenceEnds::Paired(1, 2)
        );
        assert_eq!(record.into_byte_vec_record().into_inner(), input);
    }

    #[test]
    fn named_pair_preserves_the_id_name_and_hit_list() {
        let input = b"C\tread\xff\tGroup (A) (taxid 42949672960)\t0|151\t0:0 |:| A:3 -:- 2:8";
        let mut reader = KrakenOutputReader::new(input.as_slice());
        let record = reader.borrowed_record().unwrap().unwrap();
        assert_eq!(record.status(), &Status::Classified);
        assert_eq!(record.seqid(), b"read\xff");
        assert_eq!(record.term(), Some(b"Group (A)".as_slice()));
        assert_eq!(record.taxid(), "42949672960");
        assert_eq!(record.read_length(), &SequenceEnds::Paired(0, 151));
        let hits = b"0:0 |:| A:3 -:- 2:8";
        assert_eq!(record.hitlist(), hits);
        let fields = record.fields().unwrap();
        let SequenceEnds::Paired(Some(first), Some(second)) = fields.read_hits() else {
            panic!("expected a hit list for each mate");
        };
        assert_eq!(first.as_bytes(), b"0:0");
        assert_eq!(second.as_bytes(), b"A:3 -:- 2:8");
        assert_eq!(first.as_bytes().as_ptr(), record.hitlist().as_ptr());
        assert_eq!(second.as_bytes().as_ptr(), record.hitlist()[8..].as_ptr());
        assert_eq!(fields.taxid(), record.taxid());
        assert_eq!(fields.term(), record.term());
        assert_eq!(fields.status(), record.status());
        assert_eq!(fields.read_length(), SequenceEnds::Paired(0, 151));
    }

    #[test]
    fn empty_columns_borrow_empty_slices_at_their_delimiters() {
        let mut reader = KrakenOutputReader::new(b"C\t\t(taxid 2)\t0\t\n".as_slice());
        let record = reader.borrowed_record().unwrap().unwrap();
        let fields = record.fields().unwrap();
        assert_eq!(record.seqid(), b"");
        assert_eq!(fields.seqid(), b"");
        assert_eq!(record.term(), Some(b"".as_slice()));
        assert_eq!(record.taxid(), "2");
        assert_eq!(record.hitlist(), b"");
        assert_eq!(
            fields.read_hits(),
            SequenceEnds::Single(Some(crate::LcaList::new(b"")))
        );
    }

    #[test]
    fn numeric_unclassified_record_preserves_quick_mode_output() {
        let mut reader = KrakenOutputReader::new(b"U\tr\t0\t72\t0:Q".as_slice());
        let record = reader.borrowed_record().unwrap().unwrap();
        assert!(!record.is_classified());
        assert_eq!(record.taxid(), "0");
        assert_eq!(record.term(), None);
        assert_eq!(record.read_length(), &SequenceEnds::Single(72));
        assert_eq!(record.hitlist(), b"0:Q");
    }
}
