use super::vo::hits::parse_quick_taxid;
use crate::output::error::{FormatError, KrakenOutputError};
use crate::output::{RawHits, ReadLength, Status, TaxonLabel};
use crate::Taxid;

#[inline]
pub(crate) fn check_trailing_cr(field: &'static str, bytes: &[u8]) -> Result<(), FormatError> {
    if bytes.last() == Some(&b'\r') {
        return Err(FormatError::TrailingCarriageReturn {
            field,
            index: bytes.len() - 1,
        });
    }
    Ok(())
}

#[inline]
pub(crate) fn check_entry_content(
    status: &[u8],
    taxon: &[u8],
    length: &[u8],
    hitlist: &[u8],
) -> Result<(), KrakenOutputError> {
    let status = Status::parse(status)?;
    let taxon = TaxonLabel::parse(taxon)?;
    let length = ReadLength::parse(length)?;
    let hits = RawHits::split(length, hitlist)?;
    hits.check()?;
    check_consistency(status, taxon.taxid(), hits.quick_taxid())
}

#[inline]
pub(crate) fn check_entry_consistency(
    status: &[u8],
    taxon: &[u8],
    hitlist: &[u8],
) -> Result<(), KrakenOutputError> {
    let status = Status::parse(status)?;
    let taxon = TaxonLabel::parse(taxon)?;
    check_consistency(status, taxon.taxid(), parse_quick_taxid(hitlist))
}

#[inline]
pub(crate) fn check_consistency(
    status: Status,
    taxon_taxid: Taxid,
    quick_taxid: Option<Taxid>,
) -> Result<(), KrakenOutputError> {
    let valid_status = match status {
        Status::Classified => !taxon_taxid.is_unclassified(),
        Status::Unclassified => taxon_taxid.is_unclassified(),
    };
    if !valid_status {
        return Err(KrakenOutputError::StatusTaxidMismatch {
            status,
            taxid: taxon_taxid,
        });
    }
    if let Some(quick_taxid) = quick_taxid {
        if quick_taxid != taxon_taxid {
            return Err(KrakenOutputError::QuickTaxidMismatch {
                taxon_taxid,
                quick_taxid,
            });
        }
    }
    Ok(())
}
