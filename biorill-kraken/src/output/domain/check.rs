use memchr::memchr2;

use crate::output::error::{FormatError, KrakenOutputError};
use crate::output::Status;
use crate::Taxid;

#[inline]
pub(crate) fn check_column(field: &'static str, bytes: &[u8]) -> Result<(), FormatError> {
    // Reject embedded tabs or line feeds, which would break the 5-column TSV framing.
    if let Some(index) = memchr2(b'\t', b'\n', bytes) {
        // SAFETY: `memchr2` found '\t' or '\n' at `index < bytes.len()`.
        let byte = unsafe { *bytes.get_unchecked(index) };
        return Err(if byte == b'\t' {
            FormatError::UnexpectedTab { field, index }
        } else {
            FormatError::UnexpectedLineFeed { field, index }
        });
    }
    Ok(())
}

#[inline]
pub(crate) fn check_last_column(field: &'static str, bytes: &[u8]) -> Result<(), FormatError> {
    check_column(field, bytes)?;
    check_trailing_cr(field, bytes)
}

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
