use memchr::memchr2;

mod error;
pub(crate) mod record;

pub use self::error::ParseError;

// EOF diagnostics retain their existing layout: ID + description with only
// a header, both lines with a sequence, and description/sequence/separator
// with a separator. Callers pass the complete available line bytes.
#[cold]
fn unexpected_eof_header(header: &[u8], line: usize) -> ParseError {
    let (id, description) = header_fields(header);
    ParseError::UnexpectedEof {
        line,
        record: format!(
            "{}{}",
            String::from_utf8_lossy(id),
            String::from_utf8_lossy(description),
        ),
    }
}

#[cold]
fn unexpected_eof_sequence(header: &[u8], sequence: &[u8], line: usize) -> ParseError {
    ParseError::UnexpectedEof {
        line,
        record: display_sequence(header, sequence),
    }
}

#[cold]
fn unexpected_eof_separator(
    header: &[u8],
    sequence: &[u8],
    separator: &[u8],
    line: usize,
) -> ParseError {
    let (_, description) = header_fields(header);
    ParseError::UnexpectedEof {
        line,
        record: display_separator(description, sequence, separator),
    }
}

fn header_fields(header: &[u8]) -> (&[u8], &[u8]) {
    let end = memchr2(b' ', b'\t', header).unwrap_or(header.len());
    let description = if end < header.len() {
        // SAFETY: end is a delimiter inside header, so end + 1 is at most
        // header.len(); a trailing delimiter yields a valid empty slice.
        unsafe { header.get_unchecked(end + 1..) }
    } else {
        &[]
    };
    // SAFETY: callers validate '@' before reporting an incomplete record.
    // Neither delimiter can be at index zero, and end is at most header.len().
    (unsafe { header.get_unchecked(1..end) }, description)
}

// Format the complete lines available at each error stage. The record parser
// assembles any split line before calling these helpers.
#[cold]
fn display_header(header: &[u8]) -> String {
    String::from_utf8_lossy(header).into_owned()
}

#[cold]
fn display_sequence(header: &[u8], sequence: &[u8]) -> String {
    format!(
        "{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(sequence),
    )
}

#[cold]
fn display_separator(header: &[u8], sequence: &[u8], separator: &[u8]) -> String {
    format!(
        "{}\n{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(sequence),
        String::from_utf8_lossy(separator),
    )
}

#[cold]
fn display_quality(header: &[u8], sequence: &[u8], separator: &[u8], quality: &[u8]) -> String {
    format!(
        "{}\n{}\n{}\n{}",
        String::from_utf8_lossy(header),
        String::from_utf8_lossy(sequence),
        String::from_utf8_lossy(separator),
        String::from_utf8_lossy(quality),
    )
}
