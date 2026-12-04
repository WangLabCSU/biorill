use std::io::{self, Write};

use memchr::memchr;

mod field;
pub(super) mod parser;
mod record;
mod sequence;

pub use self::field::{FastaField, FastaParts};
pub use self::record::FastaRecord;
pub use self::sequence::FastaSequence;

fn write_lines(writer: &mut impl Write, contents: &[u8]) -> io::Result<()> {
    if memchr(b'\r', contents).is_none() {
        writer.write_all(contents)?;
        if !contents.ends_with(b"\n") {
            writer.write_all(b"\n")?;
        }
        return Ok(());
    }
    for line in lines(contents) {
        write_line(writer, line)?;
    }
    Ok(())
}

fn lines(mut contents: &[u8]) -> impl Iterator<Item = &[u8]> {
    std::iter::from_fn(move || {
        if contents.is_empty() {
            return None;
        }
        let end = memchr(b'\n', contents).map_or(contents.len(), |i| i + 1);
        let (line, rest) = contents.split_at(end);
        contents = rest;
        Some(line_contents(line))
    })
}

fn line_contents(line: &[u8]) -> &[u8] {
    match line.strip_suffix(b"\n") {
        Some(line) => line.strip_suffix(b"\r").unwrap_or(line),
        None => line,
    }
}

fn write_line(writer: &mut impl Write, contents: &[u8]) -> io::Result<()> {
    writer.write_all(contents)?;
    writer.write_all(line_ending(contents))
}

fn line_ending(contents: &[u8]) -> &'static [u8] {
    // A literal trailing CR needs its own CRLF terminator to survive parsing.
    if contents.ends_with(b"\r") {
        b"\r\n"
    } else {
        b"\n"
    }
}
