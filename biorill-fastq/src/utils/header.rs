use memchr::memchr;

// Split a FASTQ header at its first ASCII space into `(seqid, description)`.
// Extra spaces after the first stay at the start of `description`; tabs and
// other whitespace are not delimiters and stay inside `seqid`.
#[inline(always)]
pub(crate) fn components(header: &[u8]) -> (&[u8], &[u8]) {
    match memchr(b' ', header) {
        // SAFETY: `memchr` found `b' '` at `pos < header.len()`, so `..pos` and
        // `pos + 1..` (with `pos + 1 <= header.len()`) are both in bounds.
        Some(pos) => unsafe { (header.get_unchecked(..pos), header.get_unchecked(pos + 1..)) },
        None => (header, &[]),
    }
}

#[cfg(test)]
mod tests {
    use super::components;

    #[test]
    fn only_the_first_ascii_space_separates_the_sequence_id_and_description() {
        for (title, seqid, description) in [
            ("读  样本", "读", " 样本"),
            ("r\tnote", "r\tnote", ""),
            (" note", "", "note"),
            ("r ", "r", ""),
            ("", "", ""),
        ] {
            assert_eq!(
                components(title.as_bytes()),
                (seqid.as_bytes(), description.as_bytes())
            );
        }
    }
}
