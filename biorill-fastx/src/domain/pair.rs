use std::error::Error;
use std::fmt;

/// The identifiers of two records expected to form a read pair differ.
#[derive(Debug)]
pub struct FastqPairError {
    /// Identifier of the first read.
    pub read1_id: String,
    /// Identifier of the second read.
    pub read2_id: String,
    /// Optional physical line number for the first read.
    pub read1_pos: Option<usize>,
    /// Optional physical line number for the second read.
    pub read2_pos: Option<usize>,
}

impl fmt::Display for FastqPairError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "FASTQ pairing error: sequence IDs do not match\n  record1 ID"
        )?;
        if let Some(pos) = self.read1_pos {
            write!(f, " (line: {pos})")?;
        }
        write!(f, ": {}\n  record2 ID", self.read1_id)?;
        if let Some(pos) = self.read2_pos {
            write!(f, " (line: {pos})")?;
        }
        write!(f, ": {}", self.read2_id)
    }
}

impl Error for FastqPairError {}

#[cfg(test)]
mod tests {
    use super::FastqPairError;

    #[test]
    fn display_includes_only_available_line_numbers() {
        for (read1_pos, read2_pos, expected) in [
            (Some(3), Some(7), "FASTQ pairing error: sequence IDs do not match\n  record1 ID (line: 3): SEQ1\n  record2 ID (line: 7): SEQ2"),
            (Some(3), None, "FASTQ pairing error: sequence IDs do not match\n  record1 ID (line: 3): SEQ1\n  record2 ID: SEQ2"),
            (None, Some(7), "FASTQ pairing error: sequence IDs do not match\n  record1 ID: SEQ1\n  record2 ID (line: 7): SEQ2"),
            (None, None, "FASTQ pairing error: sequence IDs do not match\n  record1 ID: SEQ1\n  record2 ID: SEQ2"),
        ] {
            let error = FastqPairError {
                read1_id: "SEQ1".into(), read2_id: "SEQ2".into(), read1_pos, read2_pos,
            };
            assert_eq!(error.to_string(), expected);
        }
    }
}
