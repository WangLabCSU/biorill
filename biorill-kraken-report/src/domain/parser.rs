use std::fmt;
use std::num::{ParseFloatError, ParseIntError};
use std::str::{self, Utf8Error};

use leftover::LeftoverView;
use memchr::{memchr, memchr_iter};

use super::vo::{
    KrakenReportEntry, Taxid, TaxidParseError, Taxon, TaxonLevel, TaxonLevelParseError,
};

/// A path through consecutive levels of the taxonomic hierarchy.
struct LineagePath {
    // The endpoint's report depth; None exactly when the path is empty.
    depth: Option<usize>,
    // Taxa from the first known ancestor through the endpoint, at consecutive depths.
    lineage: Vec<Taxon>,
}

impl LineagePath {
    /// Start an empty taxonomic path.
    #[cfg(test)]
    fn new() -> Self {
        Self::with_capacity(0)
    }

    fn with_capacity(capacity: usize) -> Self {
        Self {
            depth: None,
            lineage: Vec::with_capacity(capacity),
        }
    }

    /// Taxa from the first known ancestor through the current endpoint.
    fn lineage(&self) -> &Vec<Taxon> {
        &self.lineage
    }

    /// Shorten the path to end at the taxon at the requested hierarchy depth.
    ///
    /// # Errors
    /// Returns an error if the requested depth is not on the path, leaving it unchanged.
    fn ascend(&mut self, target_depth: usize) -> Result<(), LineagePathError> {
        // Validate before updating either field so a rejected ascent preserves the path.
        // A path may start below the root, so report depths are not vector indices.
        // The depth difference counts the taxa to remove after the target ancestor.
        let steps_back = self
            .depth
            .and_then(|depth| depth.checked_sub(target_depth))
            // Retain the target taxon; removing every taxon would accept an unknown ancestor.
            .filter(|steps| *steps < self.lineage.len())
            .ok_or(LineagePathError::UnknownDepth {
                depth: target_depth,
            })?;
        self.lineage.truncate(self.lineage.len() - steps_back);
        self.depth = Some(target_depth);
        Ok(())
    }

    /// Extend the path to a direct child of its current endpoint.
    /// An empty path can start with a taxon at any hierarchy depth.
    ///
    /// # Errors
    /// Returns an error if the new depth is not immediately below the endpoint,
    /// leaving the path unchanged.
    fn descend(&mut self, taxon: Taxon, hierarchy_depth: usize) -> Result<(), LineagePathError> {
        // Validate the new taxon's parent before changing lineage or depth,
        // so an invalid descent leaves the existing path unchanged.
        // A taxon at hierarchy depth 0 is allowed only when the path is empty
        // (self.depth is None); it cannot be a child of an existing endpoint.
        if let Some(current_depth) = self.depth {
            // Compare parent depths to reject another top-level taxon without
            // adding to current_depth, which could overflow at usize::MAX.
            if hierarchy_depth.checked_sub(1) != Some(current_depth) {
                return Err(LineagePathError::InvalidDescent {
                    current_depth,
                    target_depth: hierarchy_depth,
                });
            }
        }
        self.lineage.push(taxon);
        self.depth = Some(hierarchy_depth);
        Ok(())
    }
}

/// A taxonomic lineage path could not be traversed.
#[derive(Debug, thiserror::Error)]
enum LineagePathError {
    /// The requested ancestor is not on the path.
    #[error("No taxon at hierarchy depth {depth} in the current lineage")]
    UnknownDepth { depth: usize },

    /// The new taxon is not an immediate child of the path's endpoint.
    #[error("Cannot descend from hierarchy depth {current_depth} to {target_depth}; expected an immediate child")]
    InvalidDescent {
        current_depth: usize,
        target_depth: usize,
    },
}

pub(crate) enum ParsingStep {
    // A complete, validated row, including one reporting unclassified reads.
    Entry(KrakenReportEntry),
    // The current line spans buffers. Its prefix is saved for the next call.
    Continue,
    // No more input and no final line left to parse.
    Eof,
}

pub(crate) struct KrakenReportParser {
    path: LineagePath,
    // Number of complete physical lines, including skipped or malformed rows.
    offset: usize,
}

impl KrakenReportParser {
    pub(crate) fn new() -> Self {
        Self {
            path: LineagePath::with_capacity(10),
            offset: 0,
        }
    }

    #[inline]
    pub(crate) fn offset(&self) -> usize {
        self.offset
    }

    pub(crate) fn parse(&mut self, view: LeftoverView<'_>) -> Result<ParsingStep, ParseError> {
        let buf = view.buffer();
        let line = if let Some(lf) = memchr(b'\n', buf) {
            // lf is relative to the new chunk. Inspecting the combined view also
            // finds a CR at the end of the previous chunk when lf is zero.
            let end = view.leftover().len() + lf;
            // SAFETY: end is the position of LF in the view. Its predecessor exists when end > 0.
            let end = if end > 0 && unsafe { view.get_unchecked(end - 1) } == b'\r' {
                end - 1
            } else {
                end
            };
            // take_view counts new bytes only. Consume through LF, then parse just the contents.
            let bytes = view.take_view(lf + 1);
            // SAFETY: bytes contains the complete line through LF, and end is at or before LF.
            unsafe { bytes.get_unchecked(..end) }
        } else if buf.is_empty() {
            if view.leftover().is_empty() {
                return Ok(ParsingStep::Eof);
            }
            // Take the unterminated final line once. A trailing CR without LF is data.
            view.take_view(0)
        } else {
            // Preserve the prefix across refills and I/O errors. Only new bytes need scanning.
            view.accumulate();
            return Ok(ParsingStep::Continue);
        };
        // Count each physical line once, including an unterminated final line.
        // Advance before parsing so a field error carries this line's number.
        self.offset += 1;
        self.parse_entry(line).map(ParsingStep::Entry)
    }

    fn parse_entry(&mut self, line: &[u8]) -> Result<KrakenReportEntry, ParseError> {
        // Blank lines carry no hierarchy information and must not alter the path.
        if line.iter().all(|byte| byte.is_ascii_whitespace()) {
            return Err(ParseError::EmptyLine);
        }

        // Tabs end columns. The line length ends the last column, which can be
        // empty after a trailing tab. Spaces in the name carry its hierarchy depth.
        let mut start = 0;
        let mut columns = memchr_iter(b'\t', line)
            .chain(std::iter::once(line.len()))
            .map(|end| {
                // SAFETY: start is zero or follows the previous tab. end is the next tab or line.len().
                let field = unsafe { line.get_unchecked(start..end) };
                start = end + 1;
                field
            });
        let mut slots = [b"".as_slice(); 8];
        let mut count = 0;
        for slot in &mut slots {
            let Some(column) = columns.next() else { break };
            *slot = column;
            count += 1;
        }
        if columns.next().is_some() {
            // The ninth column has already been taken. Count the rest so the
            // error reports the full width, including any trailing empty columns.
            return Err(EntryFailure::InvalidFieldCount {
                actual: count + 1 + columns.count(),
            }
            .into());
        }
        // SAFETY: count advances once per filled slot and cannot exceed slots.len().
        let fields = unsafe { slots.get_unchecked(..count) };

        // https://github.com/DerrickWood/kraken2/blob/master/docs/MANUAL.markdown
        // 1. Percentage of fragments covered by the clade rooted at this taxon
        // 2. Number of fragments covered by the clade rooted at this taxon
        // 3. Number of fragments assigned directly to this taxon
        // * 4. Number of minimizers in read data associated with this taxon (new)
        // * 5. An estimate of the number of distinct minimizers in read data
        //    associated with this taxon (new)
        // 6. A taxonomic level starts with a major rank abbreviation:
        //    (U)nclassified, (R)oot, (D)omain,
        //    (K)ingdom, (P)hylum, (C)lass, (O)rder, (F)amily, (G)enus or (S)pecies.
        //    Intermediate ranks append a depth indicating the distance from the
        //    nearest ancestor at a major rank. For example, "G2" denotes a taxon
        //    two levels below its genus ancestor.
        // 7. NCBI taxonomic ID number
        // 8. Indented scientific name
        //
        // Map the six- and eight-column layouts to the same fields. The
        // six-column layout has no minimizer statistics.
        let (
            percentage,
            clade_reads,
            direct_reads,
            minimizer_count,
            distinct_minimizer_count,
            level,
            taxid,
            indented_term,
        ) = match fields {
            [percentage, clade_reads, direct_reads, level, taxid, taxon] => (
                *percentage,
                *clade_reads,
                *direct_reads,
                None,
                None,
                *level,
                *taxid,
                *taxon,
            ),
            [percentage, clade_reads, direct_reads, minimizer_count, distinct_minimizer_count, level, taxid, taxon] => {
                (
                    *percentage,
                    *clade_reads,
                    *direct_reads,
                    Some(*minimizer_count),
                    Some(*distinct_minimizer_count),
                    *level,
                    *taxid,
                    *taxon,
                )
            }
            _ => {
                return Err(EntryFailure::InvalidFieldCount {
                    actual: fields.len(),
                }
                .into());
            }
        };

        level.first().ok_or(EntryFailure::MissingLevel)?;
        let level = Self::parse_text(level, "taxonomic level")?;

        if taxid.is_empty() {
            return Err(EntryFailure::MissingTaxid.into());
        }
        let taxid = Self::parse_text(taxid, "taxid")?;

        // Each pair of leading spaces is one step in the report hierarchy.
        // Unlike the depth in G2, this depth is measured from the report root.
        let indentation = indented_term
            .iter()
            .take_while(|byte| **byte == b' ')
            .count();
        if indentation % 2 != 0 {
            return Err(EntryFailure::InvalidTaxonIndentation.into());
        }
        let hierarchy_depth = indentation / 2;

        // Remove structural indentation without trimming the scientific name.
        let term = &indented_term[indentation..];
        if term.is_empty() {
            return Err(EntryFailure::MissingTaxonName.into());
        }
        let term = Self::parse_text(term, "taxonomic name")?;

        // Validate the taxonomic level and taxid before changing ancestry.
        let taxon = Taxon::new(
            level.parse::<TaxonLevel>()?,
            Taxid::new(taxid.to_owned())?,
            term.to_owned(),
        );
        let lineage = if taxon.is_unclassified() {
            // A U row counts fragments that Kraken could not place in the tree.
            // It has no lineage of its own. If it occurs between a genus and
            // a species, that genus must still be the parent of the species.
            Vec::new()
        } else {
            // Indentation identifies the parent. A sibling starts at the same
            // depth as the previous taxon, so return to their shared parent.
            // A depth-zero taxon has no parent. descend rejects a second top-level taxon.
            if let Some(parent_depth) = hierarchy_depth.checked_sub(1) {
                self.path.ascend(parent_depth)?;
            }

            // At this point the path ends at the parent. Keep root ranks on the
            // path for later ascents, and omit them from the entry's lineage.
            let lineage = self
                .path
                .lineage()
                .iter()
                .skip_while(|taxon| taxon.is_root_rank())
                .cloned()
                .collect();
            // Record the taxon before checking its counts. Even if a genus has
            // a malformed count, its species still belong to that genus.
            self.path.descend(taxon.clone(), hierarchy_depth)?;
            lineage
        };

        // Classified and unclassified rows use the same numeric fields. Only
        // six-column reports omit minimizer counts. In an eight-column row,
        // an empty or malformed count is a field error.
        let minimizer_count = minimizer_count
            .map(|value| Self::parse_usize(value, "minimizer count"))
            .transpose()?;
        let distinct_minimizer_count = distinct_minimizer_count
            .map(|value| Self::parse_usize(value, "distinct minimizer count"))
            .transpose()?;

        let percentage = Self::parse_float(percentage, "percentage")?;
        let clade_reads = Self::parse_usize(clade_reads, "clade reads")?;
        let direct_reads = Self::parse_usize(direct_reads, "direct reads")?;

        Ok(KrakenReportEntry::new(
            percentage,
            clade_reads,
            direct_reads,
            minimizer_count,
            distinct_minimizer_count,
            taxon,
            lineage,
        ))
    }

    fn parse_float(value: &[u8], field: &'static str) -> Result<f64, EntryFailure> {
        let value = Self::parse_text(value.trim_ascii(), field)?;

        value.parse().map_err(|source| EntryFailure::InvalidFloat {
            field,
            value: value.to_owned(),
            source,
        })
    }

    fn parse_usize(value: &[u8], field: &'static str) -> Result<usize, EntryFailure> {
        let value = Self::parse_text(value.trim_ascii(), field)?;

        value
            .parse()
            .map_err(|source| EntryFailure::InvalidInteger {
                field,
                value: value.to_owned(),
                source,
            })
    }

    fn parse_text<'a>(value: &'a [u8], field: &'static str) -> Result<&'a str, EntryFailure> {
        if value.is_ascii() {
            // SAFETY: each ASCII byte is a complete UTF-8 code point.
            return Ok(unsafe { str::from_utf8_unchecked(value) });
        }
        str::from_utf8(value).map_err(|source| EntryFailure::InvalidUtf8 { field, source })
    }
}

/// A report entry could not be parsed.
///
/// Match the variant to distinguish a blank line from an invalid report entry.
/// Display the error for diagnostic details and use
/// [`std::error::Error::source()`] to inspect its underlying cause, when available.
///
/// ```
/// use biorill_kraken_report::{Error, InvalidEntryError, KrakenReportReader, ParseError};
///
/// let mut reader = KrakenReportReader::new(b"broken\n".as_slice());
/// match reader.read_entry() {
///     Err(Error::Parse { line, source: ParseError::InvalidEntry(error) }) => {
///         let error: InvalidEntryError = error;
///         assert_eq!(line, 1);
///         assert_eq!(error.to_string(), "Invalid line with 1 fields; expected 6 or 8");
///     }
///     result => panic!("expected an invalid entry, got {result:?}"),
/// }
/// ```
#[derive(Debug, thiserror::Error)]
#[non_exhaustive]
pub enum ParseError {
    /// The report line is blank.
    #[error("Empty report line")]
    EmptyLine,

    /// The report entry is invalid.
    #[error(transparent)]
    InvalidEntry(#[from] InvalidEntryError),
}

/// Details of an invalid Kraken report entry.
///
/// Display this error for the failure message. Use
/// [`std::error::Error::source()`] to inspect the underlying cause, when available.
#[derive(thiserror::Error)]
#[error(transparent)]
pub struct InvalidEntryError(EntryFailure);

impl fmt::Debug for InvalidEntryError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(&self.0, formatter)
    }
}

impl From<EntryFailure> for ParseError {
    fn from(error: EntryFailure) -> Self {
        Self::InvalidEntry(InvalidEntryError(error))
    }
}

impl From<TaxonLevelParseError> for ParseError {
    fn from(error: TaxonLevelParseError) -> Self {
        EntryFailure::from(error).into()
    }
}

impl From<TaxidParseError> for ParseError {
    fn from(error: TaxidParseError) -> Self {
        EntryFailure::from(error).into()
    }
}

impl From<LineagePathError> for ParseError {
    fn from(error: LineagePathError) -> Self {
        EntryFailure::from(error).into()
    }
}

// Keep detailed failures typed without exposing them as public classifications.
#[derive(Debug, thiserror::Error)]
enum EntryFailure {
    #[error("Invalid line with {actual} fields; expected 6 or 8")]
    InvalidFieldCount { actual: usize },

    #[error("Missing taxonomic level")]
    MissingLevel,

    #[error(transparent)]
    InvalidTaxonLevel(#[from] TaxonLevelParseError),

    #[error("Missing taxid")]
    MissingTaxid,

    #[error(transparent)]
    InvalidTaxid(#[from] TaxidParseError),

    #[error("Missing taxon name")]
    MissingTaxonName,

    #[error("Invalid taxon indentation; expected two spaces per taxonomic level")]
    InvalidTaxonIndentation,

    #[error(transparent)]
    InvalidLineagePath(#[from] LineagePathError),

    #[error("Invalid UTF-8 in {field}")]
    InvalidUtf8 {
        field: &'static str,
        #[source]
        source: Utf8Error,
    },

    #[error("Invalid floating-point value '{value}' in {field}")]
    InvalidFloat {
        field: &'static str,
        value: String,
        #[source]
        source: ParseFloatError,
    },

    #[error("Invalid integer value '{value}' in {field}")]
    InvalidInteger {
        field: &'static str,
        value: String,
        #[source]
        source: ParseIntError,
    },
}

#[cfg(test)]
mod tests {
    use std::slice;

    use super::{
        EntryFailure, InvalidEntryError, KrakenReportEntry, KrakenReportParser, LineagePath,
        LineagePathError, ParseError, Taxid, Taxon, TaxonLevel,
    };

    #[test]
    fn classified_rows_preserve_report_order() {
        let entries = parse(
            b"100.00\t10\t0\tR\t1\troot\n\
             100.00\t10\t1\tD\t2\t  Bacteria\n\
             50.00\t5\t5\tS\t562\t    Escherichia coli\n",
        )
        .unwrap();
        assert_eq!(entries.len(), 3);
        assert_eq!(entries[0].taxon().level().to_string(), "R");
        assert_eq!(entries[0].taxon().taxid().as_str(), "1");
        assert_eq!(entries[0].taxon().term(), "root");
        assert_eq!(
            entries
                .iter()
                .map(|entry| entry.taxon().taxid().as_str())
                .collect::<Vec<_>>(),
            ["1", "2", "562"]
        );
        assert_eq!(entries[2].taxon().term(), "Escherichia coli");
    }

    #[test]
    fn unclassified_rows_preserve_abundance_and_have_no_ancestors() {
        let mut parser = KrakenReportParser::new();
        parser.parse_entry(b"100\t4\t0\tD\t2\tBacteria").unwrap();
        for (minimizers, counts) in [("", (None, None)), ("20\t5\t", (Some(20), Some(5)))] {
            for level in ["U", "U1"] {
                let line = format!("20\t1\t1\t{minimizers}{level}\t0\tunclassified");
                let row = parser.parse_entry(line.as_bytes()).unwrap().into_parts();
                assert!(row.taxon.is_unclassified());
                assert_eq!(row.taxon.taxid().as_str(), "0");
                assert_eq!(
                    (row.percentage, row.clade_reads, row.direct_reads),
                    (20.0, 1, 1)
                );
                assert_eq!((row.minimizer_count, row.distinct_minimizer_count), counts);
                assert!(row.lineage.is_empty());
            }
        }
    }

    #[test]
    fn unclassified_rows_reject_invalid_statistics() {
        for (statistics, field) in [
            ("invalid\t1\t1", "percentage"),
            ("20\tinvalid\t1", "clade reads"),
            ("20\t1\tinvalid", "direct reads"),
            ("invalid\t1\t1\t20\t5", "percentage"),
            ("20\tinvalid\t1\t20\t5", "clade reads"),
            ("20\t1\tinvalid\t20\t5", "direct reads"),
            ("20\t1\t1\tinvalid\t5", "minimizer count"),
            ("20\t1\t1\t20\tinvalid", "distinct minimizer count"),
        ] {
            let input = format!("{statistics}\tU\t0\tunclassified");
            assert!(matches!(
                parse(input.as_bytes()),
                Err(ParseError::InvalidEntry(InvalidEntryError(EntryFailure::InvalidFloat { field: actual, .. }))
                    | ParseError::InvalidEntry(InvalidEntryError(EntryFailure::InvalidInteger { field: actual, .. })))
                    if actual == field
            ));
        }
    }

    #[test]
    fn unclassified_rows_reject_invalid_taxids() {
        for minimizers in ["", "20\t5\t"] {
            let invalid_taxid = format!("20\t1\t1\t{minimizers}U\t00\tunclassified");
            assert!(matches!(
                parse(invalid_taxid.as_bytes()),
                Err(ParseError::InvalidEntry(InvalidEntryError(
                    EntryFailure::InvalidTaxid(_)
                )))
            ));
        }
    }

    #[test]
    fn preserves_fragment_statistics() {
        for minimizers in ["", "400\t40\t"] {
            let input = format!("62.5\t25\t7\t{minimizers}G\t10\tGenus\n");
            let entries = parse(input.as_bytes()).unwrap();
            let parts = entries.into_iter().next().unwrap().into_parts();
            assert_eq!(parts.percentage, 62.5);
            assert_eq!(parts.clade_reads, 25);
            assert_eq!(parts.direct_reads, 7);
        }
    }

    #[test]
    fn preserves_optional_values_in_mixed_report_formats() {
        let entries = parse(
            b"100.00\t10\t0\tR\t1\troot\n\
             100.00\t10\t1\t400\t40\tD\t2\t  Bacteria\n",
        )
        .unwrap();
        assert_eq!(entries[0].minimizer_count(), None);
        assert_eq!(entries[0].distinct_minimizer_count(), None);
        assert_eq!(entries[1].minimizer_count(), Some(400));
        assert_eq!(entries[1].distinct_minimizer_count(), Some(40));
    }

    #[test]
    fn parsed_entries_include_ancestor_lineages() {
        for minimizers in ["", "20\t5\t"] {
            let input = format!(
                "100\t4\t0\t{minimizers}R\t1\troot\n\
                 100\t4\t0\t{minimizers}D\t2\t  Bacteria\n\
                 100\t4\t0\t{minimizers}G2\t10\t    Genus\n\
                 50\t2\t2\t{minimizers}S\t11\t      Species A\n\
                 50\t2\t2\t{minimizers}S\t12\t      Species B\n\
                 100\t4\t0\t{minimizers}D\t3\t  Archaea\n"
            );
            let entries = parse(input.as_bytes()).unwrap();
            assert_eq!(
                entries
                    .iter()
                    .map(|entry| entry
                        .lineage()
                        .iter()
                        .map(|taxon| taxon.taxid().as_str())
                        .collect::<Vec<_>>())
                    .collect::<Vec<_>>(),
                [
                    vec![],
                    vec![],
                    vec!["2"],
                    vec!["2", "10"],
                    vec!["2", "10"],
                    vec![]
                ]
            );
        }
    }

    #[test]
    fn blank_and_invalid_taxonomy_lines_preserve_lineage() {
        for line in [
            b" \t\r\n".as_slice(),
            b"broken",
            b"100\t4\t0\tG2\t02\t  Genus",
        ] {
            let mut parser = KrakenReportParser::new();
            parser.parse_entry(b"100\t4\t0\tD\t2\tBacteria").unwrap();
            assert!(parser.parse_entry(line).is_err());
            let species = parser.parse_entry(b"100\t4\t4\tS\t11\t  Species").unwrap();
            assert_eq!(
                species
                    .lineage()
                    .iter()
                    .map(|taxon| taxon.taxid().as_str())
                    .collect::<Vec<_>>(),
                ["2"],
                "{line:?}"
            );
        }
    }

    #[test]
    fn invalid_fragment_statistics_preserve_the_new_parent_for_descendants() {
        for minimizers in ["", "20\t5\t"] {
            for statistics in ["invalid\t4\t0", "100\tinvalid\t0", "100\t4\tinvalid"] {
                let mut parser = KrakenReportParser::new();
                parser.parse_entry(b"100\t4\t0\tD\t2\tBacteria").unwrap();
                parser.parse_entry(b"100\t4\t0\tG\t10\t  Genus A").unwrap();
                let parent = format!("{statistics}\t{minimizers}G\t20\t  Genus B");
                assert!(parser.parse_entry(parent.as_bytes()).is_err());

                let species = parser
                    .parse_entry(b"100\t4\t4\tS\t21\t    Species B")
                    .unwrap();
                assert_eq!(
                    species
                        .lineage()
                        .iter()
                        .map(|taxon| taxon.taxid().as_str())
                        .collect::<Vec<_>>(),
                    ["2", "20"],
                    "{parent}"
                );
            }
        }
    }

    #[test]
    fn blank_lines_return_empty_line_errors() {
        let mut parser = KrakenReportParser::new();
        for line in [b"".as_slice(), b" ", b"\t", b" \t\r\n\x0c"] {
            assert!(matches!(
                parser.parse_entry(line),
                Err(ParseError::EmptyLine)
            ));
        }
    }

    #[test]
    fn reports_the_exact_count_for_invalid_column_layouts() {
        let mut parser = KrakenReportParser::new();
        for (line, expected) in [
            (b"broken".as_slice(), 1),
            (b" \tbroken\r", 2),
            (b"\0", 1),
            (b"\xc2\xa0", 1),
            (b"1\t2\t3\t4\t5\t6\t7", 7),
            (b"1\t2\t3\t4\t5\t6\t7\t8\t", 9),
            (b"1\t2\t3\t4\t5\t6\t7\t8\t\t", 10),
        ] {
            assert!(matches!(
                parser.parse_entry(line),
                Err(ParseError::InvalidEntry(InvalidEntryError(
                    EntryFailure::InvalidFieldCount { actual }
                ))) if actual == expected
            ));
        }
    }

    #[test]
    fn rejects_missing_level() {
        let error = parse(b"100.00\t10\t0\t\t1\troot\n").expect_err("expected an error");

        assert!(matches!(
            error,
            ParseError::InvalidEntry(InvalidEntryError(EntryFailure::MissingLevel))
        ));
    }

    #[test]
    fn rejects_odd_taxon_indentation() {
        let error = parse(b"100.00\t10\t1\tD\t2\t Bacteria\n").expect_err("expected an error");

        assert!(matches!(
            error,
            ParseError::InvalidEntry(InvalidEntryError(EntryFailure::InvalidTaxonIndentation))
        ));
    }

    #[test]
    fn reports_the_invalid_numeric_field() {
        let error = parse(b"invalid\t10\t0\tR\t1\troot\n").expect_err("expected an error");

        assert!(matches!(
            error,
            ParseError::InvalidEntry(InvalidEntryError(EntryFailure::InvalidFloat {
                field: "percentage",
                ..
            }))
        ));
    }

    #[test]
    fn preserves_multibyte_characters_in_taxon_names() {
        let entries = parse("100\t1\t1\tS\t11\tSpecies β\n".as_bytes()).unwrap();
        assert_eq!(entries[0].taxon().term(), "Species β");
    }

    #[test]
    fn rejects_invalid_utf8_in_domain_text() {
        let contents = b"100.00\t10\t1\tD\t2\t  \xFF\n";
        let error = parse(contents).expect_err("expected an error");

        assert!(matches!(
            error,
            ParseError::InvalidEntry(InvalidEntryError(EntryFailure::InvalidUtf8 {
                field: "taxonomic name",
                ..
            }))
        ));
    }

    #[test]
    fn lineages_contain_only_ancestors_in_report_order() {
        let entries = parse(
            b"100\t4\t0\tD\t2\tBacteria\n100\t4\t0\tG\t10\t  Genus\n100\t4\t4\tS\t11\t    Species\n",
        )
        .unwrap();

        assert!(entries[0].lineage().is_empty());
        assert_eq!(entries[1].lineage(), slice::from_ref(entries[0].taxon()));
        assert_eq!(
            entries[2].lineage(),
            [entries[0].taxon().clone(), entries[1].taxon().clone()]
        );
    }

    #[test]
    fn empty_lineages_have_no_depth() {
        for path in [LineagePath::new(), LineagePath::with_capacity(10)] {
            assert!(path.lineage.is_empty());
            assert_eq!(path.depth, None);
        }
    }

    #[test]
    fn ascending_to_an_unknown_depth_preserves_the_lineage() {
        for target_depth in [0, 2, 5, usize::MAX] {
            let mut path = LineagePath::new();
            let genus = taxon("G", "10");
            let species = taxon("S", "11");
            path.descend(genus.clone(), 3).unwrap();
            path.descend(species.clone(), 4).unwrap();

            assert!(matches!(
                path.ascend(target_depth),
                Err(LineagePathError::UnknownDepth { depth }) if depth == target_depth
            ));
            assert_eq!(path.lineage, [genus, species]);
            assert_eq!(path.depth, Some(4));
        }
    }

    #[test]
    fn ascending_an_empty_lineage_returns_an_error() {
        for depth in [0, 1, usize::MAX] {
            let mut path = LineagePath::new();
            assert!(matches!(
                path.ascend(depth),
                Err(LineagePathError::UnknownDepth { .. })
            ));
            assert!(path.lineage.is_empty());
            assert_eq!(path.depth, None);
        }
    }

    #[test]
    fn descending_to_a_nonchild_depth_preserves_the_lineage() {
        for target_depth in [0, 2, 3, 5, usize::MAX] {
            let mut path = LineagePath::new();
            let genus = taxon("G", "10");
            path.descend(genus.clone(), 3).unwrap();

            assert!(matches!(
                path.descend(taxon("S", "11"), target_depth),
                Err(LineagePathError::InvalidDescent {
                    current_depth: 3,
                    target_depth: actual,
                }) if actual == target_depth
            ));
            assert_eq!(path.lineage, [genus]);
            assert_eq!(path.depth, Some(3));
        }
    }

    #[test]
    fn descending_beyond_the_maximum_depth_returns_an_error() {
        let mut path = LineagePath::new();
        let genus = taxon("G", "10");
        path.descend(genus.clone(), usize::MAX).unwrap();

        for depth in [0, usize::MAX] {
            assert!(matches!(
                path.descend(taxon("S", "11"), depth),
                Err(LineagePathError::InvalidDescent { .. })
            ));
            assert_eq!(path.lineage, slice::from_ref(&genus));
            assert_eq!(path.depth, Some(usize::MAX));
        }
    }

    #[test]
    fn ascending_retains_the_taxon_at_the_target_depth() {
        let lineage = [taxon("D", "2"), taxon("G", "10"), taxon("S", "11")];

        for target_depth in 0..lineage.len() {
            let mut path = LineagePath::new();
            for (depth, taxon) in lineage.iter().enumerate() {
                path.descend(taxon.clone(), depth).unwrap();
            }

            path.ascend(target_depth).unwrap();
            assert_eq!(path.lineage, lineage[..=target_depth]);
            assert_eq!(path.depth, Some(target_depth));
        }
    }

    #[test]
    fn siblings_share_ancestors() {
        let mut path = LineagePath::new();
        let genus = taxon("G", "10");
        path.descend(genus.clone(), 0).unwrap();

        path.descend(taxon("S", "11"), 1).unwrap();
        path.ascend(0).unwrap();
        assert_eq!(path.lineage, slice::from_ref(&genus));
        path.descend(taxon("S", "12"), 1).unwrap();
        path.ascend(0).unwrap();
        assert_eq!(path.lineage, [genus]);
    }

    #[test]
    fn siblings_below_a_missing_parent_share_the_first_known_ancestor() {
        let mut path = LineagePath::new();
        let genus = taxon("G", "10");
        path.descend(genus.clone(), 3).unwrap();
        path.descend(taxon("S", "11"), 4).unwrap();

        path.ascend(3).unwrap();
        assert_eq!(path.lineage, [genus]);
    }

    #[test]
    fn changing_branches_replaces_ancestors_below_the_shared_parent() {
        let mut path = LineagePath::new();
        let bacteria = taxon("D", "2");
        let next_genus = taxon("G", "20");
        path.descend(bacteria.clone(), 0).unwrap();
        path.descend(taxon("G", "10"), 1).unwrap();
        path.descend(taxon("S", "11"), 2).unwrap();

        path.ascend(0).unwrap();
        assert_eq!(path.lineage, slice::from_ref(&bacteria));
        path.descend(next_genus.clone(), 1).unwrap();
        path.ascend(1).unwrap();
        assert_eq!(path.lineage, [bacteria, next_genus]);
    }

    #[test]
    fn a_second_top_level_taxon_returns_a_parse_error_without_changing_lineage() {
        for current_depth in [0, 1] {
            for (level, taxid) in [("R", "1"), ("D", "3")] {
                let mut parser = KrakenReportParser::new();
                parser.parse_entry(b"100\t4\t0\tR\t1\troot").unwrap();
                if current_depth == 1 {
                    parser.parse_entry(b"100\t4\t0\tD\t2\t  Bacteria").unwrap();
                }
                let lineage = parser.path.lineage.clone();
                let line = format!("100\t4\t0\t{level}\t{taxid}\tAnother top-level taxon");
                assert!(matches!(
                    parser.parse_entry(line.as_bytes()),
                    Err(ParseError::InvalidEntry(InvalidEntryError(EntryFailure::InvalidLineagePath(
                        LineagePathError::InvalidDescent { current_depth: actual, target_depth: 0 }
                    )))) if actual == current_depth
                ));
                assert_eq!(parser.path.lineage, lineage);
                assert_eq!(parser.path.depth, Some(current_depth));
            }
        }
    }

    #[test]
    fn a_missing_immediate_parent_returns_a_parse_error() {
        for (parent_level, taxid) in [("D", "2"), ("R", "1")] {
            let mut parser = KrakenReportParser::new();
            let parent = format!("100\t4\t0\t{parent_level}\t{taxid}\tParent");
            let entry = parser.parse_entry(parent.as_bytes()).unwrap();

            assert!(matches!(
                parser.parse_entry(b"100\t4\t4\tG\t10\t    Genus"),
                Err(ParseError::InvalidEntry(InvalidEntryError(
                    EntryFailure::InvalidLineagePath(LineagePathError::UnknownDepth { depth: 1 })
                )))
            ));
            assert_eq!(parser.path.lineage, slice::from_ref(entry.taxon()));
            assert_eq!(parser.path.depth, Some(0));
        }
    }

    #[test]
    fn the_first_taxon_can_start_below_the_top_level() {
        for hierarchy_depth in [1, 3, usize::MAX - 1] {
            let mut path = LineagePath::new();
            let genus = taxon("G", "10");

            path.descend(genus.clone(), hierarchy_depth).unwrap();
            path.ascend(hierarchy_depth).unwrap();
            assert_eq!(path.lineage, [genus]);
        }
    }

    #[test]
    fn returning_above_the_first_known_ancestor_returns_a_parse_error() {
        let mut parser = KrakenReportParser::new();
        parser.path.descend(taxon("G", "10"), 3).unwrap();
        parser.path.descend(taxon("S", "11"), 4).unwrap();

        assert!(matches!(
            parser.parse_entry(b"100\t4\t0\tD\t2\t  Bacteria"),
            Err(ParseError::InvalidEntry(InvalidEntryError(
                EntryFailure::InvalidLineagePath(LineagePathError::UnknownDepth { depth: 0 })
            )))
        ));
        assert_eq!(parser.path.lineage, [taxon("G", "10"), taxon("S", "11")]);
        assert_eq!(parser.path.depth, Some(4));
    }

    #[test]
    fn an_indented_first_entry_returns_a_parse_error_without_changing_lineage() {
        for hierarchy_depth in [1, 3] {
            let mut parser = KrakenReportParser::new();
            let line = format!("100\t4\t4\tG\t10\t{}Genus", "  ".repeat(hierarchy_depth));
            assert!(matches!(
                parser.parse_entry(line.as_bytes()),
                Err(ParseError::InvalidEntry(InvalidEntryError(EntryFailure::InvalidLineagePath(
                    LineagePathError::UnknownDepth { depth }
                )))) if depth == hierarchy_depth - 1
            ));
            assert!(parser.path.lineage.is_empty());
            assert_eq!(parser.path.depth, None);
        }
    }

    #[test]
    fn root_taxa_are_excluded_from_descendant_lineages() {
        for root_level in ["R", "R0"] {
            let input = format!(
                "100\t4\t0\t{root_level}\t1\troot\n100\t4\t0\tD\t2\t  Bacteria\n100\t4\t4\tG\t10\t    Genus\n"
            );
            let entries = parse(input.as_bytes()).unwrap();
            assert!(entries[0].lineage().is_empty());
            assert!(entries[1].lineage().is_empty());
            assert_eq!(entries[2].lineage(), slice::from_ref(entries[1].taxon()));
        }
    }

    #[test]
    fn root_rank_ancestors_are_excluded_from_lineages() {
        for minimizers in ["", "20\t5\t"] {
            let input = format!(
                "100\t4\t0\t{minimizers}R\t1\troot\n\
                 100\t4\t0\t{minimizers}R1\t131567\t  cellular organisms\n\
                 100\t4\t0\t{minimizers}R2\t10\t    Group\n\
                 100\t4\t0\t{minimizers}D\t2\t      Bacteria\n\
                 100\t4\t0\t{minimizers}G2\t20\t        Genus group\n\
                 100\t4\t4\t{minimizers}S\t21\t          Species\n"
            );
            let entries = parse(input.as_bytes()).unwrap();
            assert_eq!(entries.len(), 6);
            assert!(entries[..4].iter().all(|entry| entry.lineage().is_empty()));
            assert_eq!(entries[4].lineage(), slice::from_ref(entries[3].taxon()));
            assert_eq!(
                entries[5].lineage(),
                [entries[3].taxon().clone(), entries[4].taxon().clone()]
            );
        }
    }

    fn parse(contents: &[u8]) -> Result<Vec<KrakenReportEntry>, ParseError> {
        let mut parser = KrakenReportParser::new();
        contents
            .strip_suffix(b"\n")
            .unwrap_or(contents)
            .split(|byte| *byte == b'\n')
            .map(|line| parser.parse_entry(line))
            .collect()
    }

    #[test]
    fn root_rank_ancestors_remain_available_for_path_traversal() {
        let mut parser = KrakenReportParser::new();
        let entries = [
            "100\t4\t0\tR\t1\troot",
            "100\t4\t0\tR1\t131567\t  cellular organisms",
            "100\t4\t0\tR2\t10\t    Group",
            "100\t4\t4\tD\t2\t      Bacteria",
        ]
        .map(|line| parser.parse_entry(line.as_bytes()).unwrap());
        assert_eq!(
            parser.path.lineage(),
            &entries
                .iter()
                .map(|entry| entry.taxon().clone())
                .collect::<Vec<_>>()
        );

        let archaea = parser.parse_entry(b"100\t4\t4\tD\t3\t    Archaea").unwrap();
        assert!(archaea.lineage().is_empty());
        assert_eq!(parser.path.depth, Some(2));
        assert_eq!(
            parser.path.lineage(),
            &[
                entries[0].taxon().clone(),
                entries[1].taxon().clone(),
                archaea.taxon().clone()
            ]
        );
    }

    #[test]
    fn report_hierarchy_is_independent_of_intermediate_rank_depth() {
        let mut path = LineagePath::new();
        let bacteria = taxon("D", "2");
        let genus = taxon("G2", "10");
        path.descend(bacteria.clone(), 0).unwrap();

        path.ascend(0).unwrap();
        assert_eq!(path.lineage, slice::from_ref(&bacteria));
        path.descend(genus.clone(), 1).unwrap();
        path.ascend(1).unwrap();
        assert_eq!(path.lineage, [bacteria, genus]);
    }

    fn taxon(level: &str, taxid: &str) -> Taxon {
        Taxon::new(
            level.parse::<TaxonLevel>().unwrap(),
            Taxid::new(taxid.to_owned()).unwrap(),
            taxid.to_owned(),
        )
    }
}
