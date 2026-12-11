//! Read Kraken taxonomic reports and read, edit, and write per-read classification outputs.
//!
//! Both formats share [`Taxid`] (`0` for unclassified reads) and [`TaxonTerm`], so taxa
//! selected from a report can be matched directly against per-read classifications without
//! conversion.
//!
//! # Modules
//!
//! - `report` (enabled by the `report` feature): stream or load Kraken reports,
//!   reconstruct ancestor lineages, and filter entries with `EntrySpec` and `TaxonSpec`.
//! - `output` (enabled by the `output` feature): stream, validate, edit, construct,
//!   and write five-column Kraken classification lines.
//!
//! # Cargo features
//!
//! - `default`: enables both `report` and `output`.
//! - `report`: enables the `report` module.
//! - `output`: enables the `output` module.
//! - `simdutf8`: enables SIMD-accelerated UTF-8 checks in `report` and `output`.
//! - `nightly`: enables nightly-only I/O optimizations in `output`.
#![deny(unnameable_types, unreachable_pub)]

#[cfg(feature = "output")]
pub mod output;
#[cfg(feature = "report")]
pub mod report;
mod taxid;
mod term;

pub use self::taxid::{Taxid, TaxidParseError};
pub use self::term::{EmptyTermError, TaxonTerm};

#[cfg(all(test, feature = "report", feature = "output"))]
mod tests {
    use rustc_hash::FxHashSet;

    use crate::output::{Hits, KrakenOutputReader, Mapping, RawHits};
    use crate::report::{load_kreport, EntrySpec, TaxonSpec};
    use crate::Taxid;

    #[test]
    fn report_and_output_share_taxid_directly() {
        let kreport = b"100\t10\t0\tD\t2\tBacteria\n50\t5\t5\tS\t562\t  Escherichia coli\n";
        let specs = [TaxonSpec::parse("D__Bacteria".into()).unwrap()]
            .into_iter()
            .collect();
        let report = load_kreport(kreport.as_slice(), EntrySpec::new(specs)).unwrap();
        let selected: FxHashSet<Taxid> = report.iter().map(|entry| entry.taxon().taxid()).collect();

        let output = b"C\tr1\tEscherichia coli (taxid 562)\t50\t562:16\nU\tr2\t0\t50\t0:16\n";
        let mut reader = KrakenOutputReader::new(output.as_slice());
        let first = reader.borrowed_entry().unwrap().unwrap();
        let label = first.parse_taxon().unwrap();
        let assigned = label.taxid();
        assert!(selected.contains(&assigned));
        let ecoli_report = report
            .iter()
            .find(|entry| entry.taxon().taxid() == assigned)
            .unwrap();
        assert_eq!(
            label.term().unwrap().as_bytes(),
            ecoli_report.taxon().term().as_bytes()
        );
        let RawHits::Single(len, raw) = first.hits().unwrap() else {
            panic!("expected single read");
        };
        assert_eq!(len, 50);
        assert_eq!(
            raw.lcas().next().unwrap().unwrap().mapping(),
            Mapping::Taxon(assigned)
        );
        let Hits::Single(len, runs) = first.parse_hits().unwrap() else {
            panic!("expected single read");
        };
        assert_eq!(len, 50);
        assert_eq!(runs[0].mapping(), Mapping::Taxon(assigned));

        let second = reader.borrowed_entry().unwrap().unwrap();
        assert!(!selected.contains(&second.parse_taxon().unwrap().taxid()));
    }
}
