//! Bioinformatics file formats and I/O.
//!
//! Enable `fasta`, `fastq`, or `kraken` for the formats you use.
//! No features are enabled by default.
//!
//! Each format crate can also be used directly. For FASTA and FASTQ,
//! `simdutf8` enables SIMD-accelerated UTF-8 checks on supported CPUs.
//! The `nightly` feature enables `Read::read_buf` on nightly Rust and NEON
//! quality checks for FASTQ on supported 32-bit ARMv7 CPUs.

#[cfg(feature = "fasta")]
/// FASTA records, reading, and writing.
///
/// ```
/// use biorill::fasta::FastaReader;
///
/// let mut reader = FastaReader::new(b">read1\nAC\nGT\n".as_slice());
/// let record = reader.slice_record()?.unwrap();
/// assert_eq!(record.seq_lines().collect::<Vec<_>>(), [b"AC", b"GT"]);
/// # Ok::<(), biorill::fasta::error::FastaReadError>(())
/// ```
pub use biorill_fasta as fasta;

#[cfg(feature = "fastq")]
/// FASTQ records, reading, and writing.
///
/// ```
/// use biorill::fastq::FastqReader;
///
/// let mut reader = FastqReader::new(b"@read1\nAC\n+\n12\n".as_slice());
/// let record = reader.slice_record()?.unwrap();
/// assert_eq!(record.seq(), b"AC");
/// # Ok::<(), biorill::fastq::error::FastqReadError>(())
/// ```
pub use biorill_fastq as fastq;

#[cfg(feature = "kraken")]
/// Kraken reports and taxonomic selection.
///
/// ```
/// use biorill::kraken::KrakenReportReader;
///
/// let input = b"100\t2\t2\tD\t2\tBacteria\n";
/// let mut reader = KrakenReportReader::new(input.as_slice());
/// let entry = reader.read_entry()?.unwrap();
/// assert_eq!(entry.taxon().term(), "Bacteria");
/// # Ok::<(), biorill::kraken::Error>(())
/// ```
pub use biorill_kraken as kraken;
