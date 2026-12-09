//! Bioinformatics file formats and I/O.
//!
//! Enable `fasta`, `fastq`, `kraken`, `kraken-report`, or `kraken-output` for the formats you use.
//! No features are enabled by default.

#[cfg(feature = "fasta")]
/// FASTA records, reading, and writing.
///
/// ```
/// use biorill::fasta::FastaReader;
///
/// let mut reader = FastaReader::new(b">read1\nAC\nGT\n".as_slice());
/// let record = reader.borrowed_entry()?.unwrap();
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
/// let record = reader.borrowed_entry()?.unwrap();
/// assert_eq!(record.seq(), b"AC");
/// # Ok::<(), biorill::fastq::error::FastqReadError>(())
/// ```
pub use biorill_fastq as fastq;

#[cfg(any(feature = "kraken-report", feature = "kraken-output"))]
/// Kraken reports, per-read classification outputs, and shared [`kraken::Taxid`].
///
/// Enable `kraken-report` for `kraken::report`, `kraken-output` for `kraken::output`,
/// or `kraken` for both.
///
/// ```
/// use biorill::kraken::Taxid;
///
/// assert_eq!(Taxid::new(562).as_u64(), 562);
/// assert!(Taxid::UNCLASSIFIED.is_unclassified());
/// ```
pub use biorill_kraken as kraken;
