//! Bioinformatics file formats and I/O.
//!
//! Enable `fasta`, `fastq`, `kraken-report`, or `kraken-output` for the formats you use.
//! No features are enabled by default.

#[cfg(feature = "fasta")]
/// FASTA records, reading, and writing.
///
/// ```
/// use biorill::fasta::FastaReader;
///
/// let mut reader = FastaReader::new(b">read1\nAC\nGT\n".as_slice());
/// let record = reader.borrowed_record()?.unwrap();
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
/// let record = reader.borrowed_record()?.unwrap();
/// assert_eq!(record.seq(), b"AC");
/// # Ok::<(), biorill::fastq::error::FastqReadError>(())
/// ```
pub use biorill_fastq as fastq;

#[cfg(feature = "kraken-report")]
/// Kraken reports and taxonomic selection.
///
/// ```
/// use biorill::kraken_report::KrakenReportReader;
///
/// let input = b"100\t2\t2\tD\t2\tBacteria\n";
/// let mut reader = KrakenReportReader::new(input.as_slice());
/// let entry = reader.read_entry()?.unwrap();
/// assert_eq!(entry.taxon().term(), "Bacteria");
/// # Ok::<(), biorill::kraken_report::Error>(())
/// ```
pub use biorill_kraken_report as kraken_report;

#[cfg(feature = "kraken-output")]
/// Per-read classifications from standard Kraken output.
///
/// ```
/// use biorill::kraken_output::KrakenOutputReader;
///
/// let mut reader = KrakenOutputReader::new(b"U\tr1\t0\t42\t0:8\n".as_slice());
/// let fields = reader.borrowed_fields()?.unwrap();
/// assert_eq!(fields.try_str_fields()?.seqid(), "r1");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub use biorill_kraken_output as kraken_output;
