# biorill

Rust I/O libraries for bioinformatics file formats, with a focus on parsing
performance and explicit allocation and copying costs.

- `biorill-fasta`: Read, validate, edit, and write FASTA records with wrapped sequences.
- `biorill-fastq`: Read, validate, edit, and write four-line FASTQ records.
- `biorill-kraken-report`: Read Kraken reports and select taxonomic entries.
- `biorill-kraken-output`: Read per-read classifications from Kraken output.
- `biorill`: Access the format crates through optional features.

Licensed under [MIT](LICENSE).
