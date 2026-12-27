# Roadmap

## v0.1.0 (Current)
- [x] Multi-line FASTA and 4-line FASTQ streaming parsers/writers (`.gz` supported)
- [x] Phred+33 ASCII/integer conversion and 5'/3' quality tail trimming
- [x] 3' adapter clipping (embedded and suffix-prefix overlap with mismatch tolerance)
- [x] Read-level filtering (`too_short`, `high_n_content`, `low_quality`) with per-reason counts
- [x] IUPAC nucleotide motif scanning (overlapping hits, both strands) and GC sliding window
- [x] CLI subcommands (`validate`, `stats`, `filter`, `motif`) with JSON and Markdown reports
- [x] Unit & CLI integration tests and GitHub Actions CI matrix (Python 3.10 / 3.11 / 3.12)

## v0.2.0 (Planned)
- [ ] Single-pass constant-memory streaming mode for `stats` and `filter` on multi-GB `.fastq.gz` inputs
- [ ] Paired-end (`R1`/`R2`) read validation, synchronized trimming, and singleton output handling
- [ ] Sliding-window quality trimmer (`SLIDINGWINDOW:width:avg_qual`) and Phred+64 auto-detection
- [ ] Strict IUPAC base validation flag for reference FASTA inputs

## v0.3.0 (Planned)
- [ ] Batch directory runner aggregating per-sample QC summaries into one matrix (CSV/JSON)
- [ ] Zero-dependency standalone HTML + inline SVG report generator (per-position quality, GC%, length histogram)
- [ ] Built-in adapter preset registry (Illumina TruSeq, Nextera, BGI)

## v0.4.0 (Planned)
- [ ] Synthetic benchmark generator and regression throughput tests
- [ ] Property-based fuzz tests for malformed FASTA/FASTQ edge cases
- [ ] Documentation site and expanded cookbook examples
