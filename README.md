# bioseq-qc-toolkit

[![CI](https://github.com/Zhangyanfa1/bioseq-qc-toolkit/actions/workflows/ci.yml/badge.svg)](https://github.com/Zhangyanfa1/bioseq-qc-toolkit/actions/workflows/ci.yml)
![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)
![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)

A modular, zero-dependency Python CLI and library for **FASTA/FASTQ sequence quality control**, **Phred+33 end trimming**, **3' adapter clipping**, **IUPAC motif scanning**, and reproducible **JSON/Markdown QC reporting**.

## Why bioseq-qc-toolkit?

Many sequencing preprocessing pipelines require heavy native toolchains just to inspect small batches, validate format integrity, trim adapter overhangs, or scan candidate regulatory motifs. `bioseq-qc-toolkit` provides a clean, pure-Python core that is easy to install, embed in scripts, test deterministically, and extend in CI workflows.

## Architecture

| Module | Responsibility |
| --- | --- |
| `src/bioseq_qc/models.py` | Immutable dataclasses (`SequenceRecord`, `TrimConfig`, `ReadFilterOutcome`, `MotifHit`, `QCSummary`) and `FormatError` |
| `src/bioseq_qc/parsers.py` | Streaming multi-line FASTA and 4-line FASTQ readers/writers with `.gz` support and strict validation |
| `src/bioseq_qc/trimming.py` | Phred+33 conversion, 5'/3' quality tail trimming, mismatch-tolerant 3' adapter clipping, and read filtering |
| `src/bioseq_qc/motifs.py` | Overlapping IUPAC nucleotide motif scanner (forward & reverse-complement) and GC sliding-window profiler |
| `src/bioseq_qc/metrics.py` | Aggregate QC metrics (`GC%`, `N%`, `Q20/Q30`, per-position mean Phred curve) and Markdown/JSON report rendering |
| `src/bioseq_qc/cli.py` | `bioseq-qc` CLI with `stats`, `filter`, `motif`, and `validate` subcommands |

## Installation

Requires Python 3.10+ (no third-party runtime dependencies).

```bash
git clone https://github.com/Zhangyanfa1/bioseq-qc-toolkit.git
cd bioseq-qc-toolkit
pip install -e .
```

You can also run directly without installing by setting `PYTHONPATH=src`.

## Quick Start

### 1. Validate a FASTA/FASTQ file

```bash
bioseq-qc validate examples/sample_reads.fastq
# VALID (fastq): 12 record(s), 440 base(s).
```

### 2. Compute QC summary metrics (Markdown or JSON)

```bash
bioseq-qc stats examples/sample_reads.fastq
bioseq-qc stats examples/sample_reads.fastq --json --markdown qc_report.md
```

### 3. Clip 3' adapter, trim low-quality tails, and filter reads

```bash
bioseq-qc filter examples/sample_reads.fastq \
  -o cleaned.fastq \
  --adapter AGATCGGAAGAGC \
  --min-overlap 8 \
  --max-mismatches 1 \
  --trim-qual 15 \
  --min-qual 20 \
  --min-len 20 \
  --max-n 0.05 \
  --report filter_report.json
```

### 4. Scan IUPAC motifs on both strands

```bash
bioseq-qc motif examples/sample_targets.fasta --pattern GAATTC --both-strands
bioseq-qc motif examples/sample_targets.fasta --pattern CANNTG --both-strands --json
```

## Library Usage

```python
from bioseq_qc import TrimConfig, compute_qc_summary, filter_records, read_records

records = read_records("examples/sample_reads.fastq")
outcomes = filter_records(
    records,
    TrimConfig(min_length=20, min_avg_qual=20.0, trim_end_qual=15, adapter_3p="AGATCGGAAGAGC"),
)
summary = compute_qc_summary(records, outcomes=outcomes)
print(summary.to_dict())
```

## Running Tests

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
```

## Roadmap

Planned engineering milestones are tracked in [ROADMAP.md](ROADMAP.md), including:

- **v0.2**: Constant-memory streaming pipeline for large `.fastq.gz` archives and paired-end (`R1`/`R2`) synchronization.
- **v0.3**: Batch multi-sample QC aggregation and standalone HTML/SVG report dashboards (per-cycle quality boxplots, GC distribution).
- **v0.4**: Sliding-window Phred trimmer (Trimmomatic-style), adapter preset library (Illumina TruSeq / Nextera), and regression benchmarks.

## License

MIT License. See [LICENSE](LICENSE).
