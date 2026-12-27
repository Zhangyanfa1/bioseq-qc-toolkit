"""Command-line interface for bioseq-qc-toolkit."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Optional, Sequence

from .metrics import compute_qc_summary, render_markdown_report
from .models import FormatError, TrimConfig
from .motifs import find_iupac_motifs
from .parsers import detect_format, read_records, write_records
from .trimming import filter_records


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="bioseq-qc",
        description="FASTA/FASTQ sequence quality control, trimming, and IUPAC motif scanning.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_stats = sub.add_parser("stats", help="Compute summary QC metrics for a sequence file.")
    p_stats.add_argument("input", help="Input FASTA or FASTQ file (.gz supported).")
    p_stats.add_argument("--format", choices=["auto", "fasta", "fastq"], default="auto")
    p_stats.add_argument("--json", action="store_true", help="Emit machine-readable JSON output.")
    p_stats.add_argument("--markdown", help="Optional path to write a Markdown report.")

    p_filter = sub.add_parser("filter", help="Clip adapters, trim low-quality tails, and filter reads.")
    p_filter.add_argument("input", help="Input FASTA or FASTQ file (.gz supported).")
    p_filter.add_argument("-o", "--output", required=True, help="Output file path.")
    p_filter.add_argument("--format", choices=["auto", "fasta", "fastq"], default="auto")
    p_filter.add_argument("--min-len", type=int, default=20, help="Minimum read length after trimming.")
    p_filter.add_argument("--min-qual", type=float, default=20.0, help="Minimum mean Phred quality.")
    p_filter.add_argument("--trim-qual", type=int, default=15, help="3'/5' tail trimming Phred threshold.")
    p_filter.add_argument("--max-n", type=float, default=0.05, help="Maximum allowed fraction of N bases.")
    p_filter.add_argument("--adapter", default=None, help="Optional 3' adapter sequence to clip.")
    p_filter.add_argument("--min-overlap", type=int, default=8, help="Minimum 3' adapter suffix overlap.")
    p_filter.add_argument("--max-mismatches", type=int, default=1, help="Max mismatches for adapter match.")
    p_filter.add_argument("--report", help="Optional path to write JSON QC report.")

    p_motif = sub.add_parser("motif", help="Scan sequences for IUPAC nucleotide motifs.")
    p_motif.add_argument("input", help="Input FASTA or FASTQ file (.gz supported).")
    p_motif.add_argument("--pattern", required=True, help="IUPAC nucleotide motif (e.g., GAATTC, TATAAA, CANNTG).")
    p_motif.add_argument("--format", choices=["auto", "fasta", "fastq"], default="auto")
    p_motif.add_argument("--both-strands", action="store_true", help="Search forward and reverse-complement strands.")
    p_motif.add_argument("--json", action="store_true", help="Emit JSON output.")

    p_val = sub.add_parser("validate", help="Validate FASTA/FASTQ syntax and record integrity.")
    p_val.add_argument("input", help="Input FASTA or FASTQ file (.gz supported).")
    p_val.add_argument("--format", choices=["auto", "fasta", "fastq"], default="auto")

    return parser


def _cmd_stats(args: argparse.Namespace) -> int:
    records = read_records(args.input, fmt=args.format)
    summary = compute_qc_summary(records)
    md_text = render_markdown_report(summary, title=f"QC Summary: {Path(args.input).name}")
    if args.markdown:
        Path(args.markdown).write_text(md_text, encoding="utf-8")
    if args.json:
        print(json.dumps(summary.to_dict(), indent=2))
    else:
        print(md_text, end="")
    return 0


def _cmd_filter(args: argparse.Namespace) -> int:
    records = read_records(args.input, fmt=args.format)
    config = TrimConfig(
        min_length=args.min_len,
        min_avg_qual=args.min_qual,
        trim_end_qual=args.trim_qual,
        max_n_fraction=args.max_n,
        adapter_3p=args.adapter,
        adapter_min_overlap=args.min_overlap,
        adapter_max_mismatches=args.max_mismatches,
    )
    outcomes = filter_records(records, config)
    passed_records = [o.record for o in outcomes if o.passed]
    write_records(passed_records, args.output)
    summary = compute_qc_summary(records, outcomes=outcomes)

    payload = summary.to_dict()
    payload["adapter_trimmed_bases"] = sum(o.adapter_trimmed_bases for o in outcomes)
    payload["quality_trimmed_bases"] = sum(o.quality_trimmed_bases for o in outcomes)
    payload["output"] = str(args.output)

    if args.report:
        Path(args.report).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))
    return 0


def _cmd_motif(args: argparse.Namespace) -> int:
    records = read_records(args.input, fmt=args.format)
    hits = find_iupac_motifs(records, args.pattern, both_strands=args.both_strands)
    if args.json:
        print(json.dumps([h.to_dict() for h in hits], indent=2))
    else:
        print(f"Found {len(hits)} hit(s) for motif {args.pattern.upper()}:")
        for hit in hits:
            print(
                f"  {hit.record_id}\t{hit.start}..{hit.end}\t({hit.strand})\t{hit.matched_sequence}"
            )
    return 0


def _cmd_validate(args: argparse.Namespace) -> int:
    fmt = detect_format(args.input) if args.format == "auto" else args.format
    records = read_records(args.input, fmt=fmt)
    total_bases = sum(r.length for r in records)
    print(f"VALID ({fmt}): {len(records)} record(s), {total_bases} base(s).")
    return 0


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "stats":
            return _cmd_stats(args)
        if args.command == "filter":
            return _cmd_filter(args)
        if args.command == "motif":
            return _cmd_motif(args)
        if args.command == "validate":
            return _cmd_validate(args)
    except (FormatError, ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    parser.error(f"Unknown command: {args.command}")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
