"""Aggregate QC statistics computation and Markdown report rendering."""

from __future__ import annotations

from collections import Counter
from typing import Iterable, List, Optional

from .models import QCSummary, ReadFilterOutcome, SequenceRecord
from .trimming import ascii_to_phred


def compute_qc_summary(
    records: Iterable[SequenceRecord],
    outcomes: Optional[List[ReadFilterOutcome]] = None,
) -> QCSummary:
    """Compute aggregate sequence and quality statistics across records."""
    record_list = list(records)
    if not record_list:
        return QCSummary(
            format="unknown",
            total_reads=0,
            total_bases=0,
            gc_content=0.0,
            n_rate=0.0,
            min_length=0,
            max_length=0,
            mean_length=0.0,
            q20_rate=None,
            q30_rate=None,
            mean_quality=None,
            per_position_mean_qual=[],
        )

    fmt = record_list[0].format
    total_reads = len(record_list)
    total_bases = 0
    gc_bases = 0
    n_bases = 0
    lengths: List[int] = []

    has_quality = all(r.quality is not None for r in record_list)
    q20_bases = 0
    q30_bases = 0
    qual_sum = 0
    pos_sums: List[int] = []
    pos_counts: List[int] = []

    for rec in record_list:
        upper = rec.sequence.upper()
        length = len(upper)
        lengths.append(length)
        total_bases += length
        gc_bases += upper.count("G") + upper.count("C")
        n_bases += upper.count("N")

        if has_quality and rec.quality is not None:
            scores = ascii_to_phred(rec.quality)
            if len(scores) > len(pos_sums):
                extra = len(scores) - len(pos_sums)
                pos_sums.extend([0] * extra)
                pos_counts.extend([0] * extra)
            for idx, q in enumerate(scores):
                qual_sum += q
                if q >= 20:
                    q20_bases += 1
                if q >= 30:
                    q30_bases += 1
                pos_sums[idx] += q
                pos_counts[idx] += 1

    gc_content = gc_bases / total_bases if total_bases else 0.0
    n_rate = n_bases / total_bases if total_bases else 0.0
    mean_length = total_bases / total_reads if total_reads else 0.0

    q20_rate: Optional[float] = None
    q30_rate: Optional[float] = None
    mean_quality: Optional[float] = None
    per_pos: List[float] = []
    if has_quality and total_bases > 0:
        q20_rate = q20_bases / total_bases
        q30_rate = q30_bases / total_bases
        mean_quality = qual_sum / total_bases
        per_pos = [s / c for s, c in zip(pos_sums, pos_counts) if c > 0]

    passed_reads: Optional[int] = None
    failed_reads: Optional[int] = None
    passed_bases: Optional[int] = None
    failed_by_reason: dict[str, int] = {}
    if outcomes is not None:
        passed_reads = sum(1 for o in outcomes if o.passed)
        failed_reads = sum(1 for o in outcomes if not o.passed)
        passed_bases = sum(o.record.length for o in outcomes if o.passed)
        counter = Counter(o.reason for o in outcomes if not o.passed and o.reason)
        failed_by_reason = dict(sorted(counter.items()))

    return QCSummary(
        format=fmt,
        total_reads=total_reads,
        total_bases=total_bases,
        gc_content=gc_content,
        n_rate=n_rate,
        min_length=min(lengths),
        max_length=max(lengths),
        mean_length=mean_length,
        q20_rate=q20_rate,
        q30_rate=q30_rate,
        mean_quality=mean_quality,
        per_position_mean_qual=per_pos,
        passed_reads=passed_reads,
        failed_reads=failed_reads,
        passed_bases=passed_bases,
        failed_by_reason=failed_by_reason,
    )


def render_markdown_report(summary: QCSummary, title: str = "Sequence QC Summary") -> str:
    """Render a QCSummary as a concise Markdown report."""
    lines = [
        f"# {title}",
        "",
        "| Metric | Value |",
        "| --- | --- |",
        f"| Format | `{summary.format}` |",
        f"| Total reads | {summary.total_reads} |",
        f"| Total bases | {summary.total_bases} |",
        f"| Length (min / mean / max) | {summary.min_length} / {summary.mean_length:.2f} / {summary.max_length} |",
        f"| GC content | {summary.gc_content * 100:.2f}% |",
        f"| N base rate | {summary.n_rate * 100:.2f}% |",
    ]
    if summary.mean_quality is not None:
        lines.append(f"| Mean Phred quality | {summary.mean_quality:.2f} |")
    if summary.q20_rate is not None:
        lines.append(f"| Q20 base rate | {summary.q20_rate * 100:.2f}% |")
    if summary.q30_rate is not None:
        lines.append(f"| Q30 base rate | {summary.q30_rate * 100:.2f}% |")

    if summary.passed_reads is not None and summary.failed_reads is not None:
        lines.extend(
            [
                "",
                "## Filtering Summary",
                "",
                f"- **Passed reads**: {summary.passed_reads} ({summary.passed_bases or 0} bases)",
                f"- **Failed reads**: {summary.failed_reads}",
            ]
        )
        for reason, count in summary.failed_by_reason.items():
            lines.append(f"  - `{reason}`: {count}")

    return "\n".join(lines) + "\n"
