"""Phred+33 quality utilities, end trimming, 3' adapter clipping, and read filtering."""

from __future__ import annotations

from typing import Iterable, List, Optional, Tuple

from .models import FormatError, ReadFilterOutcome, SequenceRecord, TrimConfig


def ascii_to_phred(quality: str, offset: int = 33) -> List[int]:
    """Convert an ASCII Phred quality string into integer scores."""
    scores: List[int] = []
    for ch in quality:
        score = ord(ch) - offset
        if score < 0 or score > 93:
            raise FormatError(
                f"Quality character {ch!r} (ASCII {ord(ch)}) is outside valid Phred+{offset} range."
            )
        scores.append(score)
    return scores


def phred_to_ascii(scores: Iterable[int], offset: int = 33) -> str:
    """Convert integer Phred quality scores into an ASCII string."""
    chars: List[str] = []
    for score in scores:
        if score < 0 or score > 93:
            raise ValueError(f"Phred score {score} is out of valid range [0, 93].")
        chars.append(chr(score + offset))
    return "".join(chars)


def _count_mismatches(a: str, b: str, limit: int) -> int:
    mismatches = 0
    for ca, cb in zip(a, b):
        if ca != cb:
            mismatches += 1
            if mismatches > limit:
                return mismatches
    return mismatches


def clip_adapter_3p(
    record: SequenceRecord,
    adapter: str,
    min_overlap: int = 8,
    max_mismatches: int = 1,
) -> Tuple[SequenceRecord, int]:
    """Clip a 3' adapter sequence if present internally or as a suffix-prefix overlap.

    Returns ``(trimmed_record, bases_removed)``.
    """
    if not adapter:
        return record, 0

    seq_upper = record.sequence.upper()
    adp_upper = adapter.upper()
    seq_len = len(seq_upper)
    adp_len = len(adp_upper)

    # 1. Search for full adapter embedded inside the read (choose leftmost hit).
    best_pos: Optional[int] = None
    if seq_len >= adp_len:
        for pos in range(0, seq_len - adp_len + 1):
            if _count_mismatches(seq_upper[pos : pos + adp_len], adp_upper, max_mismatches) <= max_mismatches:
                best_pos = pos
                break

    # 2. Otherwise search for a 3' read suffix matching a 5' adapter prefix.
    if best_pos is None:
        max_ov = min(seq_len, adp_len - 1)
        for ov in range(max_ov, min_overlap - 1, -1):
            if _count_mismatches(seq_upper[seq_len - ov :], adp_upper[:ov], max_mismatches) <= max_mismatches:
                best_pos = seq_len - ov
                break

    if best_pos is None:
        return record, 0

    removed = seq_len - best_pos
    new_seq = record.sequence[:best_pos]
    new_qual = None if record.quality is None else record.quality[:best_pos]
    return (
        SequenceRecord(
            id=record.id,
            description=record.description,
            sequence=new_seq,
            quality=new_qual,
            format=record.format,
        ),
        removed,
    )


def trim_quality_ends(record: SequenceRecord, min_qual: int) -> Tuple[SequenceRecord, int]:
    """Trim low-quality bases from both 5' and 3' ends below ``min_qual``.

    For FASTA records without quality scores, returns the record unchanged.
    """
    if record.quality is None or min_qual <= 0 or not record.sequence:
        return record, 0

    scores = ascii_to_phred(record.quality)
    start = 0
    end = len(scores)

    while start < end and scores[start] < min_qual:
        start += 1
    while end > start and scores[end - 1] < min_qual:
        end -= 1

    removed = len(scores) - (end - start)
    if removed == 0:
        return record, 0

    return (
        SequenceRecord(
            id=record.id,
            description=record.description,
            sequence=record.sequence[start:end],
            quality=record.quality[start:end],
            format=record.format,
        ),
        removed,
    )


def filter_record(record: SequenceRecord, config: TrimConfig) -> ReadFilterOutcome:
    """Apply adapter clipping, quality trimming, and read-level QC filters."""
    current = record
    adapter_removed = 0
    qual_removed = 0

    if config.adapter_3p:
        current, adapter_removed = clip_adapter_3p(
            current,
            adapter=config.adapter_3p,
            min_overlap=config.adapter_min_overlap,
            max_mismatches=config.adapter_max_mismatches,
        )

    if config.trim_end_qual > 0 and current.quality is not None:
        current, qual_removed = trim_quality_ends(current, min_qual=config.trim_end_qual)

    if current.length < config.min_length:
        return ReadFilterOutcome(
            passed=False,
            record=current,
            reason="too_short",
            adapter_trimmed_bases=adapter_removed,
            quality_trimmed_bases=qual_removed,
        )

    if current.n_fraction > config.max_n_fraction:
        return ReadFilterOutcome(
            passed=False,
            record=current,
            reason="high_n_content",
            adapter_trimmed_bases=adapter_removed,
            quality_trimmed_bases=qual_removed,
        )

    if current.mean_quality is not None and current.mean_quality < config.min_avg_qual:
        return ReadFilterOutcome(
            passed=False,
            record=current,
            reason="low_quality",
            adapter_trimmed_bases=adapter_removed,
            quality_trimmed_bases=qual_removed,
        )

    return ReadFilterOutcome(
        passed=True,
        record=current,
        reason=None,
        adapter_trimmed_bases=adapter_removed,
        quality_trimmed_bases=qual_removed,
    )


def filter_records(
    records: Iterable[SequenceRecord],
    config: TrimConfig,
) -> List[ReadFilterOutcome]:
    """Run ``filter_record`` across an iterable of records."""
    return [filter_record(record, config) for record in records]
