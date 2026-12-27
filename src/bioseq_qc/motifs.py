"""IUPAC nucleotide motif scanning, reverse complement, and GC sliding windows."""

from __future__ import annotations

import re
from typing import Dict, Iterable, List, Tuple

from .models import MotifHit, SequenceRecord

IUPAC_REGEX: Dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[GC]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGTN]",
}

IUPAC_COMPLEMENT: str = str.maketrans(
    "ACGTRYMKSWBDHVNacgtrymkswbdhvnUu",
    "TGCAYRKMSWVHDBNtgcayrkmswvhdbnAa",
)


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of an IUPAC nucleotide sequence."""
    return sequence.translate(IUPAC_COMPLEMENT)[::-1]


def compile_iupac_pattern(pattern: str) -> re.Pattern[str]:
    """Compile an IUPAC motif string into a lookahead regex for overlapping hits."""
    cleaned = pattern.strip().upper()
    if not cleaned:
        raise ValueError("Motif pattern must not be empty.")

    parts: List[str] = []
    for ch in cleaned:
        if ch not in IUPAC_REGEX:
            raise ValueError(f"Unsupported IUPAC character {ch!r} in pattern {pattern!r}.")
        parts.append(IUPAC_REGEX[ch])

    expr = "".join(parts)
    return re.compile(f"(?=({expr}))")


def find_iupac_motifs(
    records: Iterable[SequenceRecord],
    pattern: str,
    both_strands: bool = False,
) -> List[MotifHit]:
    """Scan sequences for overlapping IUPAC motif matches (0-based half-open coords)."""
    normalized = pattern.strip().upper()
    fwd_regex = compile_iupac_pattern(normalized)
    rc_pattern = reverse_complement(normalized)
    rev_regex = compile_iupac_pattern(rc_pattern) if both_strands and rc_pattern != normalized else None

    hits: List[MotifHit] = []
    for record in records:
        seq_upper = record.sequence.upper().replace("U", "T")
        for match in fwd_regex.finditer(seq_upper):
            start = match.start()
            matched = match.group(1)
            hits.append(
                MotifHit(
                    record_id=record.id,
                    pattern=normalized,
                    start=start,
                    end=start + len(matched),
                    strand="+",
                    matched_sequence=matched,
                )
            )
        if rev_regex is not None:
            for match in rev_regex.finditer(seq_upper):
                start = match.start()
                matched = match.group(1)
                hits.append(
                    MotifHit(
                        record_id=record.id,
                        pattern=normalized,
                        start=start,
                        end=start + len(matched),
                        strand="-",
                        matched_sequence=matched,
                    )
                )
    return hits


def gc_sliding_window(
    sequence: str,
    window: int = 20,
    step: int = 5,
) -> List[Tuple[int, float]]:
    """Compute GC fraction across sliding windows as ``(start_pos, gc_fraction)`` tuples."""
    if window < 1:
        raise ValueError("window must be at least 1.")
    if step < 1:
        raise ValueError("step must be at least 1.")

    seq_upper = sequence.upper()
    if len(seq_upper) < window:
        if not seq_upper:
            return []
        gc = seq_upper.count("G") + seq_upper.count("C")
        return [(0, gc / len(seq_upper))]

    profile: List[Tuple[int, float]] = []
    for start in range(0, len(seq_upper) - window + 1, step):
        chunk = seq_upper[start : start + window]
        gc = chunk.count("G") + chunk.count("C")
        profile.append((start, gc / window))
    return profile
