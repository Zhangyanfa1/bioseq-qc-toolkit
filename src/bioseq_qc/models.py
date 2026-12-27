"""Core data structures for FASTA/FASTQ records, trimming config, and QC summaries."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional


class FormatError(ValueError):
    """Raised when an input FASTA or FASTQ stream violates format rules."""


def _mean_phred_from_ascii(quality: str) -> float:
    """Compute mean Phred+33 quality score from an ASCII quality string."""
    if not quality:
        return 0.0
    total = sum(ord(ch) - 33 for ch in quality)
    return total / len(quality)


@dataclass(frozen=True)
class SequenceRecord:
    """A single biological sequence read from FASTA or FASTQ."""

    id: str
    sequence: str
    format: str = "fasta"
    description: str = ""
    quality: Optional[str] = None

    def __post_init__(self) -> None:
        if not self.id:
            raise FormatError("Sequence record id must not be empty.")
        if self.format not in {"fasta", "fastq"}:
            raise FormatError(f"Unsupported record format: {self.format!r}")
        if self.format == "fastq":
            if self.quality is None:
                raise FormatError(f"FASTQ record {self.id!r} is missing quality scores.")
            if len(self.quality) != len(self.sequence):
                raise FormatError(
                    f"FASTQ record {self.id!r} length mismatch: "
                    f"seq={len(self.sequence)}, qual={len(self.quality)}."
                )
        elif self.quality is not None and len(self.quality) != len(self.sequence):
            raise FormatError(
                f"Record {self.id!r} length mismatch: "
                f"seq={len(self.sequence)}, qual={len(self.quality)}."
            )

    @property
    def header(self) -> str:
        """Full header text without the leading '>' or '@' sigil."""
        return f"{self.id} {self.description}".strip()

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def gc_content(self) -> float:
        """Fraction of G/C bases (excluding ambiguous/N bases from numerator)."""
        if not self.sequence:
            return 0.0
        upper = self.sequence.upper()
        gc = upper.count("G") + upper.count("C")
        return gc / len(upper)

    @property
    def n_fraction(self) -> float:
        """Fraction of ambiguous 'N' bases."""
        if not self.sequence:
            return 0.0
        return self.sequence.upper().count("N") / len(self.sequence)

    @property
    def mean_quality(self) -> Optional[float]:
        """Mean Phred+33 score if quality scores are present."""
        if self.quality is None:
            return None
        return _mean_phred_from_ascii(self.quality)


@dataclass(frozen=True)
class TrimConfig:
    """Configuration options for adapter clipping, tail trimming, and filtering."""

    min_length: int = 20
    min_avg_qual: float = 20.0
    trim_end_qual: int = 15
    max_n_fraction: float = 0.05
    adapter_3p: Optional[str] = None
    adapter_min_overlap: int = 8
    adapter_max_mismatches: int = 1

    def __post_init__(self) -> None:
        if self.min_length < 0:
            raise ValueError("min_length must be non-negative.")
        if not (0.0 <= self.max_n_fraction <= 1.0):
            raise ValueError("max_n_fraction must be between 0.0 and 1.0.")
        if self.trim_end_qual < 0 or self.min_avg_qual < 0:
            raise ValueError("Quality thresholds must be non-negative.")
        if self.adapter_min_overlap < 1:
            raise ValueError("adapter_min_overlap must be at least 1.")
        if self.adapter_max_mismatches < 0:
            raise ValueError("adapter_max_mismatches must be non-negative.")


@dataclass(frozen=True)
class ReadFilterOutcome:
    """Result of running a single sequence record through the trimming/filter pipeline."""

    passed: bool
    record: SequenceRecord
    reason: Optional[str] = None
    adapter_trimmed_bases: int = 0
    quality_trimmed_bases: int = 0


@dataclass(frozen=True)
class MotifHit:
    """A single IUPAC motif occurrence inside a sequence record."""

    record_id: str
    pattern: str
    start: int
    end: int
    strand: str
    matched_sequence: str

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)


@dataclass(frozen=True)
class QCSummary:
    """Aggregate quality-control statistics for a set of sequence records."""

    format: str
    total_reads: int
    total_bases: int
    gc_content: float
    n_rate: float
    min_length: int
    max_length: int
    mean_length: float
    q20_rate: Optional[float] = None
    q30_rate: Optional[float] = None
    mean_quality: Optional[float] = None
    per_position_mean_qual: List[float] = field(default_factory=list)
    passed_reads: Optional[int] = None
    failed_reads: Optional[int] = None
    passed_bases: Optional[int] = None
    failed_by_reason: Dict[str, int] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, object]:
        return {
            "format": self.format,
            "total_reads": self.total_reads,
            "total_bases": self.total_bases,
            "gc_content": round(self.gc_content, 6),
            "n_rate": round(self.n_rate, 6),
            "min_length": self.min_length,
            "max_length": self.max_length,
            "mean_length": round(self.mean_length, 2),
            "q20_rate": None if self.q20_rate is None else round(self.q20_rate, 6),
            "q30_rate": None if self.q30_rate is None else round(self.q30_rate, 6),
            "mean_quality": None if self.mean_quality is None else round(self.mean_quality, 2),
            "per_position_mean_qual": [round(q, 2) for q in self.per_position_mean_qual],
            "passed_reads": self.passed_reads,
            "failed_reads": self.failed_reads,
            "passed_bases": self.passed_bases,
            "failed_by_reason": dict(self.failed_by_reason),
        }
