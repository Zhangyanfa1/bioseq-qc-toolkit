"""bioseq-qc-toolkit: zero-dependency FASTA/FASTQ quality control toolkit."""

from .metrics import compute_qc_summary, render_markdown_report
from .models import (
    FormatError,
    MotifHit,
    QCSummary,
    ReadFilterOutcome,
    SequenceRecord,
    TrimConfig,
)
from .motifs import find_iupac_motifs, gc_sliding_window, reverse_complement
from .parsers import detect_format, iter_records, read_records, write_records
from .trimming import (
    ascii_to_phred,
    clip_adapter_3p,
    filter_record,
    filter_records,
    phred_to_ascii,
    trim_quality_ends,
)

__version__ = "0.1.0"

__all__ = [
    "__version__",
    "FormatError",
    "MotifHit",
    "QCSummary",
    "ReadFilterOutcome",
    "SequenceRecord",
    "TrimConfig",
    "ascii_to_phred",
    "clip_adapter_3p",
    "compute_qc_summary",
    "detect_format",
    "filter_record",
    "filter_records",
    "find_iupac_motifs",
    "gc_sliding_window",
    "iter_records",
    "phred_to_ascii",
    "read_records",
    "render_markdown_report",
    "reverse_complement",
    "trim_quality_ends",
    "write_records",
]
