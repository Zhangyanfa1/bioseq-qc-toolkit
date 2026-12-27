"""Streaming parsers and writers for FASTA and FASTQ sequence files."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Iterable, Iterator, List, TextIO, Union

from .models import FormatError, SequenceRecord

PathLike = Union[str, Path]


def _open_text_read(path: PathLike) -> TextIO:
    p = Path(path)
    if p.suffix.lower() == ".gz":
        return gzip.open(p, mode="rt", encoding="utf-8")
    return p.open(mode="r", encoding="utf-8")


def _open_text_write(path: PathLike) -> TextIO:
    p = Path(path)
    if p.suffix.lower() == ".gz":
        return gzip.open(p, mode="wt", encoding="utf-8")
    return p.open(mode="w", encoding="utf-8")


def detect_format(path: PathLike) -> str:
    """Detect whether a sequence file is FASTA or FASTQ from extension or first line."""
    p = Path(path)
    suffixes = [s.lower() for s in p.suffixes if s.lower() != ".gz"]
    if suffixes:
        last = suffixes[-1]
        if last in {".fa", ".fasta", ".fna", ".ffn", ".faa"}:
            return "fasta"
        if last in {".fq", ".fastq"}:
            return "fastq"

    with _open_text_read(p) as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                return "fasta"
            if stripped.startswith("@"):
                return "fastq"
            raise FormatError(f"Cannot detect sequence format from line: {stripped!r}")
    raise FormatError(f"File {str(p)!r} is empty; cannot detect format.")


def _split_header(raw_header: str) -> tuple[str, str]:
    parts = raw_header.strip().split(None, 1)
    if not parts or not parts[0]:
        raise FormatError("Encountered empty sequence header.")
    rec_id = parts[0]
    desc = parts[1] if len(parts) > 1 else ""
    return rec_id, desc


def iter_fasta(handle: Iterable[str]) -> Iterator[SequenceRecord]:
    """Yield SequenceRecord entries from a multi-line FASTA text stream."""
    current_id: str | None = None
    current_desc = ""
    seq_chunks: List[str] = []

    for line_no, raw_line in enumerate(handle, start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id is not None:
                if not seq_chunks:
                    raise FormatError(f"FASTA record {current_id!r} has an empty sequence.")
                yield SequenceRecord(
                    id=current_id,
                    description=current_desc,
                    sequence="".join(seq_chunks),
                    format="fasta",
                )
            current_id, current_desc = _split_header(line[1:])
            seq_chunks = []
        else:
            if current_id is None:
                raise FormatError(
                    f"Line {line_no}: expected '>' header before sequence data."
                )
            seq_chunks.append(line.replace(" ", ""))

    if current_id is not None:
        if not seq_chunks:
            raise FormatError(f"FASTA record {current_id!r} has an empty sequence.")
        yield SequenceRecord(
            id=current_id,
            description=current_desc,
            sequence="".join(seq_chunks),
            format="fasta",
        )


def iter_fastq(handle: Iterable[str]) -> Iterator[SequenceRecord]:
    """Yield SequenceRecord entries from a standard 4-line FASTQ text stream."""
    iterator = iter(handle)
    record_idx = 0

    while True:
        # Skip blank lines between records
        header_line = ""
        for line in iterator:
            stripped = line.strip()
            if stripped:
                header_line = stripped
                break
        if not header_line:
            break

        record_idx += 1
        if not header_line.startswith("@"):
            raise FormatError(
                f"FASTQ record {record_idx}: header must start with '@', got {header_line!r}."
            )
        rec_id, desc = _split_header(header_line[1:])

        try:
            seq_line = next(iterator).strip()
            plus_line = next(iterator).strip()
            qual_line = next(iterator).strip()
        except StopIteration as exc:
            raise FormatError(
                f"FASTQ record {rec_id!r} is truncated (expected 4 lines per record)."
            ) from exc

        if not plus_line.startswith("+"):
            raise FormatError(
                f"FASTQ record {rec_id!r}: third line must start with '+', got {plus_line!r}."
            )
        if not seq_line:
            raise FormatError(f"FASTQ record {rec_id!r}: sequence line must not be empty.")
        if len(seq_line) != len(qual_line):
            raise FormatError(
                f"FASTQ record {rec_id!r}: sequence length ({len(seq_line)}) "
                f"does not match quality length ({len(qual_line)})."
            )

        yield SequenceRecord(
            id=rec_id,
            description=desc,
            sequence=seq_line,
            quality=qual_line,
            format="fastq",
        )


def iter_records(path: PathLike, fmt: str = "auto") -> Iterator[SequenceRecord]:
    """Stream SequenceRecord objects from a FASTA/FASTQ file (supports .gz)."""
    resolved_fmt = detect_format(path) if fmt == "auto" else fmt.lower()
    if resolved_fmt not in {"fasta", "fastq"}:
        raise FormatError(f"Unsupported format: {fmt!r}. Expected 'auto', 'fasta', or 'fastq'.")

    with _open_text_read(path) as handle:
        if resolved_fmt == "fasta":
            yield from iter_fasta(handle)
        else:
            yield from iter_fastq(handle)


def read_records(path: PathLike, fmt: str = "auto") -> List[SequenceRecord]:
    """Read all SequenceRecord objects from a file into a list."""
    return list(iter_records(path, fmt=fmt))


def format_record(record: SequenceRecord, line_width: int = 80) -> str:
    """Serialize a single SequenceRecord to FASTA or FASTQ text."""
    if record.format == "fastq":
        if record.quality is None:
            raise FormatError(f"Cannot serialize FASTQ record {record.id!r} without quality.")
        return f"@{record.header}\n{record.sequence}\n+\n{record.quality}\n"

    seq = record.sequence
    if line_width > 0 and len(seq) > line_width:
        wrapped = "\n".join(seq[i : i + line_width] for i in range(0, len(seq), line_width))
    else:
        wrapped = seq
    return f">{record.header}\n{wrapped}\n"


def write_records(
    records: Iterable[SequenceRecord],
    path: PathLike,
    line_width: int = 80,
) -> int:
    """Write sequence records to disk (supports .gz). Returns number of written records."""
    count = 0
    with _open_text_write(path) as handle:
        for record in records:
            handle.write(format_record(record, line_width=line_width))
            count += 1
    return count
