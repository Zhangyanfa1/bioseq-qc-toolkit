"""Tests for FASTA/FASTQ parsers, writers, and validation."""

from __future__ import annotations

import gzip
import io
import tempfile
import unittest
from pathlib import Path

from bioseq_qc.models import FormatError, SequenceRecord
from bioseq_qc.parsers import detect_format, iter_fasta, iter_fastq, read_records, write_records


class TestParsers(unittest.TestCase):
    def test_iter_fasta_multiline(self) -> None:
        raw = ">s1 first desc\nATGC\nGCTA\n\n>s2\nNNNN\n"
        records = list(iter_fasta(io.StringIO(raw)))
        self.assertEqual(len(records), 2)
        self.assertEqual(records[0].id, "s1")
        self.assertEqual(records[0].description, "first desc")
        self.assertEqual(records[0].sequence, "ATGCGCTA")
        self.assertEqual(records[1].id, "s2")
        self.assertEqual(records[1].n_fraction, 1.0)

    def test_iter_fasta_errors(self) -> None:
        with self.assertRaises(FormatError):
            list(iter_fasta(io.StringIO("ATGCGCTA\n")))
        with self.assertRaises(FormatError):
            list(iter_fasta(io.StringIO(">empty\n>next\nACGT\n")))

    def test_iter_fastq_valid(self) -> None:
        raw = "@r1 lane1\nACGTACGT\n+\nIIIIIIII\n\n@r2\nTTTTGGGG\n+r2\nHHHHHHHH\n"
        records = list(iter_fastq(io.StringIO(raw)))
        self.assertEqual(len(records), 2)
        self.assertEqual(records[0].mean_quality, 40.0)
        self.assertEqual(records[1].gc_content, 0.5)

    def test_iter_fastq_errors(self) -> None:
        with self.assertRaises(FormatError):
            list(iter_fastq(io.StringIO(">wrong_sigil\nACGT\n+\nIIII\n")))
        with self.assertRaises(FormatError):
            list(iter_fastq(io.StringIO("@r1\nACGT\n-\nIIII\n")))
        with self.assertRaises(FormatError):
            list(iter_fastq(io.StringIO("@r1\nACGT\n+\nII\n")))
        with self.assertRaises(FormatError):
            list(iter_fastq(io.StringIO("@r1\nACGT\n+\n")))

    def test_gzip_roundtrip_and_format_detection(self) -> None:
        records = [
            SequenceRecord(id="g1", description="desc", sequence="ACGTACGT", quality="IIIIHHHH", format="fastq"),
            SequenceRecord(id="g2", sequence="GGGGCCCC", quality="FFFFFFFF", format="fastq"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            gz_path = Path(tmp) / "reads.fastq.gz"
            written = write_records(records, gz_path)
            self.assertEqual(written, 2)
            self.assertEqual(detect_format(gz_path), "fastq")
            loaded = read_records(gz_path)
            self.assertEqual(loaded, records)
            with gzip.open(gz_path, "rt", encoding="utf-8") as fh:
                self.assertTrue(fh.readline().startswith("@g1"))

    def test_detect_format_by_content_fallback(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "unknown.txt"
            p.write_text(">seqA\nACGT\n", encoding="utf-8")
            self.assertEqual(detect_format(p), "fasta")


if __name__ == "__main__":
    unittest.main()
