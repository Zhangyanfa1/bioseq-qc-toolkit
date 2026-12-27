"""Tests for Phred conversion, quality trimming, adapter clipping, and filtering."""

from __future__ import annotations

import unittest

from bioseq_qc.metrics import compute_qc_summary, render_markdown_report
from bioseq_qc.models import FormatError, SequenceRecord, TrimConfig
from bioseq_qc.trimming import (
    ascii_to_phred,
    clip_adapter_3p,
    filter_record,
    filter_records,
    phred_to_ascii,
    trim_quality_ends,
)


class TestTrimmingAndMetrics(unittest.TestCase):
    def test_phred_roundtrip(self) -> None:
        scores = [0, 2, 10, 20, 30, 40]
        encoded = phred_to_ascii(scores)
        self.assertEqual(ascii_to_phred(encoded), scores)
        with self.assertRaises(FormatError):
            ascii_to_phred(" ")

    def test_clip_adapter_embedded_and_overlap(self) -> None:
        adp = "AGATCGGAAGAGC"
        rec_embedded = SequenceRecord(
            id="emb",
            sequence="ACGTACGTACGT" + adp + "TTTT",
            quality="I" * (12 + len(adp) + 4),
            format="fastq",
        )
        trimmed, removed = clip_adapter_3p(rec_embedded, adp)
        self.assertEqual(trimmed.sequence, "ACGTACGTACGT")
        self.assertEqual(removed, len(adp) + 4)

        rec_overlap = SequenceRecord(
            id="ov",
            sequence="ACGTACGTACGT" + adp[:9],
            quality="I" * 21,
            format="fastq",
        )
        trimmed_ov, removed_ov = clip_adapter_3p(rec_overlap, adp, min_overlap=8, max_mismatches=0)
        self.assertEqual(trimmed_ov.sequence, "ACGTACGTACGT")
        self.assertEqual(removed_ov, 9)

    def test_clip_adapter_with_mismatch_tolerance(self) -> None:
        adp = "AGATCGGAAGAGC"
        mutated = "AGATCGTAAGAGC"  # 1 mismatch
        rec = SequenceRecord(
            id="mm",
            sequence="ACGTTGCATGCA" + mutated,
            quality="I" * (12 + len(mutated)),
            format="fastq",
        )
        trimmed, removed = clip_adapter_3p(rec, adp, max_mismatches=1)
        self.assertEqual(trimmed.sequence, "ACGTTGCATGCA")
        self.assertEqual(removed, len(mutated))

        untouched, removed0 = clip_adapter_3p(rec, adp, max_mismatches=0)
        self.assertEqual(untouched.sequence, rec.sequence)
        self.assertEqual(removed0, 0)

    def test_trim_quality_ends(self) -> None:
        rec = SequenceRecord(
            id="tail",
            sequence="AAACCCGGGTTT",
            quality="##IIIIII####",
            format="fastq",
        )
        trimmed, removed = trim_quality_ends(rec, min_qual=15)
        self.assertEqual(trimmed.sequence, "ACCCGG")
        self.assertEqual(trimmed.quality, "IIIIII")
        self.assertEqual(removed, 6)

    def test_filter_reasons_and_qc_summary(self) -> None:
        cfg = TrimConfig(min_length=10, min_avg_qual=20.0, trim_end_qual=15, max_n_fraction=0.1)
        recs = [
            SequenceRecord(id="ok", sequence="ATGCGTACGTAC", quality="I" * 12, format="fastq"),
            SequenceRecord(id="short", sequence="ATGCGT", quality="I" * 6, format="fastq"),
            SequenceRecord(id="highn", sequence="ATGCNNNNNCGT", quality="I" * 12, format="fastq"),
            SequenceRecord(id="lowq", sequence="ATGCGTACGTAC", quality="0" * 12, format="fastq"),
        ]
        outcomes = filter_records(recs, cfg)
        self.assertTrue(outcomes[0].passed)
        self.assertEqual(outcomes[1].reason, "too_short")
        self.assertEqual(outcomes[2].reason, "high_n_content")
        self.assertEqual(outcomes[3].reason, "low_quality")

        summary = compute_qc_summary(recs, outcomes=outcomes)
        self.assertEqual(summary.total_reads, 4)
        self.assertEqual(summary.passed_reads, 1)
        self.assertEqual(summary.failed_reads, 3)
        self.assertEqual(summary.failed_by_reason, {"high_n_content": 1, "low_quality": 1, "too_short": 1})
        self.assertIsNotNone(summary.q20_rate)
        self.assertIsNotNone(summary.q30_rate)

        md = render_markdown_report(summary)
        self.assertIn("Filtering Summary", md)
        self.assertIn("low_quality", md)

    def test_filter_record_fasta_skips_quality_checks(self) -> None:
        rec = SequenceRecord(id="fa1", sequence="ATGCGTACGTACGTACGTACGT", format="fasta")
        outcome = filter_record(rec, TrimConfig(min_length=10, min_avg_qual=35.0, trim_end_qual=30))
        self.assertTrue(outcome.passed)
        self.assertEqual(outcome.quality_trimmed_bases, 0)


if __name__ == "__main__":
    unittest.main()
