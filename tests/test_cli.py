"""End-to-end tests for the bioseq-qc CLI."""

from __future__ import annotations

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

from bioseq_qc.cli import main

ROOT = Path(__file__).resolve().parent.parent
SAMPLE_FASTQ = ROOT / "examples" / "sample_reads.fastq"
SAMPLE_FASTA = ROOT / "examples" / "sample_targets.fasta"


class TestCLI(unittest.TestCase):
    def _run_cli(self, args: list[str]) -> tuple[int, str, str]:
        out = io.StringIO()
        err = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = main(args)
        return code, out.getvalue(), err.getvalue()

    def test_validate_command(self) -> None:
        code, out, err = self._run_cli(["validate", str(SAMPLE_FASTQ)])
        self.assertEqual(code, 0, err)
        self.assertIn("VALID (fastq): 12 record(s)", out)

    def test_stats_json_and_markdown(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            md_path = Path(tmp) / "summary.md"
            code, out, err = self._run_cli(
                ["stats", str(SAMPLE_FASTQ), "--json", "--markdown", str(md_path)]
            )
            self.assertEqual(code, 0, err)
            data = json.loads(out)
            self.assertEqual(data["total_reads"], 12)
            self.assertIsNotNone(data["q30_rate"])
            self.assertTrue(md_path.exists())
            self.assertIn("# QC Summary:", md_path.read_text(encoding="utf-8"))

    def test_filter_command(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out_fq = Path(tmp) / "cleaned.fastq"
            rep_json = Path(tmp) / "report.json"
            code, out, err = self._run_cli(
                [
                    "filter",
                    str(SAMPLE_FASTQ),
                    "-o",
                    str(out_fq),
                    "--adapter",
                    "AGATCGGAAGAGC",
                    "--min-overlap",
                    "8",
                    "--max-mismatches",
                    "1",
                    "--trim-qual",
                    "15",
                    "--min-qual",
                    "20",
                    "--min-len",
                    "20",
                    "--max-n",
                    "0.05",
                    "--report",
                    str(rep_json),
                ]
            )
            self.assertEqual(code, 0, err)
            payload = json.loads(out)
            self.assertEqual(payload["total_reads"], 12)
            self.assertGreater(payload["passed_reads"], 0)
            self.assertGreater(payload["adapter_trimmed_bases"], 0)
            self.assertGreater(payload["quality_trimmed_bases"], 0)
            self.assertIn("too_short", payload["failed_by_reason"])
            self.assertIn("high_n_content", payload["failed_by_reason"])
            self.assertIn("low_quality", payload["failed_by_reason"])
            self.assertTrue(out_fq.exists())
            self.assertTrue(rep_json.exists())

    def test_motif_command(self) -> None:
        code, out, err = self._run_cli(
            ["motif", str(SAMPLE_FASTA), "--pattern", "GAATTC", "--both-strands", "--json"]
        )
        self.assertEqual(code, 0, err)
        hits = json.loads(out)
        self.assertEqual(len(hits), 3)

    def test_missing_file_returns_nonzero(self) -> None:
        code, _, err = self._run_cli(["validate", str(ROOT / "examples" / "does_not_exist.fq")])
        self.assertEqual(code, 1)
        self.assertIn("error:", err)


if __name__ == "__main__":
    unittest.main()
