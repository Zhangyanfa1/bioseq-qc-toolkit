"""Tests for IUPAC motif scanning, reverse complement, and GC sliding windows."""

from __future__ import annotations

import unittest

from bioseq_qc.models import SequenceRecord
from bioseq_qc.motifs import find_iupac_motifs, gc_sliding_window, reverse_complement


class TestMotifs(unittest.TestCase):
    def test_reverse_complement_iupac(self) -> None:
        self.assertEqual(reverse_complement("ATGC"), "GCAT")
        self.assertEqual(reverse_complement("GANNTY"), "RANNTC")
        self.assertEqual(reverse_complement("GAATTC"), "GAATTC")

    def test_find_overlapping_and_both_strands(self) -> None:
        rec = SequenceRecord(id="s1", sequence="AAAAAAA", format="fasta")
        hits = find_iupac_motifs([rec], "AAA")
        self.assertEqual([h.start for h in hits], [0, 1, 2, 3, 4])

        # Non-palindromic motif: forward ATG and reverse CAT
        rec2 = SequenceRecord(id="s2", sequence="TTATGCCCATAA", format="fasta")
        fwd_only = find_iupac_motifs([rec2], "ATG", both_strands=False)
        self.assertEqual(len(fwd_only), 1)
        self.assertEqual(fwd_only[0].strand, "+")

        both = find_iupac_motifs([rec2], "ATG", both_strands=True)
        self.assertEqual(len(both), 2)
        self.assertEqual({h.strand for h in both}, {"+", "-"})

    def test_degenerate_iupac_pattern(self) -> None:
        rec = SequenceRecord(id="ebox", sequence="TTCATGTGGCACCTGAA", format="fasta")
        hits = find_iupac_motifs([rec], "CANNTG")
        self.assertEqual([h.matched_sequence for h in hits], ["CATGTG", "CACCTG"])

    def test_invalid_pattern_raises(self) -> None:
        with self.assertRaises(ValueError):
            find_iupac_motifs([], "")
        with self.assertRaises(ValueError):
            find_iupac_motifs([], "ACGTZ")

    def test_gc_sliding_window(self) -> None:
        profile = gc_sliding_window("GGGGAAAA", window=4, step=2)
        self.assertEqual(profile, [(0, 1.0), (2, 0.5), (4, 0.0)])
        self.assertEqual(gc_sliding_window("GC", window=10), [(0, 1.0)])
        self.assertEqual(gc_sliding_window("", window=4), [])


if __name__ == "__main__":
    unittest.main()
