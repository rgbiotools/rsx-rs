"""Verify how the nine fish screens count and permute labels."""

import tempfile
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

from benchmarks.fish_screen import LEVEL, RECORDED, comparisons, hits, panel


class FishScreen(unittest.TestCase):
    def test_permutations_keep_unlabelled_fish_in_place(self):
        labels = np.array(list("MFMMMNFNNMFFFMMF"))
        runs = comparisons(labels)
        self.assertEqual(len(runs), 21)
        self.assertEqual(runs[RECORDED].tolist(), labels.tolist())
        self.assertNotEqual(runs[1].tolist(), runs[0].tolist())
        for values in runs.values():
            self.assertEqual(Counter(values), Counter(labels))
            self.assertTrue(np.array_equal(values == "N", labels == "N"))

    def test_read_labels_in_table_order_and_reject_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            table, pop = Path(tmp) / "markers", Path(tmp) / "groups"
            table.write_text("#count:0\nid\tsequence\tc\ta\tb\n")
            rows = "a\tF\nb\tM\nc\tN\n"
            pop.write_text(rows)
            names, labels = panel(table, pop)
            self.assertEqual(names, ["c", "a", "b"])
            self.assertEqual(labels.tolist(), ["N", "F", "M"])
            pop.write_text(rows + "a\tM\n")
            with self.assertRaisesRegex(ValueError, "one label"):
                panel(table, pop)

    def test_count_each_command_flag_and_correct_for_all_eighteen_looks(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "hits"
            for flag in ("Signif", "Strict_Call"):
                path.write_text(
                    f"CorrectedP\t{flag}\n{LEVEL}\tTrue\n0.006\ttrue\n1\tfalse\n"
                )
                self.assertEqual(hits(path, flag)[1:], (2, 1))
            path.write_text("CorrectedP\tSignif\nnan\tTrue\n")
            with self.assertRaisesRegex(ValueError, "corrected"):
                hits(path, "Signif")
            path.write_text("CorrectedP\tSignif\n0.001\tNA\n")
            with self.assertRaisesRegex(ValueError, "flag"):
                hits(path, "Signif")
