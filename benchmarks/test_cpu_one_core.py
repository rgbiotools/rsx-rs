"""The times of one CPU core in the manual against the raw measurements."""

from __future__ import annotations

import csv
import re
import statistics
import unittest
from pathlib import Path

ROOT = Path(__file__).parent
PAGE = ROOT.parent / "docs" / "orgmode" / "explanation" / "benchmarks.org"


class OneCoreTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rounds: dict[tuple[str, str], list[float]] = {}
        with (ROOT / "results" / "cpu_one_core.csv").open(newline="") as handle:
            for row in csv.DictReader(handle):
                key = (row["kernel"], row["code"])
                rounds.setdefault(key, []).append(float(row["seconds"]))
        cls.seconds = {key: statistics.median(times) for key, times in rounds.items()}
        cls.gpu = {}
        path = ROOT / "results" / "cuda_coverage_summary.tsv"
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                device = "A100" if "A100" in row["device"] else "RTX 5070"
                cls.gpu[device, row["kernel"], int(row["markers"])] = row
        cls.page = " ".join(PAGE.read_text().split())

    def test_table_of_the_three_tests(self):
        names = {"Chi-squared": "ChiSquared", "G-test": "GTest", "Fisher": "Fisher"}
        for name, kernel in names.items():
            a100 = self.gpu["A100", kernel, 50_000_000]
            rtx = self.gpu["RTX 5070", kernel, 50_000_000]
            times = [
                float(a100["cpu_median_s"]),
                self.seconds[kernel, "anew"],
                self.seconds[kernel, "rsx"],
                float(a100["cuda_median_s"]),
                float(rtx["cuda_median_s"]),
            ]
            row = " | ".join([name, *(f"{time:.3f} s" for time in times)])
            self.assertIn(f"| {row} |", self.page)

    def test_gain_over_every_marker_anew(self):
        gains = [
            self.seconds[kernel, "anew"]
            / float(self.gpu["A100", kernel, 50_000_000]["cuda_median_s"])
            for kernel in ["ChiSquared", "GTest", "Fisher"]
        ]
        text = "{:.0f} times as fast as one core for the chi-squared test, {:.0f} times"
        self.assertIn(text.format(*gains), self.page)
        self.assertIn(f"and {gains[2]:.0f} times for the test of Fisher", self.page)

    def test_fisher_with_and_without_the_table_of_factorials(self):
        before, today = (
            self.seconds["Fisher", code] for code in ["anew-0.2.7", "anew"]
        )
        self.assertEqual(round(before / today), 6)
        self.assertIn(f"{today:.0f} s in place of {before:.0f} s", self.page)

    def test_products_for_the_pca(self):
        for name, code in [("as in the figure", "anew"), ("as in =rsx pca=", "rsx")]:
            sparse, dense = (self.seconds[k, code] for k in ["SparseGram", "Gram"])
            self.assertIn(
                f"| One core, {name} | {sparse:.3f} s | {dense:.3f} s |", self.page
            )
        gains = []
        for device in ["A100", "RTX 5070"]:
            gpu = float(self.gpu[device, "Gram", 2_000_000]["cuda_median_s"])
            self.assertRegex(self.page, rf"{device} \| not measured \| {gpu:.3f} s")
            gains.append(self.seconds["Gram", "rsx"] / gpu)
        self.assertRegex(
            self.page,
            re.escape(f"the A100 is {gains[0]:.0f} times as fast as one core of")
            + rf".*RTX 5070 {gains[1]:.0f} times",
        )


if __name__ == "__main__":
    unittest.main()
