"""Connect the nine screens to the independent depth and carriage runs."""

import csv
import unittest
from pathlib import Path

from benchmarks.fish_screen import LEVEL, RECORDED, SPECIES

RESULTS = Path(__file__).with_name("results")


def rows(stem):
    with (RESULTS / f"{stem}.tsv").open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class FishResults(unittest.TestCase):
    def setUp(self):
        raw = rows("fish_screen_runs")
        self.runs = {(r["species"], r["round"]): r for r in raw}
        self.assertEqual(len(self.runs), len(raw), "duplicate label set")
        rounds = {"recorded", *map(str, range(RECORDED))}
        self.assertEqual(set(self.runs), {(s, k) for s in SPECIES for k in rounds})

    def test_fixed_samples_and_correction_families(self):
        for (s, k), r in self.runs.items():
            with self.subTest(species=s, labels=k):
                baseline = self.runs[s, "recorded"]
                for col in ("males", "females", "unknown", "min_depth", "n_tested"):
                    self.assertEqual(r[col], baseline[col])
                self.assertEqual(r["n_tested"], r["signif_tests"])
                self.assertLessEqual(int(r["n_fitted"]), int(r["n_tested"]))
                self.assertEqual((r["signif"], r["signif_qualified"]), ("0", "0"))
                self.assertLessEqual(int(r["carriage_qualified"]), int(r["carriage"]))
        flagged = {key for key, r in self.runs.items() if int(r["carriage"])}
        self.assertEqual(
            flagged, {("ternetzi", "0"), ("ternetzi", "3"), ("vitreus", "recorded")}
        )
        self.assertEqual(
            sum(int(r["carriage_qualified"]) for r in self.runs.values()), 3
        )

    def test_only_the_tetra_gives_a_direction_and_it_reverses(self):
        directional = {
            key for key, r in self.runs.items() if r["sex_system"] != "undifferentiated"
        }
        self.assertEqual(directional, {("ternetzi", "recorded")})
        named = self.runs["ternetzi", "recorded"]
        self.assertEqual(named["opposite_depths"], "5,10")
        subset = [
            r
            for r in rows("black_tetra")
            if r["kind"] == "recorded" and r["depth"] == named["min_depth"]
        ]
        self.assertEqual(len(subset), 1)
        for col in (
            "fit_g1",
            "fit_g2",
            "sex_system",
            "depth_check",
            "n_g1_markers",
            "n_g2_markers",
            "opposite_depths",
        ):
            self.assertEqual(subset[0][col], named[col])

    def test_walleye_group_contrast_and_permutations(self):
        timing = {r["case"]: r for r in rows("walleye_carriage")}
        for case in ("recorded", "5", "8", "18"):
            screen = self.runs["vitreus", case]
            for col in (
                "n_tested",
                "n_fitted",
                "axes_explain",
                "excess",
                "carriage",
                "signif",
            ):
                self.assertEqual(timing[case][col], screen[col])
        markers = rows("walleye_hits")
        screen = self.runs["vitreus", "recorded"]
        self.assertEqual(len(markers), int(screen["carriage"]))
        qualified = [r for r in markers if float(r["corrected_p"]) <= LEVEL]
        self.assertEqual(len(qualified), int(screen["carriage_qualified"]))
        self.assertEqual(sorted(int(r["outside"]) for r in qualified), [9, 12, 12])
        for r in markers:
            self.assertEqual(r["main_m"], "0")
            self.assertLessEqual(int(r["main_f"]), 2)
            self.assertGreaterEqual(int(r["outside"]), 8)
        self.assertEqual(timing["largest"]["carriage"], "0")
        self.assertEqual(timing["largest"]["fish"], "65")

    def test_posterior_calls_are_not_corrected_hits(self):
        panel = [
            int(self.runs["albolineatus", str(i)]["posterior"]) for i in range(RECORDED)
        ]
        observed = int(self.runs["albolineatus", "recorded"]["posterior"])
        self.assertEqual(observed, 714)
        self.assertEqual(sum(n >= observed for n in panel), 8)
