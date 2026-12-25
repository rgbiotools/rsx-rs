"""The small panels of the manual page on statistics against the raw answers."""

from __future__ import annotations

import csv
import re
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from sexcheck_panel_size import (
    COLUMNS,
    RESULTS,
    SIZES,
    count_systems,
    draw_panel,
    panels,
    read_popmap,
    read_system,
)

PAGE = RESULTS.parents[2] / "docs" / "orgmode" / "explanation" / "statistics.org"
MALES = [f"M{number:02}" for number in range(28)]
FEMALES = [f"F{number:02}" for number in range(15)]


class PanelTests(unittest.TestCase):
    def test_random_labels_use_males_only(self):
        first, second = draw_panel(MALES, FEMALES, "random", 14, "tench 14 0")
        self.assertEqual(sorted(first + second), MALES)

    def test_right_labels_keep_the_sexes_apart(self):
        first, second = draw_panel(MALES, FEMALES, "right", 6, "tench 6 0")
        self.assertEqual((len(set(first)), len(set(second))), (6, 6))
        self.assertTrue(set(first) <= set(MALES) and set(second) <= set(FEMALES))

    def test_the_seed_and_the_number_of_the_draw_fix_the_panel(self):
        panel = draw_panel(MALES, FEMALES, "right", 6, "tench 6 0")
        self.assertEqual(panel, draw_panel(MALES, FEMALES, "right", 6, "tench 6 0"))
        self.assertNotEqual(panel, draw_panel(MALES, FEMALES, "right", 6, "tench 6 1"))
        self.assertEqual(len(list(panels(MALES, FEMALES, 2, "tench"))), 2 * 15)

    def test_a_table_with_too_few_individuals_is_refused(self):
        with self.assertRaisesRegex(ValueError, "random"):
            list(panels(MALES[:20], FEMALES, 1, "tench"))

    def test_files(self):
        with tempfile.TemporaryDirectory() as folder:
            popmap, output = Path(folder) / "popmap.tsv", Path(folder) / "sexcheck.tsv"
            popmap.write_text("b\tmale\na\tmale\nc\tfemale\n")
            output.write_text("#source:rsx-sexcheck;sex_system:XY;pi_g1:0.1\nSample\n")
            names = read_popmap(popmap, ("male", "female"))
            self.assertEqual(names, (["a", "b"], ["c"]))
            self.assertEqual(read_system(output)["sex_system"], "XY")
            with self.assertRaisesRegex(ValueError, "no individuals"):
                read_popmap(popmap, ("M", "F"))


class PageTests(unittest.TestCase):
    """The numbers of the page are those of the shipped answers."""

    @classmethod
    def setUpClass(cls):
        with RESULTS.open(newline="") as handle:
            cls.rows = list(csv.DictReader(handle))
        cls.counts = count_systems(cls.rows)
        cls.page = " ".join(PAGE.read_text().split())

    def test_every_size_has_200_panels(self):
        self.assertEqual(list(self.rows[0]), COLUMNS)
        expected = [(labels, size) for labels in SIZES for size in SIZES[labels]]
        self.assertEqual(list(self.counts), expected)
        self.assertEqual({sum(c.values()) for c in self.counts.values()}, {200})

    def test_random_labels(self):
        found = sum(
            (count for (labels, _), count in self.counts.items() if labels == "random"),
            Counter(),
        )
        self.assertEqual(found.total(), 1400)
        wrong = found["XY"] + found["ZW"]
        self.assertEqual(wrong, 1400 - found["undifferentiated"])
        self.assertIn(f"in {wrong} of the 1,400 panels", self.page)

    def test_right_labels(self):
        # A row of the page has one or more sizes, such as "3 + 3, 4 + 4 or 5 + 5"
        shown = {}
        for line in PAGE.read_text().splitlines():
            cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
            sizes = re.findall(r"(\d+) \+ \1\b", cells[0])
            if line.strip().startswith("|") and sizes:
                for size in sizes:
                    shown[int(size)] = [int(cell) for cell in cells[1:]]
        counted = {}
        for (labels, size), count in self.counts.items():
            if labels == "right":
                other = 200 - count["XY"] - count["undifferentiated"]
                counted[size] = [count["XY"], count["undifferentiated"], other]
        self.assertEqual(shown, counted)

    def test_markers_of_females_in_the_panels_called_zw(self):
        markers = sorted(
            int(row["n_g2_markers"])
            for row in self.rows
            if (row["labels"], row["per_group"], row["system"]) == ("right", "12", "ZW")
        )
        self.assertEqual(len(markers), 3)
        self.assertIn(f"shared {markers[0]} to {markers[-1]} markers", self.page)


if __name__ == "__main__":
    unittest.main()
