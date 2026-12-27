"""The restricted label permutations describe exchangeability within blocks."""

import unittest
from collections import Counter

import numpy as np

from benchmarks.black_tetra import blocks, permutations
from benchmarks.fish_screen import RECORDED, comparisons


class BlackTetra(unittest.TestCase):
    def test_pc_sign_and_ties_do_not_move_fish_between_blocks(self):
        scores = np.array([-4, -2, 1, 1, 2, 3, 4.0])
        names = list("abcdefg")
        ordered = blocks(scores, names, 3)
        self.assertEqual(ordered, [[0, 1, 2], [3, 4, 5], [6]])
        self.assertEqual(ordered, blocks(-scores, names, 3))
        with self.assertRaisesRegex(ValueError, "invalid"):
            blocks([1, float("nan")], ["X", "Y"])

    def test_block_counts_and_number_of_possible_label_vectors(self):
        groups = np.array(list("MMFMFFM"))
        strata = [[0, 1, 2], [3, 4], [5, 6]]
        rows = list(permutations(groups, strata))
        self.assertEqual(len(rows), RECORDED)
        self.assertEqual(groups.tolist(), list("MMFMFFM"))
        self.assertGreater(len({tuple(labels) for _, labels, _ in rows}), 1)
        for _, labels, count in rows:
            self.assertEqual(count, 3 * 2 * 2)
            for b in strata:
                self.assertEqual(Counter(groups[b]), Counter(labels[b]))

    def test_free_permutations_match_the_nine_species_comparison(self):
        groups = np.array(list("MMFMFFMMFFM"))
        free = comparisons(groups)
        for k, labels, _ in permutations(groups, [list(range(len(groups)))]):
            self.assertEqual(labels.tolist(), free[k].tolist())

    def test_the_partition_must_allow_an_exchange(self):
        groups = np.array(list("MMFF"))
        for strata, error in [
            ([[0, 1], [2, 3]], "no exchange"),
            ([[0, 1], [1, 3]], "partition"),
            ([[0, 1, 2]], "partition"),
        ]:
            with self.assertRaisesRegex(ValueError, error):
                list(permutations(groups, strata))
