"""The simulation keeps its promises, and `signif` its error rate on tables without an effect.

The last class runs the program: `RSX_BIN` names it, `target/debug/rsx` is the default.
"""

import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import compare_sex_marker_methods as methods  # noqa: E402
import simulate_ground_truth as truth  # noqa: E402
from simulate_ground_truth import SCENARIOS, Design, replace, simulate  # noqa: E402

RSX = os.environ.get("RSX_BIN", str(HERE.parent / "target" / "debug" / "rsx"))


def small(**settings) -> Design:
    return Design(**{"fish": 10, "scale": 0.05, **settings})


def scenario(name: str, fish: int = 10, scale: float = 0.05) -> Design:
    return replace(SCENARIOS[name], scenario=name, fish=fish, scale=scale)


def in_class(sim: truth.Simulation, name: str) -> np.ndarray:
    """The copies of the markers of one class in each fish."""
    return sim.tags.copies[sim.labels() == name]


class Chromosomes(unittest.TestCase):
    def test_a_marker_of_the_y_is_in_every_male_and_no_female(self):
        sim = simulate(small(), 1)
        copies = in_class(sim, "all")
        self.assertGreater(len(copies), 0)
        np.testing.assert_array_equal(sim.fish.two_kinds, sim.fish.recorded == "M")
        np.testing.assert_array_equal(
            copies, np.tile(sim.fish.two_kinds, (len(copies), 1))
        )

    def test_penetrance_and_leak_are_shares_of_the_fish(self):
        sim = simulate(small(fish=100, scale=1.0), 1)
        two = sim.fish.two_kinds
        for name, (share, leak, _) in truth.CLASSES.items():
            carried = in_class(sim, name) > 0
            of_males = share + (1 - share) * (1 - (1 - leak) ** 0.5)
            self.assertAlmostEqual(carried[:, two].mean(), of_males, delta=0.02)
            self.assertAlmostEqual(carried[:, ~two].mean(), leak, delta=0.02)

    def test_females_have_the_w(self):
        sim = simulate(scenario("zw"), 1)
        np.testing.assert_array_equal(sim.fish.two_kinds, sim.fish.recorded == "F")
        self.assertTrue((in_class(sim, "all")[:, sim.fish.recorded == "F"] == 1).all())
        self.assertTrue((in_class(sim, "all")[:, sim.fish.recorded == "M"] == 0).all())

    def test_the_two_alleles_of_a_site_make_two_copies(self):
        tags = simulate(small(), 2).tags
        first = np.flatnonzero(~tags.second & (tags.pair >= 0))
        self.assertGreater(len(first), 0)
        np.testing.assert_array_equal(tags.pair[tags.pair[first]], first)
        self.assertTrue((tags.copies[first] + tags.copies[tags.pair[first]] == 2).all())
        self.assertIn("gametolog", tags.kind[tags.pair[first]])

    def test_a_type_of_the_y_carries_its_own_markers(self):
        sim = simulate(scenario("y_types", fish=30), 1)
        for t, name in enumerate(("type_a", "type_b", "type_c")):
            has = sim.fish.two_kinds & (sim.fish.y_type == t)
            copies = in_class(sim, name)
            np.testing.assert_array_equal(copies, np.tile(has, (len(copies), 1)))

    def test_a_wrong_label_leaves_the_chromosomes(self):
        sim = simulate(scenario("wrong_1_in_5"), 1)
        wrong = sim.fish.two_kinds != (sim.fish.recorded == "M")
        self.assertEqual(wrong[:10].sum(), 2)
        self.assertEqual(wrong[10:].sum(), 2)
        self.assertTrue((in_class(sim, "all") == sim.fish.two_kinds).all())

    def test_a_species_without_sex_chromosomes_has_no_markers_of_the_sex(self):
        sim = simulate(scenario("no_sex"), 1)
        self.assertEqual(set(sim.labels()), {"null"})
        x, y = sim.shares()
        np.testing.assert_array_equal(x, y)

    def test_brothers_share_more_than_strangers(self):
        sim = simulate(scenario("family_one", scale=0.2), 1)
        males = sim.tags.copies[sim.tags.kind == "snp"][:, :10].astype(float)
        females = sim.tags.copies[sim.tags.kind == "snp"][:, 10:].astype(float)

        def differ(copies: np.ndarray) -> float:
            pairs = np.triu_indices(copies.shape[1], 1)
            return np.abs(copies[:, pairs[0]] - copies[:, pairs[1]]).mean()

        # Full sibs share half of their alleles by descent
        self.assertAlmostEqual(differ(males) / differ(females), 0.6, delta=0.1)
        # All sons have the Y of the father
        carried = in_class(sim, "p60")[:, :10]
        self.assertTrue(((carried == 0).all(1) | (carried == 1).all(1)).all())

    def test_populations_differ_by_f_st(self):
        sim = simulate(replace(scenario("populations_skewed"), scale=1.0), 1)
        own = sim.loci.kind == "cut_site"
        p = sim.loci.on_x[own]
        mean = p.mean(1)
        between = ((p[:, 0] - p[:, 1]) ** 2 / 2).mean() / (mean * (1 - mean)).mean()
        self.assertAlmostEqual(between, truth.F_ST, delta=0.02)
        self.assertEqual((sim.fish.population[:10] == 0).sum(), 8)
        self.assertEqual((sim.fish.population[10:] == 0).sum(), 2)


class Reads(unittest.TestCase):
    def test_depth_is_the_median_of_a_tag_with_two_copies(self):
        for depth in (5.0, 40.0):
            sim = simulate(small(fish=30, depth=depth, scale=0.5), 1)
            reads = sim.tags.reads[sim.tags.kind == "shared"]
            self.assertAlmostEqual(np.median(reads) / depth, 1, delta=0.15)

    def test_a_library_loses_long_fragments(self):
        sim = simulate(small(fish=30, library="skewed", scale=0.5), 1)
        shared = sim.tags.kind == "shared"
        length = sim.loci.length[sim.tags.locus[shared]]
        reads = sim.tags.reads[shared] / sim.fish.size
        losing = sim.fish.library >= 2
        self.assertEqual(losing[:30].sum(), 24)
        self.assertEqual(losing[30:].sum(), 6)
        ratio = reads[:, losing].mean(1) / reads[:, ~losing].mean(1).clip(0.1)
        self.assertGreater(ratio[length < 200].mean(), 0.8)
        self.assertLess(ratio[length > 420].mean(), 0.1)

    def test_one_sex_can_be_shallow(self):
        sim = simulate(small(fish=50, library="shallow", scale=0.2), 1)
        total = sim.tags.reads.sum(0)
        self.assertAlmostEqual(total[:50].mean() / total[50:].mean(), 0.2, delta=0.05)

    def test_a_fish_without_the_tag_shows_stray_reads_only(self):
        tags = simulate(small(scale=0.5), 1).tags
        absent = (tags.copies == 0) & (tags.kind != "error")[:, None]
        self.assertLess(tags.reads[absent].mean(), 2 * truth.STRAY)


class Files(unittest.TestCase):
    def write(self, design: Design, seed: int) -> dict[str, str]:
        with tempfile.TemporaryDirectory() as folder:
            sim = simulate(design, seed)
            truth.write_table(sim, Path(folder))
            truth.write_truth(sim, Path(folder))
            return {path.name: path.read_text() for path in Path(folder).iterdir()}

    def test_a_seed_gives_the_same_files_again(self):
        design = small(scale=0.01)
        self.assertEqual(self.write(design, 3), self.write(design, 3))
        self.assertNotEqual(
            self.write(design, 3)["truth.tsv"], self.write(design, 4)["truth.tsv"]
        )

    def test_the_files_follow_the_format(self):
        files = self.write(scenario("separate_others"), 1)
        rows = {
            name: [line.split("\t") for line in text.splitlines() if line[0] != "#"]
            for name, text in files.items()
            if name.endswith(".tsv")
        }
        fish = [row[0] for row in rows["fish.tsv"][1:]]
        self.assertEqual(rows["markers.tsv"][0], ["id", "sequence", *fish])
        claimed = int(files["markers.tsv"].split("\n")[0].split(":")[1])
        self.assertEqual(len(rows["markers.tsv"]) - 1, claimed)
        self.assertEqual(len(rows["popmap.tsv"]), 20)
        self.assertEqual(len(fish), 60)
        header, *tags = rows["truth.tsv"]
        kinds = {row[header.index("kind")] for row in tags}
        self.assertLessEqual(
            {"shared", "snp", "cut_site", "limited", "gametolog"}, kinds
        )
        contigs = {row[0]: row for row in rows["contigs.tsv"][1:]}
        for row in tags:
            tag = dict(zip(header, row))
            self.assertEqual(len(tag["carriers"]), len(fish))
            if tag["kind"] == "limited":
                _, length, role, start, end = contigs[tag["contig"]]
                self.assertEqual(role, "sex")
                self.assertTrue(
                    int(start) <= int(tag["position"]) <= int(end) < int(length)
                )
                self.assertGreater(float(tag["copies_y"]), float(tag["copies_x"]))


class Counting(unittest.TestCase):
    def test_chance_to_hold_one_that_was_found(self):
        self.assertEqual(truth.one_of_few(0, 150), 0.0)
        self.assertEqual(truth.one_of_few(150, 150), 1.0)
        self.assertAlmostEqual(truth.one_of_few(15, 150), 0.66, delta=0.01)

    def test_summary_of_two_runs(self):
        row = {name: "" for name in [*truth.RUN, *truth.COUNTS, *truth.EXTRA]}
        row |= {"rule": "bonferroni", "of_class": "10", "region": "0", "near": "0"}
        runs = [
            row | {"found_all": "10", "false": "0", "tested": "100"},
            row | {"found_all": "0", "false": "4", "tested": "300"},
        ]
        (line,) = truth.summarise(runs)
        self.assertEqual(line["power_all"], "0.5000")
        self.assertEqual(line["any_all"], "0.5000")
        self.assertNotIn("power_p80", line)
        self.assertEqual(line["with_false"], "0.5000")
        self.assertEqual(line["false_share"], "0.5000")
        self.assertEqual(line["tested"], "200")

    def test_reliability_counts_the_truth_in_each_bin(self):
        label = np.array(["null", "all", "region", "null"])
        rows = truth.reliability({}, label, np.array([0.0, 0.95, 1.0, 0.05]))
        self.assertEqual([row["markers"] for row in rows], [1, 1, 0, 0, 1, 1])
        self.assertEqual([row["limited"] for row in rows], [0, 0, 0, 0, 1, 0])
        self.assertEqual([row["linked"] for row in rows], [0, 0, 0, 0, 1, 1])

    def test_planted_markers_have_the_reads_of_half_a_real_tag(self):
        rng = np.random.default_rng(1)
        reads = rng.poisson(40, (400, 30))
        male = np.arange(30) < 15
        table = methods.Table(
            np.arange(400),
            ["ACGT"] * 400,
            [f"f{i}" for i in range(30)],
            reads,
            male,
            ("M", "F"),
        )
        planted = methods.plant(table, male, rng).reads[400:]
        self.assertEqual(planted[:, ~male].sum(), 0)
        first = planted[: methods.PLANTED, male]
        self.assertAlmostEqual(first.mean(), 20, delta=1)
        self.assertAlmostEqual(
            (planted[-methods.PLANTED :, male] > 0).mean(), 0.6, delta=0.05
        )


class Commands(unittest.TestCase):
    """Runs of the program on small tables with fixed seeds."""

    def test_every_command_gives_a_row(self):
        runs, stated = truth.score(small(fish=15), 1, RSX, 2)
        self.assertEqual({row["command"] for row in runs}, set(truth.COMMANDS))
        for row in runs:
            self.assertLessEqual(row["found_all"], row["of_class"])
            if row["command"] == "carriage":
                self.assertEqual(row["found_all"], row["of_class"])
        tested = {
            row["min_depth"]: int(row["tested"])
            for row in runs
            if row["rule"] == "posterior"
        }
        for d, n in tested.items():
            own = [row for row in stated if row["min_depth"] == d]
            self.assertEqual(sum(row["markers"] for row in own), n)

    def test_bonferroni_keeps_its_level_without_a_library_effect(self):
        """Of 40 tables, 5% may have a false hit. Seven or more have a chance of 0.3%."""
        with_false, found = 0, 0
        for seed in range(1, 41):
            sim = simulate(small(fish=20), seed)
            label = sim.labels()
            with tempfile.TemporaryDirectory() as folder:
                truth.write_table(sim, Path(folder))
                (_, hits, _) = truth.calls(
                    RSX, 2, Path(folder), 1, commands=("signif",)
                )[0]["signif", "bonferroni"]
            with_false += (label[hits] == "null").any()
            found += (label[hits] == "all").sum()
        self.assertLess(with_false, 7)
        self.assertGreater(found, 0.9 * 40 * round(truth.OF_CLASS * 0.05))

    def test_a_library_for_each_sex_gives_false_hits(self):
        """The simulation shows the failure that it is made to show."""
        runs, _ = truth.score(small(fish=20, library="separate"), 1, RSX, 2)
        of = {(row["command"], row["rule"], row["min_depth"]): row for row in runs}
        self.assertGreater(of["signif", "bonferroni", 5]["false"], 20)
        self.assertEqual(of["cmh", "fdr", 5]["note"], "no stratum with both sexes")

    def test_a_group_of_ten_cannot_pass_with_many_markers(self):
        rows = {
            (r["fish"], r["share"], r["test"]): r["most_markers"]
            for r in truth.limits(RSX)
        }
        self.assertLess(rows[10, 1.0, "chisq"], 1000)
        self.assertGreater(rows[20, 1.0, "chisq"], 1_000_000)


if __name__ == "__main__":
    unittest.main()
