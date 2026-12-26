"""The simulation keeps its promises, and `signif` its error rate on tables without an effect.

The last class runs the program: `RSX_BIN` names it, `target/debug/rsx` is the default.
"""

import math
import os
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import compare_sex_marker_methods as methods  # noqa: E402
import plot_ground_truth as plots  # noqa: E402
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
        self.assertLess(tags.reads[tags.copies == 0].mean(), 2 * truth.STRAY)

    def test_tags_of_a_single_fish(self):
        sim = simulate(small(fish=30, depth=20.0, scale=0.2), 1)
        singles = sim.singles
        self.assertEqual(singles.private.sum(), truth.PRIVATE * 0.2)
        self.assertEqual((~singles.private).sum(), truth.MISREAD * 0.2)
        self.assertLessEqual(singles.reads[~singles.private].max(), 2)
        # One copy has half the reads of two
        self.assertAlmostEqual(np.median(singles.reads[singles.private]), 10, delta=1.5)
        self.assertEqual(len(set(sim.ids.tolist())), len(sim.tags) + len(singles))
        self.assertFalse(sim.codes_by_id()[sim.ids[len(sim.tags) :]].any())

    def test_a_table_of_every_read_has_millions_of_tags(self):
        every = truth.SIZES["every_read"]
        self.assertGreater(every.misread + every.private, 7_000_000)
        self.assertEqual(truth.SIZES["small_table"].private, 0)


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
        reads = {row[0]: row[2:] for row in rows["markers.tsv"][1:]}
        self.assertEqual(len(rows["popmap.tsv"]), 20)
        self.assertEqual(len(fish), 60)
        header, *tags = rows["truth.tsv"]
        kinds = {row[header.index("kind")] for row in tags}
        self.assertLessEqual(
            {"shared", "snp", "cut_site", "limited", "gametolog", "private", "error"},
            kinds,
        )
        ids = [row[0] for row in tags]
        self.assertEqual(ids, [str(i) for i in range(len(tags))])
        contigs = {row[0]: row for row in rows["contigs.tsv"][1:]}
        for row in tags:
            tag = dict(zip(header, row))
            self.assertEqual(len(tag["carriers"]), len(fish))
            if tag["pair"] != ".":
                other = dict(zip(header, tags[int(tag["pair"])]))
                self.assertEqual(other["pair"], tag["id"])
                self.assertEqual(other["position"], tag["position"])
            if tag["kind"] in ("private", "error"):
                self.assertEqual((tag["contig"], tag["position"]), (".", "0"))
                copies = "1" if tag["kind"] == "private" else ""
                self.assertEqual(tag["carriers"].replace("0", ""), copies)
                seen = [k for k, n in enumerate(reads.get(tag["id"], [])) if n != "0"]
                self.assertLessEqual(len(seen), 1)
                if copies and seen:
                    self.assertEqual(tag["carriers"][seen[0]], "1")
            if tag["kind"] == "limited":
                _, length, role, start, end = contigs[tag["contig"]]
                self.assertEqual(role, "sex")
                self.assertTrue(
                    int(start) <= int(tag["position"]) <= int(end) < int(length)
                )
                self.assertGreater(float(tag["copies_y"]), float(tag["copies_x"]))


class PublishedTables(unittest.TestCase):
    def test_reachable_test_counts_are_exact_at_the_boundary(self):
        table = plots.limits_table(HERE / "results")
        rows = {
            cells[0]: cells[1:]
            for row in table.splitlines()
            if (cells := [v.strip() for v in row.strip("|").split("|")])
            and cells[0].isdigit()
        }
        # Rounding down hides some attainable cutoffs, even for small groups.
        self.assertEqual(rows["10"][:2], ["877", "4,618"])
        self.assertEqual(rows["15"][0], "156,919")
        self.assertEqual(rows["25"][0], "4,404,454,574")

    def test_tail_check_covers_both_directions_and_shared_markers(self):
        for species in methods.read_known(HERE / "known_sex_chromosomes.tsv"):
            m, f = int(species["males"]), int(species["females"])
            pairs = methods.carrier_counts(m, f)
            self.assertEqual(pairs[:m], [(i, 0) for i in range(1, m + 1)])
            self.assertEqual(len(pairs), (m + 1) * (f + 1) - 2)
            self.assertEqual(len(set(pairs)), len(pairs))
            self.assertIn((0, f), pairs)
            self.assertIn((1, 1), pairs)
            self.assertNotIn((0, 0), pairs)
            self.assertNotIn((m, f), pairs)
        with self.assertRaisesRegex(ValueError, "100 markers"):
            methods.carrier_counts(3, 4)

    def test_paired_exposures_follow_the_table_seed(self):
        own = [{"seed": "1"}, {"seed": "2"}]
        plain = [{"seed": "2", "hits": 3}, {"seed": "1", "hits": 7}]
        pairs = plots.paired_runs(own, plain)
        self.assertEqual([row["hits"] for _, row in pairs], [7, 3])
        for broken in (plain[:1], plain + plain, plain[:1] * 2, []):
            with self.assertRaises(ValueError):
                plots.paired_runs(own, broken)

    def test_power_page_requires_each_result_once(self):
        block = "# table sizes\nold\n# end sizes\n"
        new = {"sizes": "42"}
        self.assertEqual(plots.with_tables(block, new), block.replace("old", "42"))
        for broken in ("", block * 2, "# table sizes\n", block + "# end sizes\n"):
            with self.assertRaises(ValueError):
                plots.with_tables(broken, new)
        self.assertIn("Seed", plots.org_table(["Seed", "Count"], []))

    def test_male_subset_and_minimum_depth_each_have_their_own_test_count(self):
        rows = []
        for command, rule in [
            ("signif", "bonferroni"),
            ("triage", "posterior"),
            ("cmh", "fdr"),
            ("carriage", "bonferroni"),
            (truth.NO_AXES, "bonferroni"),
        ]:
            for depth in ("5", "1"):
                for tool in ("rsx", "RADSex") if command == "signif" else ("rsx",):
                    rows.append(
                        dict(
                            species="medaka",
                            tool=tool,
                            command=command,
                            rule=rule,
                            min_depth=depth,
                            tested=f"10{depth}",
                            agreeing_tested=f"20{depth}",
                            hits=1,
                            agreeing_hits=2,
                            on_place="",
                            agreeing_on_place="",
                        )
                    )
        with tempfile.TemporaryDirectory() as name:
            path = Path(name)
            truth.write_csv(path / "sex_marker_methods.csv", rows, list(rows[0]))
            table = plots.species_table(path)
        self.assertEqual(
            [line.split("|")[2].strip() for line in table.splitlines()[2:]],
            ["105", "101", "205", "201"],
        )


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
        self.assertEqual(line["lost"], "0.5000")
        self.assertEqual(line["empty"], "0.0000")

    def test_a_hit_near_the_region_is_neither_right_nor_false(self):
        row = {name: "" for name in [*truth.RUN, *truth.COUNTS, *truth.EXTRA]}
        row |= {"rule": "posterior", "of_class": "10", "region": "0", "false": "1"}
        runs = [row | {"found_all": "4", "near": near} for near in ("0", "5")]
        (line,) = truth.summarise(runs)
        self.assertEqual(line["false_share"], "0.2000")

    def test_no_duplicate_can_replace_a_missing_comparison(self):
        rows = [
            {
                **{key: str(getattr(d, key)) for key in truth.KEY},
                "seed": "1",
                "min_depth": str(depth),
                "command": command,
                "rule": rule,
            }
            for d in truth.designs()
            for depth in truth.MIN_DEPTHS
            for command, rule in truth.RULES
        ]
        truth.check_tables(rows, 1)
        with self.assertRaisesRegex(ValueError, "missing"):
            truth.check_tables(rows, 2)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            truth.check_tables(rows[:-1] + [rows[0]], 1)

    def test_array_indices_must_start_at_zero(self):
        with tempfile.TemporaryDirectory() as folder:
            for i in (1, 2):
                path = Path(folder) / f"runs.{i:04d}-of-0002.csv"
                truth.write_csv(path, [{"seed": i}], ["seed"])
            with self.assertRaises(SystemExit):
                truth.parts_of(Path(folder), "runs")

    def test_bonferroni_limit_uses_the_strict_comparison_and_the_floor(self):
        level = float(np.float32(truth.LEVEL))
        self.assertEqual(truth.most_tests(level / 8), 7)
        self.assertEqual(truth.most_tests(1.0), 0)
        self.assertEqual(truth.most_tests(1e-17), truth.most_tests(1e-16))
        for p in (1e-17, 1e-16, 0.007, 0.05):
            n = truth.most_tests(p)
            self.assertGreater(level / n, max(p, 1e-16))
            self.assertLessEqual(level / (n + 1), max(p, 1e-16))

    def test_notes_have_one_field_in_plain_and_compressed_csv(self):
        with tempfile.TemporaryDirectory() as folder:
            rows = [{"note": 'no strata, "one group"\nsecond line'}]
            for ext in ("csv", "csv.gz"):
                path = Path(folder) / f"runs.{ext}"
                truth.write_csv(path, rows, ["note"])
                self.assertEqual(truth.read_csv(path), rows)

    def test_the_summary_reads_one_set_of_parts(self):
        with tempfile.TemporaryDirectory() as folder:
            rows = {"0000-of-0002": 1, "0001-of-0002": 2, "0000-of-0001": 3}
            for name, value in rows.items():
                path = Path(folder) / f"runs.{name}.csv"
                truth.write_csv(path, [{"seed": value}], ["seed"])

            def read(tasks: int | None) -> list[str]:
                return [r["seed"] for r in truth.parts_of(Path(folder), "runs", tasks)]

            self.assertEqual(read(1), ["3"])
            self.assertEqual(read(2), ["1", "2"])
            with self.assertRaises(SystemExit):
                read(None)

    def test_reliability_counts_the_truth_in_each_bin(self):
        names = ["null", "all", "region", "null", "near"]
        code = np.array([truth.MEANINGS.index(name) for name in names])
        rows = truth.reliability({}, code, np.array([0.0, 0.95, 1.0, 0.05, 0.95]))
        self.assertEqual([row["markers"] for row in rows], [1, 1, 0, 0, 1, 1])
        self.assertEqual([row["limited"] for row in rows], [0, 0, 0, 0, 1, 0])
        self.assertEqual([row["linked"] for row in rows], [0, 0, 0, 0, 1, 1])
        self.assertEqual([row["near"] for row in rows], [0, 0, 0, 0, 1, 0])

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
        self.assertEqual(
            {row["command"] for row in runs}, {*truth.COMMANDS, truth.NO_AXES}
        )
        for row in runs:
            self.assertLessEqual(row["found_all"], row["of_class"])
            if row["command"] in ("carriage", truth.NO_AXES):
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
            label = np.array(truth.MEANINGS)[sim.codes_by_id()]
            with tempfile.TemporaryDirectory() as folder:
                truth.write_table(sim, Path(folder))
                (_, hits, _) = truth.calls(
                    RSX, 2, Path(folder), 1, commands=("signif",)
                )[0]["signif", "bonferroni"]
            with_false += (label[hits] == "null").any()
            found += (label[hits] == "all").sum()
        self.assertLess(with_false, 7)
        self.assertGreater(found, 0.9 * 40 * round(truth.OF_CLASS * 0.05))

    def test_p_values_are_exact(self):
        """Against the formulas of the tests, so a factor in the p-values fails here."""
        for males, females in ((15, 15), (31, 30), (17, 25)):
            shown = [(males, 0), (0, females), (males - 1, 1), (9, 2), (7, 0), (3, 4)]
            found = truth.signif_p(RSX, (males, females), shown, "chisq")
            for pair, p in zip(shown, found):
                exact = methods.yates_p(males, females, *pair)
                self.assertAlmostEqual(p / exact, 1, delta=1e-9, msg=f"{pair}")
            # Of the tables with these margins only the reverse one is as rare, in equal groups
            (p,) = truth.signif_p(RSX, (males, females), [(males, 0)], "fisher")
            tables = math.comb(males + females, males)
            exact = (1 + (males == females)) / tables
            self.assertAlmostEqual(p / exact, 1, delta=1e-6)

    def test_bonferroni_multiplies_by_the_number_of_tested_markers(self):
        sim = simulate(small(fish=15), 1)
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            truth.write_table(sim, work)
            table = ["-t", str(work / "markers.tsv"), "-p", str(work / "popmap.tsv")]
            table += ["-G", "M,F", "-a", "-S", "1", "--correction", "none"]
            truth.rsx(RSX, 2, "signif", *table, "-o", str(work / "all.fa"))
            p = np.array(truth.p_values(work, len(sim.ids), "all.fa"))
            settings, hits, _ = truth.calls(RSX, 2, work, 1, commands=("signif",))[0][
                "signif", "bonferroni"
            ]
        n = int(settings["n_markers"])
        shown = (sim.tags.reads.max(1) > 0).sum() + (sim.singles.reads > 0).sum()
        self.assertEqual(n, shown)
        passing = np.flatnonzero(p * n < truth.LEVEL)
        self.assertGreater(len(passing), 0)
        self.assertEqual(sorted(hits.tolist()), passing.tolist())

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
