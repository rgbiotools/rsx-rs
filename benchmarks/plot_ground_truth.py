#!/usr/bin/env python3
# GPL-3.0-or-later
# Copyright 2024--present rsx-rs developers
"""Figures and documentation tables of the simulation and of the comparison on real fish.

Reads the summaries that `simulate_ground_truth.py` and `compare_sex_marker_methods.py` leave
in benchmarks/results, draws the figures in docs/figures, and writes the tables of
docs/orgmode/explanation/power.org and the sentences there that hold results. A table stands
between the lines `# table NAME` and `# end NAME`, and sentences between `# text NAME` and
`# end NAME`, so the page shows the numbers of the files. `--check` compares them instead and
fails when the page is out of date.
"""

from __future__ import annotations

import argparse
import re
import sys
import textwrap
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from simulate_ground_truth import (  # noqa: E402
    BINS,
    GRID_DEPTH,
    GRID_FISH,
    LIBRARIES,
    NO_AXES,
    SCENARIO_FISH,
    SCENARIOS,
    SIZE_FISH,
    is_lost,
    read_csv,
)

# The same names in the figures, in the tables and in the text
LIBRARY_NAMES = {
    "one": "One library",
    "balanced": "Two kinds of library, 50 : 50 by sex",
    "skewed": "Two kinds of library, 80 : 20 by sex",
    "separate": "Two kinds of library, one for each sex",
    "shallow": "Males at a fifth of the reads",
}
# Command, rule and least depth of the rows of a figure
METHODS = {
    "signif -d 1": ("signif", "bonferroni", "1"),
    "signif -d 5": ("signif", "bonferroni", "5"),
    "triage -d 1": ("triage", "posterior", "1"),
    "cmh -d 1": ("cmh", "fdr", "1"),
    "carriage -d 1": ("carriage", "bonferroni", "1"),
    "carriage -d 1 --max-axes 0": (NO_AXES, "bonferroni", "1"),
}
CLASS_NAMES = {
    "all": "all males",
    "p80": "80% of males",
    "p60": "60% of males",
    "leaky": "90% of males,\n10% of females",
}
SPECIES_NAMES = {
    "medaka": "Medaka",
    "cod": "Atlantic cod",
    "tench": "Tench",
    "notothenia": "Marbled rockcod",
    "carp": "Common carp",
    "ayu": "Ayu",
}
SCENARIO_NAMES = {
    "one": LIBRARY_NAMES["one"],
    "zw": "- in a ZW species",
    "y_types": "- three types of the Y",
    "wrong_1_in_15": "- one label in 15 differs from the genotype",
    "wrong_1_in_5": "- one label in 5 differs from the genotype",
    "families_shared": "- three families, both sexes from each",
    "families_apart": "- three families of males, three other of females",
    "family_one": "- all males are brothers",
    "populations_balanced": "- two populations, both sexes alike",
    "populations_skewed": "- two populations, 80 : 20 by sex",
    "no_sex": "- no sex chromosomes",
    "balanced": LIBRARY_NAMES["balanced"],
    "skewed": LIBRARY_NAMES["skewed"],
    "two_lengths": "- and tags on fragments of two lengths",
    "star": "- and tags that only one kind of library cuts",
    "no_sex_skewed": "- and no sex chromosomes",
    "separate": LIBRARY_NAMES["separate"],
    "separate_others": "- and 40 fish of unknown sex",
    "shallow": LIBRARY_NAMES["shallow"],
}
SIZE_NAMES = {
    "small_table": "no tags of one fish",
    "grid": "like the median species",
    "large_table": "like the largest species",
    "every_read": "every tag of the reads",
}
TYPE_NAMES = {
    "all": "every Y",
    "type_a": "the type of 50% of the Y",
    "type_b": "the type of 30%",
    "type_c": "the type of 20%",
}
BLUES = ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1757ac", "#0e3d7e"]
CRITICAL = "#dc3c3d"
INK, MUTED = "#191919", "#666666"


def number(value: str | float) -> str:
    """A share as a percentage, or an empty cell. A half goes up, on the page and in figures."""
    return "" if value == "" else str(int(round(100 * float(value), 6) + 0.5))


def rounded(count: float) -> str:
    """A count with two digits."""
    n = int(count)
    unit = 10 ** max(0, len(str(n)) - 2)
    return f"{(n + unit // 2) // unit * unit:,}"


def org_table(header: list[str], rows: list[list[str]]) -> str:
    """An org table with aligned columns. A row None is a rule."""
    every = [header, *(row for row in rows if row)]
    width = [max(len(str(row[k])) for row in every) for k in range(len(header))]
    sample = every[1] if len(every) > 1 else header
    left = [
        k == 0 or not re.match(r"^[-\d.,<> of]*$", str(sample[k]))
        for k in range(len(width))
    ]

    def line(row: list[str]) -> str:
        cells = [
            str(cell).ljust(w) if own else str(cell).rjust(w)
            for cell, w, own in zip(row, width, left)
        ]
        return "| " + " | ".join(cells) + " |"

    rule = "|" + "+".join("-" * (w + 2) for w in width) + "|"
    return "\n".join(
        [line(header), rule, *(line(row) if row else rule for row in rows)]
    )


# --- Tables -------------------------------------------------------------------------------


class Summary:
    """Rows of the summary by scenario, library, fish, depth, command, rule and least depth."""

    def __init__(self, results: Path) -> None:
        names = ["scenario", "library", "fish", "depth", "command", "rule", "min_depth"]
        rows = read_csv(results / "ground_truth_summary.csv")
        self.rows = {tuple(row[name] for name in names): row for row in rows}

    def at(
        self, scenario: str, library: str, fish: int, depth: float, method: str
    ) -> dict:
        key = (scenario, library, str(fish), str(float(depth)), *METHODS[method])
        return self.rows[key]

    def named(self, name: str, fish: int, method: str) -> dict:
        """A scenario, or a design of the libraries from the grid, at 20 reads."""
        if name in LIBRARIES:
            return self.at("grid", name, fish, 20, method)
        return self.at(name, SCENARIOS[name].library, fish, 20, method)


def realised(row: dict) -> str:
    """The number that the rule makes a promise about."""
    return row["with_false" if row["rule"] == "bonferroni" else "false_share"]


def limits_table(results: Path) -> str:
    rows = {
        (row["fish"], row["share"], row["test"]): row
        for row in read_csv(results / "ground_truth_limits.csv")
    }

    def most(fish: int, share: str, test: str) -> str:
        n = int(rows[str(fish), share, test]["most_markers"])
        if n >= 1_000_000_000:
            return "any"
        digits = max(0, len(str(n)) - 2)
        return f"{n // 10**digits * 10**digits:,}"

    header = ["Fish of each sex", "all males, =chisq=", "all males, =fisher="]
    header += ["80% of males, =chisq=", "60% of males, =chisq="]
    body = [
        [
            str(fish),
            most(fish, "1.0", "chisq"),
            most(fish, "1.0", "fisher"),
            most(fish, "0.8", "chisq"),
            most(fish, "0.6", "chisq"),
        ]
        for fish in (5, 8, 10, 12, 15, 20, 25, 30, 40)
    ]
    return org_table(header, body)


def any_table(summary: Summary, library: str) -> str:
    """Chance to report one or more of ten markers, by fish and depth."""
    methods = ["signif -d 1", "signif -d 5", "carriage -d 1"]
    header = ["Fish of each sex", "Reads of two copies"]
    header += [f"={m}=, {c}" for c in ("all males", "60% of males") for m in methods]
    body: list = []
    for fish in GRID_FISH:
        for depth in GRID_DEPTH:
            row = [str(fish) if depth == GRID_DEPTH[0] else "", f"{depth:g}"]
            for name in ("all", "p60"):
                for method in methods:
                    own = summary.at("grid", library, fish, depth, method)
                    row.append(number(own[f"any_{name}"]))
            body.append(row)
        body.append(None)
    return org_table(header, body[:-1])


def scenario_table(summary: Summary, fish: int) -> str:
    """Power for the markers of every Y, and the realised error, for each scenario."""
    methods = list(METHODS)
    header = ["Design"] + [f"={method}=" for method in methods]
    body = []
    for name, text in SCENARIO_NAMES.items():
        row = [text]
        for method in methods:
            own = summary.named(name, fish, method)
            if own["no_test"] == own["runs"]:
                row.append("no test")
                continue
            found = number(own.get("power_all", "")) or "-"
            mark = {"no": "*"}.get(own["kept"], "")
            row.append(f"{found} / {mark}{number(realised(own))}{mark}")
        body.append(row)
    return org_table(header, body)


def size_table(summary: Summary) -> str:
    """Power for the markers of every Y, and of 80% of the males, by the size of the table."""
    methods = ["signif -d 1", "signif -d 5", "cmh -d 1", "carriage -d 1"]
    header = ["Fish of each sex", "Table", "Tested at =-d 1=", "Tested at =-d 5="]
    header += [f"={method}=, all males" for method in methods]
    header += [f"={method}=, 80%" for method in methods[:2]]
    body: list = []
    for fish in SIZE_FISH:
        for name, text in SIZE_NAMES.items():
            rows = {m: summary.at(name, "one", fish, 20, m) for m in methods}
            line = [str(fish) if name == "small_table" else "", text]
            line += [rounded(float(rows[m]["tested"])) for m in methods[:2]]
            line += [number(rows[m]["power_all"]) for m in methods]
            line += [number(rows[m]["power_p80"]) for m in methods[:2]]
            body.append(line)
        body.append(None)
    return org_table(header, body[:-1])


def real_size_table(results: Path) -> str:
    """Species for which the table with every tag of the reads was made: tests and hits."""
    names = {
        "plecoglossus_altivelis": "Ayu",
        "tinca_tinca": "Tench",
        "notothenia_rossii": "Marbled rockcod",
        "danio_albolineatus": "Pearl danio",
    }
    rows = {
        (row["dataset"], row["command"], row["min_depth"]): row
        for row in read_csv(results / "literature_benchmark_results.csv")
    }
    depths = ("1", "2", "5", "10")
    header = ["Species", "Fish", *(f"=-d {d}=" for d in depths)]
    body = []
    for dataset, text in names.items():
        line = [text, rows[dataset, "process", "1"]["samples"]]
        for d in depths:
            tested = int(rows[dataset, "distrib", d]["markers"])
            hits = rows[dataset, "signif", d]["significant_markers"]
            line.append(f"{hits} of {tested:,}")
        body.append(line)
    return org_table(header, body)


def type_table(summary: Summary) -> str:
    """Power for the markers that every Y has, and for those of one type of the Y."""
    header = ["Markers of", "Fish of each sex", *(f"={method}=" for method in METHODS)]
    body = []
    for name, text in TYPE_NAMES.items():
        for fish in SCENARIO_FISH:
            line = [text if fish == SCENARIO_FISH[0] else "", str(fish)]
            for method in METHODS:
                own = summary.named("y_types", fish, method)
                line.append(number(own[f"power_{name}"]))
            body.append(line)
    return org_table(header, body)


class Runs:
    """The rows of single tables at `-d 1` by command and rule, then by design."""

    def __init__(self, results: Path) -> None:
        self.rows: dict = defaultdict(lambda: defaultdict(list))
        for row in read_csv(results / "ground_truth_runs.csv"):
            if row["min_depth"] == "1":
                design = (row["scenario"], row["library"], row["fish"], row["depth"])
                self.rows[row["command"], row["rule"]][design].append(row)

    def of(
        self, command: str, rule: str, scenario: str, fish: int, depth: float
    ) -> list:
        grid = scenario in LIBRARIES
        library = scenario if grid else SCENARIOS[scenario].library
        design = ("grid" if grid else scenario, library, str(fish), str(float(depth)))
        return self.rows[command, rule][design]


def paired_runs(own: list[dict], plain: list[dict]) -> list[tuple[dict, dict]]:
    """Compare the two fits of each table even if the files use a different order."""
    by_seed = {row["seed"]: row for row in plain}
    seeds = {row["seed"] for row in own}
    if (
        not seeds
        or seeds != by_seed.keys()
        or len(seeds) != len(own)
        or len(seeds) != len(plain)
    ):
        raise ValueError("missing or duplicate seed in the comparison of exposure axes")
    return [(row, by_seed[row["seed"]]) for row in own]


def lost_rows(runs: Runs) -> list[dict]:
    """Designs in which `carriage` lost the markers of every Y, and what it said.

    A table counts when `carriage` reports fewer than half of these markers and the run
    without axes half or more. So the markers were there to be found.
    """
    out = []
    for name in SCENARIO_NAMES:
        for depth in GRID_DEPTH if name in LIBRARIES else (20.0,):
            for fish in GRID_FISH if name in LIBRARIES else SCENARIO_FISH:
                own = runs.of("carriage", "bonferroni", name, fish, depth)
                plain = runs.of(NO_AXES, "bonferroni", name, fish, depth)
                paired = paired_runs(own, plain)
                if own[0]["found_all"] == "":
                    continue
                lost = [
                    row for row, other in paired if is_lost(row) and not is_lost(other)
                ]
                entry = {"name": name, "fish": fish, "depth": depth, "tables": len(own)}
                entry["lost"] = len(lost)
                entry["warned"] = sum(float(row["axes_explain"]) > 0.8 for row in lost)
                entry["empty"] = sum(
                    all(int(row[k] or 0) == 0 for k in row if k.startswith("found_"))
                    and row["region"] == row["near"] == row["false"] == "0"
                    for row in lost
                )
                entry["false"] = sum(row["false"] != "0" for row in own)
                entry["plain_false"] = sum(row["false"] != "0" for row in plain)
                out.append(entry)
    return out


def lost_table(runs: Runs) -> str:
    """The designs of `lost_rows` with one such table or more."""
    header = ["Design", "Fish of each sex", "Reads", "Tables that lost the markers"]
    header += ["- of these, =axes_explain= above 0.8", "Tables with a false hit"]
    header += ["- with =--max-axes 0="]
    body = []
    for row in lost_rows(runs):
        if row["lost"]:
            line = [SCENARIO_NAMES[row["name"]], str(row["fish"]), f"{row['depth']:g}"]
            line += [f"{row['lost']} of {row['tables']}", str(row["warned"])]
            body.append([*line, str(row["false"]), str(row["plain_false"])])
    return org_table(header, body)


def triage_table(runs: Runs) -> str:
    """Count each threshold on its own, including markers that pass both."""
    header = ["Fish of each sex", "Posterior right", "Posterior false"]
    header += ["Bayes factor right", "Bayes factor false"]
    body = []

    def mean(rows: list[dict]) -> list[float]:
        names = [k for k in rows[0] if k.startswith("found_")] + ["region"]
        right = sum(int(row[k] or 0) for row in rows for k in names)
        return [right / len(rows), sum(int(row["false"]) for row in rows) / len(rows)]

    for fish in GRID_FISH:
        called = mean(runs.of("triage", "posterior", "one", fish, 20))
        factor = mean(runs.of("triage", "bayes_factor", "one", fish, 20))
        body.append([str(fish), *(f"{value:.0f}" for value in (*called, *factor))])
    return org_table(header, body)


def reliability_table(results: Path, fish: str, min_depth: str) -> str:
    """Of the markers in each bin of the posterior, how many are linked to the sex."""
    rows = [
        row
        for row in read_csv(results / "ground_truth_reliability.csv")
        if row["scenario"] == "grid"
        and row["fish"] == fish
        and row["min_depth"] == min_depth
    ]
    header = ["Stated posterior"]
    header += [LIBRARY_NAMES[name] for name in LIBRARIES]
    body = []
    for low, high in zip(BINS[:-1], BINS[1:]):
        line = [f"{low:g} to {high:g}"]
        for library in LIBRARIES:
            own = [
                r for r in rows if r["library"] == library and float(r["low"]) == low
            ]
            n = sum(int(row["markers"]) for row in own)
            linked = sum(float(row["linked"] or 0) * int(row["markers"]) for row in own)
            stated = sum(float(row["stated"] or 0) * int(row["markers"]) for row in own)
            line.append(f"{stated / n:.3f}, {linked / n:.3f}" if n else "")
        body.append(line)
    return org_table(header, body)


def called_table(results: Path) -> str:
    """The markers with a posterior of 0.9 or more: what was stated, and how many are linked."""
    sums: dict = {}
    for row in read_csv(results / "ground_truth_reliability.csv"):
        n = int(row["markers"])
        if (
            n
            and float(row["low"]) >= 0.9
            and float(row["depth"]) == 20
            and row["min_depth"] == "1"
        ):
            key = (row["scenario"], row["library"], int(row["fish"]))
            old = sums.get(key, (0, 0.0, 0.0))
            new = (n, n * float(row["stated"]), n * float(row["linked"]))
            sums[key] = tuple(a + b for a, b in zip(old, new))
    header = ["Design"]
    header += [
        f"{f} fish: {what}"
        for f in SCENARIO_FISH
        for what in ("markers", "stated", "linked")
    ]
    body = []
    for name, text in SCENARIO_NAMES.items():
        line = [text]
        for fish in SCENARIO_FISH:
            grid = name in LIBRARIES
            key = (
                ("grid", name, fish) if grid else (name, SCENARIOS[name].library, fish)
            )
            n, stated, linked = sums.get(key, (0, 0.0, 0.0))
            line += (
                [str(n), f"{stated / n:.2f}", f"{linked / n:.2f}"]
                if n
                else ["0", "", ""]
            )
        body.append(line)
    return org_table(header, body)


def species_table(results: Path) -> str:
    """The recorded sexes: hits, and how many of the placed ones lie on the known place."""
    rows = read_csv(results / "sex_marker_methods.csv")
    methods = [
        ("RADSex", "signif", "bonferroni"),
        ("rsx", "signif", "bonferroni"),
        ("rsx", "triage", "posterior"),
        ("rsx", "cmh", "fdr"),
        ("rsx", "carriage", "bonferroni"),
        ("rsx", NO_AXES, "bonferroni"),
    ]
    header = ["Species", "Tested by =rsx signif=", "=-d="]
    header += [
        ("=RADSex signif=" if tool == "RADSex" else f"={command}=")
        for tool, command, _ in methods
    ]
    of = {
        (r["species"], r["tool"], r["command"], r["rule"], r["min_depth"]): r
        for r in rows
    }
    body: list = []
    for species in dict.fromkeys(row["species"] for row in rows):
        for kind, text in (
            ("", SPECIES_NAMES[species]),
            ("agreeing_", "- without XX males"),
        ):
            for d in ("5", "1"):
                counts = of[species, "rsx", "signif", "bonferroni", d]
                tested = counts[f"{kind}tested"]
                if kind and not tested:
                    if counts[f"{kind}hits"]:
                        raise ValueError(f"missing test count for {species}, depth {d}")
                    continue
                line = [text if d == "5" else "", f"{int(tested):,}", d]
                for tool, command, rule in methods:
                    row = of[species, tool, command, rule, d]
                    cell = row[f"{kind}hits"]
                    if row[f"{kind}on_place"] != "":
                        cell += f", {row[f'{kind}on_place']} of {row[f'{kind}placed']}"
                    line.append(cell)
                body.append(line)
    return org_table(header, body)


def shuffled_table(results: Path) -> str:
    """Rounds with a false hit of 20 for each species, added up over the species."""
    rows = read_csv(results / "sex_marker_methods.csv")
    methods = dict.fromkeys(
        (r["tool"], r["command"], r["rule"], r["min_depth"]) for r in rows
    )
    header = ["Method", "Rounds", "plain", "library by sex", "one sex shallow"]
    header += ["planted, all males", "80%", "60%"]
    body = []
    for tool, command, rule, d in methods:
        own = [
            r
            for r in rows
            if (r["tool"], r["command"], r["rule"], r["min_depth"])
            == (tool, command, rule, d)
        ]
        line = [
            f"={tool} {command} -d {d}=, {rule.replace('_', ' ')}",
            str(sum(int(r["rounds"] or 0) for r in own)),
        ]
        for design in ("shuffled", "library", "shallow"):
            line.append(str(sum(int(r[f"{design}_with_false"] or 0) for r in own)))
        for name in ("all", "p80", "p60"):
            values = [
                float(r[f"power_{name}"]) for r in own if r[f"power_{name}"] != ""
            ]
            line.append(f"{100 * sum(values) / len(values):.0f}%" if values else "")
        body.append(line)
    return org_table(header, body)


def tables(results: Path) -> dict[str, str]:
    summary, runs = Summary(results), Runs(results)
    out = {
        "limits": limits_table(results),
        "sizes": size_table(summary),
        "real-sizes": real_size_table(results),
        "any-one": any_table(summary, "one"),
        "types": type_table(summary),
        "lost": lost_table(runs),
        "triage": triage_table(runs),
        "called": called_table(results),
        "reliability": reliability_table(results, "30", "1"),
        "species": species_table(results),
        "shuffled": shuffled_table(results),
    }
    for fish in SCENARIO_FISH:
        out[f"scenarios-{fish}"] = scenario_table(summary, fish)
    return out


def filled(text: str) -> str:
    """Lines of the width of the page, without a break in =verbatim= words."""
    text = re.sub(
        r"=\S[^=]*=", lambda m: m.group(0).replace(" ", "\0"), " ".join(text.split())
    )
    lines = textwrap.fill(text, 95, break_long_words=False, break_on_hyphens=False)
    return lines.replace("\0", " ")


def with_tables(page: str, new: dict[str, str]) -> str:
    blocks = re.findall(r"^# (table|text) (\S+)$", page, flags=re.M)
    names = {name for _, name in blocks}
    if len(blocks) != len(names) or names != new.keys():
        raise ValueError(
            f"missing, duplicate or unknown results block: {sorted(names ^ new.keys())}"
        )
    for kind, name in blocks:
        block = re.compile(
            rf"(^# {kind} {re.escape(name)}\n).*?(^# end {re.escape(name)}$)",
            re.M | re.S,
        )
        if (
            len(block.findall(page)) != 1
            or page.splitlines().count(f"# end {name}") != 1
        ):
            raise ValueError(f"missing or duplicate end of {name}")
        page = block.sub(lambda m: m.group(1) + new[name] + "\n" + m.group(2), page)
    return page


# --- Figures ------------------------------------------------------------------------------


def shade(value: float) -> str:
    from matplotlib.colors import LinearSegmentedColormap, to_hex

    return to_hex(LinearSegmentedColormap.from_list("blues", BLUES)(value))


def grid_figure(summary: Summary, path: Path, what: str) -> None:
    """A field for each method and design, with a cell for each group size and depth or class.

    `what` is depth or class: the vertical axis of the fields.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    plt.rcParams["svg.hashsalt"] = "rsx"
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["font.family"] = "sans-serif"
    side = list(GRID_DEPTH) if what == "depth" else list(CLASS_NAMES)[::-1]
    figure, axes = plt.subplots(
        len(METHODS), len(LIBRARIES), figsize=(12.5, 13.5), sharex=True, sharey=True
    )
    for i, method in enumerate(METHODS):
        for k, library in enumerate(LIBRARIES):
            axis = axes[i, k]
            for x, fish in enumerate(GRID_FISH):
                for y, own in enumerate(side):
                    depth, name = (own, "all") if what == "depth" else (20, own)
                    row = summary.at("grid", library, fish, depth, method)
                    if row["no_test"] == row["runs"]:
                        axis.text(x, y, "-", ha="center", va="center", color=MUTED)
                        continue
                    power = float(row[f"power_{name}"])
                    axis.add_patch(
                        Rectangle(
                            (x - 0.48, y - 0.47),
                            0.96,
                            0.94,
                            facecolor=shade(power),
                            lw=0,
                        )
                    )
                    if row["kept"] == "no":
                        corner = [
                            (x + 0.48, y + 0.47),
                            (x + 0.48, y + 0.05),
                            (x + 0.2, y + 0.47),
                        ]
                        axis.add_patch(plt.Polygon(corner, facecolor=CRITICAL, lw=0))
                    axis.text(
                        x,
                        y,
                        number(power),
                        ha="center",
                        va="center",
                        fontsize=8,
                        color="white" if power > 0.55 else INK,
                    )
            axis.set_xlim(-0.5, len(GRID_FISH) - 0.5)
            axis.set_ylim(-0.5, len(side) - 0.5)
            axis.set_xticks(range(len(GRID_FISH)), GRID_FISH)
            labels = (
                [f"{v:g}" for v in side]
                if what == "depth"
                else [CLASS_NAMES[c] for c in side]
            )
            axis.set_yticks(range(len(side)), labels, fontsize=8)
            axis.tick_params(length=0, colors=MUTED)
            for spine in axis.spines.values():
                spine.set_visible(False)
            if i == 0:
                title = textwrap.fill(LIBRARY_NAMES[library], 21)
                axis.set_title(title, fontsize=10, color=INK)
            if k == 0:
                name = method.replace(" --", "\n--")
                axis.set_ylabel(f"{name}\n", fontsize=11, color=INK, fontweight="bold")
    down = (
        "reads of a tag with two copies"
        if what == "depth"
        else "males that carry the marker"
    )
    figure.supxlabel("fish of each sex", fontsize=10, color=INK, y=0.045)
    figure.supylabel(down, fontsize=10, color=INK, x=0.005)
    head = "Markers of the Y that each command finds, in percent"
    more = ", at 20 reads" if what == "class" else ", when every male carries them"
    figure.suptitle(head + more, fontsize=13, color=INK, x=0.01, ha="left")
    figure.text(
        0.01,
        0.012,
        "Red corner: more false hits than the rule of the command promises. "
        "Dash: no library has both sexes, so there is no test.",
        fontsize=9,
        color=INK,
    )
    figure.tight_layout(rect=(0.01, 0.05, 1, 0.98))
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(path, metadata={"Date": None})
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    docs = HERE.parent / "docs"
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--figures", type=Path, default=docs / "figures")
    parser.add_argument(
        "--page", type=Path, default=docs / "orgmode/explanation/power.org"
    )
    parser.add_argument("--check", action="store_true", help="only compare the page")
    args = parser.parse_args()
    old = args.page.read_text(encoding="utf-8")
    new = with_tables(old, tables(args.results))
    if args.check:
        sys.exit(
            f"{args.page} does not show the numbers of {args.results}"
            if new != old
            else 0
        )
    args.page.write_text(new, encoding="utf-8")
    summary = Summary(args.results)
    grid_figure(summary, args.figures / "ground_truth_depth.svg", "depth")
    grid_figure(summary, args.figures / "ground_truth_penetrance.svg", "class")


if __name__ == "__main__":
    main()
