#!/usr/bin/env python3
# GPL-3.0-or-later
# Copyright 2024--present rsx-rs developers
"""Figures and documentation tables of the simulation and of the comparison on real fish.

Reads the summaries that `simulate_ground_truth.py` and `compare_sex_marker_methods.py` leave
in benchmarks/results, draws the figures in docs/figures, and writes the tables of
docs/orgmode/explanation/power.org. A table stands between the lines `# table NAME` and
`# end NAME`, so the page shows the numbers of the files. `--check` compares them instead and
fails when the page is out of date.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from simulate_ground_truth import (  # noqa: E402
    BINS,
    GRID_DEPTH,
    GRID_FISH,
    LIBRARIES,
    SCENARIO_FISH,
    SCENARIOS,
    read_csv,
)

LIBRARY_NAMES = {
    "one": "one library",
    "balanced": "short and long,\nboth sexes in each",
    "skewed": "short and long,\n80 : 20 by sex",
    "separate": "short for males,\nlong for females",
    "shallow": "males at a fifth\nof the reads",
}
# Command, rule and least depth of the rows of a figure
METHODS = {
    "signif -d 1": ("signif", "bonferroni", "1"),
    "signif -d 5": ("signif", "bonferroni", "5"),
    "triage -d 1": ("triage", "posterior", "1"),
    "cmh -d 1": ("cmh", "fdr", "1"),
    "carriage -d 1": ("carriage", "bonferroni", "1"),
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
    "one": "One library, no effect",
    "zw": "The same in a ZW species",
    "y_types": "Three types of the Y",
    "wrong_1_in_15": "One label in 15 is wrong",
    "wrong_1_in_5": "One label in 5 is wrong",
    "families_shared": "Three families, both sexes from each",
    "families_apart": "Three families of males, three other of females",
    "family_one": "All males are brothers",
    "populations_balanced": "Two populations, both sexes alike",
    "populations_skewed": "Two populations, 80 : 20 by sex",
    "no_sex": "No sex chromosomes",
    "no_sex_skewed": "No sex chromosomes, libraries 80 : 20 by sex",
    "skewed": "Libraries 80 : 20 by sex",
    "two_lengths": "- and tags on fragments of two lengths",
    "star": "- and tags that only one kind of library cuts",
    "separate": "A library for each sex",
    "separate_others": "- and 40 fish of unknown sex",
    "shallow": "Males at a fifth of the reads",
}
BLUES = ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1757ac", "#0e3d7e"]
CRITICAL = "#dc3c3d"
INK, MUTED = "#191919", "#666666"


def number(value: str, digits: int = 0) -> str:
    """A share as a percentage, or an empty cell."""
    return "" if value == "" else f"{100 * float(value):.{digits}f}"


def org_table(header: list[str], rows: list[list[str]]) -> str:
    """An org table with aligned columns. A row None is a rule."""
    every = [header, *(row for row in rows if row)]
    width = [max(len(str(row[k])) for row in every) for k in range(len(header))]
    left = [
        k == 0 or not re.match(r"^[-\d.,<> of]*$", str(every[1][k]))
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
            row.append(f"{found} / {mark}{number(realised(own), 0)}{mark}")
        body.append(row)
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
    header += [LIBRARY_NAMES[name].replace("\n", " ") for name in LIBRARIES]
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
        ("RADSex", "signif", "bonferroni", "5"),
        ("rsx", "signif", "bonferroni", "5"),
        ("rsx", "triage", "posterior", "5"),
        ("rsx", "cmh", "fdr", "5"),
        ("rsx", "carriage", "bonferroni", "5"),
    ]
    header = ["Species"]
    header += [
        ("=RADSex signif=" if tool == "RADSex" else f"={command}=")
        for tool, command, *_ in methods
    ]
    of = {
        (r["species"], r["tool"], r["command"], r["rule"], r["min_depth"]): r
        for r in rows
    }
    body = []
    for species in dict.fromkeys(row["species"] for row in rows):
        for kind, text in (
            ("", SPECIES_NAMES[species]),
            ("corrected_", "- without its wrongly labelled fish"),
        ):
            line = [text]
            for method in methods:
                row = of[species, *method]
                if row[f"{kind}hits"] == "":
                    break
                cell = row[f"{kind}hits"]
                if row[f"{kind}on_place"] != "":
                    cell += f", {row[f'{kind}on_place']} of {row[f'{kind}placed']}"
                line.append(cell)
            if len(line) == len(header):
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
    summary = Summary(results)
    out = {
        "limits": limits_table(results),
        "any-one": any_table(summary, "one"),
        "any-skewed": any_table(summary, "skewed"),
        "called": called_table(results),
        "reliability": reliability_table(results, "30", "1"),
    }
    for fish in SCENARIO_FISH:
        out[f"scenarios-{fish}"] = scenario_table(summary, fish)
    if (results / "sex_marker_methods.csv").exists():
        out["species"] = species_table(results)
        out["shuffled"] = shuffled_table(results)
    return out


def with_tables(page: str, new: dict[str, str]) -> str:
    for name in re.findall(r"^# table (\S+)$", page, flags=re.M):
        block = re.compile(
            rf"(^# table {re.escape(name)}\n).*?(^# end {re.escape(name)}$)",
            re.M | re.S,
        )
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
        len(METHODS), len(LIBRARIES), figsize=(12.5, 11.5), sharex=True, sharey=True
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
                        f"{100 * power:.0f}",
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
                axis.set_title(LIBRARY_NAMES[library], fontsize=10, color=INK)
            if k == 0:
                axis.set_ylabel(
                    f"{method}\n", fontsize=11, color=INK, fontweight="bold"
                )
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
