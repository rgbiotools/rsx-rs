#!/usr/bin/env python3
"""Ask ``rsx sexcheck`` for the system of many small panels drawn from one table.

There are two kinds of panels. With random labels, some males of the table are called
males and others females, so every system that is named is wrong. With the right labels,
the panel holds as many males as females, and the answer shows what a panel of this size
can find. The numbers in ``docs/orgmode/explanation/statistics.org`` come from the
tench, whose table and population map ``run_literature_benchmarks.py`` makes. The same
seed gives the same panels.
"""

from __future__ import annotations

import argparse
import csv
import os
import random
import subprocess
import tempfile
from collections import Counter
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).parent
DATASET = ROOT / "literature-workdir" / "tinca_tinca"
RESULTS = ROOT / "results" / "sexcheck_panel_size.csv"

# Individuals of each label
SIZES = {
    "random": (4, 5, 6, 8, 10, 12, 14),
    "right": (3, 4, 5, 6, 8, 10, 12, 14),
}
FIELDS = ["pi_g1", "pi_g2", "n_g1_markers", "n_g2_markers"]
COLUMNS = ["labels", "per_group", "draw", "system", *FIELDS]


def read_popmap(path: Path, groups: tuple[str, str]) -> tuple[list[str], list[str]]:
    """The names of the males and of the females, each in the order of the alphabet."""
    rows = [line.split("\t") for line in path.read_text().splitlines() if line]
    males, females = (
        sorted(name for name, group, *_ in rows if group == wanted) for wanted in groups
    )
    if not males or not females:
        raise ValueError(f"{path} has no individuals of {' or '.join(groups)}")
    return males, females


def draw_panel(
    males: list[str], females: list[str], labels: str, size: int, seed: str
) -> tuple[list[str], list[str]]:
    """The individuals called males and those called females in one panel."""
    generator = random.Random(seed)
    males, females = males[:], females[:]
    generator.shuffle(males)
    if labels == "random":
        return males[:size], males[size : 2 * size]
    generator.shuffle(females)
    return males[:size], females[:size]


def panels(
    males: list[str], females: list[str], draws: int, seed: str
) -> Iterator[tuple[str, int, int, tuple[list[str], list[str]]]]:
    for labels, sizes in SIZES.items():
        most = len(males) // 2 if labels == "random" else min(len(males), len(females))
        for size in sizes:
            if size > most:
                raise ValueError(
                    f"no {size} individuals for each of the {labels} labels"
                )
            for draw in range(draws):
                panel = draw_panel(
                    males, females, labels, size, f"{seed} {size} {draw}"
                )
                yield labels, size, draw, panel


def read_system(path: Path) -> dict[str, str]:
    """The fields of the first line that ``sexcheck`` writes."""
    with path.open() as handle:
        line = handle.readline().rstrip("\n").removeprefix("#")
    return dict(field.split(":", 1) for field in line.split(";"))


def run_sexcheck(
    rsx: Path, table: Path, min_depth: int, panel: tuple[list[str], list[str]]
) -> dict[str, str]:
    with tempfile.TemporaryDirectory() as folder:
        popmap, output = Path(folder) / "popmap.tsv", Path(folder) / "sexcheck.tsv"
        popmap.write_text(
            "".join(
                f"{name}\t{group}\n"
                for group, names in zip("MF", panel, strict=True)
                for name in names
            )
        )
        arguments = ["-t", table, "-p", popmap, "-o", output, "-G", "M,F"]
        subprocess.run(
            [rsx, "sexcheck", *arguments, "-d", str(min_depth)],
            check=True,
            capture_output=True,
            env={**os.environ, "RAYON_NUM_THREADS": "1", "RSX_NO_CITE": "1"},
        )
        return read_system(output)


def count_systems(rows: list[dict[str, str]]) -> dict[tuple[str, int], Counter]:
    """How often each system was named, for the labels and the size of the panel."""
    counts: dict[tuple[str, int], Counter] = {}
    for row in rows:
        key = (row["labels"], int(row["per_group"]))
        counts.setdefault(key, Counter())[row["system"]] += 1
    return counts


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, default=DATASET / "markers_table.tsv")
    parser.add_argument("--popmap", type=Path, default=DATASET / "popmap.tsv")
    parser.add_argument("--groups", default="male,female", help="Males, then females")
    parser.add_argument("--rsx", type=Path, default=Path("target/release/rsx"))
    parser.add_argument("--min-depth", type=int, default=10)
    parser.add_argument("--draws", type=int, default=200, help="Panels of each size")
    parser.add_argument("--seed", default="tench")
    parser.add_argument("--jobs", type=int, default=4, help="Panels at the same time")
    parser.add_argument("--output", type=Path, default=RESULTS)
    args = parser.parse_args()

    males, females = read_popmap(args.popmap, tuple(args.groups.split(",")))
    drawn = list(panels(males, females, args.draws, args.seed))
    with ThreadPoolExecutor(args.jobs) as pool:
        answers = list(
            pool.map(
                lambda item: run_sexcheck(
                    args.rsx, args.table, args.min_depth, item[3]
                ),
                drawn,
            )
        )
    rows = [
        dict(zip(COLUMNS, [labels, size, draw, answer["sex_system"]]))
        | {field: answer[field] for field in FIELDS}
        for (labels, size, draw, _), answer in zip(drawn, answers, strict=True)
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for (labels, size), systems in count_systems(rows).items():
        found = ", ".join(f"{name} {count}" for name, count in sorted(systems.items()))
        print(f"{labels} labels, {size} + {size}: {found}")


if __name__ == "__main__":
    main()
