"""Check sexcheck against one cross, wild samples and restricted permutations.

Inputs are tables/{family,wild}.d5.tsv and maps/{family,wild}.borealis.tsv.
Use samples from xenopus_borealis.tsv in file order for the permutations.
For each panel P make one FASTQ per individual in reads/P and run

  rsx process -i reads/P -o tables/P.d5.tsv -d 5
  rsx map -t tables/P.d5.tsv -p P.recorded.tsv -g GCA_024363595.1.fna \
    -o maps/P.borealis.tsv -G F,M -d 1 -q 20 -Q 0.05

Use --popmaps DIR to write the population maps before mapping. Marker IDs
depend on the table, so always generate the map from that same table.
"""

from __future__ import annotations

import argparse
import csv
import math
import random
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEX = {"female": "F", "male": "M"}
PANELS = ("family", "familydeep", "wild", "wildeast", "wildwest")
FIELDS = (
    "sex_system",
    "depth_check",
    "fit_g1",
    "fit_g2",
    "n_markers",
    "n_common_tags",
    "n_g1_markers",
    "n_g2_markers",
    "pi_g1",
    "pi_g2",
    "opposite_depths",
)


def samples(path: Path) -> dict[str, list[dict]]:
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len({r["run"] for r in rows}) != len(rows) or len(
        {r["individual"] for r in rows}
    ) != len(rows):
        raise ValueError("duplicate individual or sequencing run")
    family = [r for r in rows if r["panel"] == "family"]
    wild = [r for r in rows if r["panel"] == "wild"]
    if (len(family), len(wild)) != (48, 51) or len(rows) != 99:
        raise ValueError("need the full cross and wild panels")
    return {
        "family": family,
        "familydeep": [r for r in family if int(r["reads_ena"]) >= 3_000_000],
        "wild": wild,
        "wildeast": [r for r in wild if r["site"] == "Wundanyi"],
        "wildwest": [r for r in wild if r["site"] not in ("Wundanyi", "Njoro", "NMK")],
    }


def permutations(panel: str, rows: list[dict]):
    """Shuffle all labels, then shuffle within depth blocks or collection sites."""
    names = [r["individual"] for r in rows]
    labels = [SEX[r["sex"]] for r in rows]
    groups = []
    if panel == "family":
        order = sorted(range(len(names)), key=lambda i: int(rows[i]["reads_ena"]))
        groups = [order[i : i + 6] for i in range(0, len(names), 6)]
    elif panel == "wild":
        sites = defaultdict(list)
        for i, row in enumerate(rows):
            sites[row["site"]].append(i)
        groups = list(sites.values())
    yield "recorded", dict(zip(names, labels))
    for seed in range(1, 21):
        rng = random.Random(seed)
        free = labels.copy()
        rng.shuffle(free)
        yield f"free{seed:02d}", dict(zip(names, free))
        if groups:
            matched = labels.copy()
            for block in groups:
                part = [labels[i] for i in block]
                rng.shuffle(part)
                for index, label in zip(block, part):
                    matched[index] = label
            yield f"matched{seed:02d}", dict(zip(names, matched))


def write_map(path: Path, labels: dict) -> None:
    path.write_text("".join(f"{name}\t{label}\n" for name, label in labels.items()))


def run(program: str, table: Path, labels: dict) -> dict:
    with tempfile.TemporaryDirectory() as directory:
        pop, out = (Path(directory) / name for name in ("pop.tsv", "calls.tsv"))
        write_map(pop, labels)
        subprocess.run(
            [
                program,
                "sexcheck",
                "-t",
                str(table),
                "-p",
                str(pop),
                "-o",
                str(out),
                "-G",
                "F,M",
                "-d",
                "1",
            ],
            check=True,
        )
        with out.open() as stream:
            fit = dict(
                field.split(":", 1) for field in stream.readline().strip().split(";")
            )
    if (fit["group1"], fit["group2"]) != ("F", "M"):
        raise ValueError("group order differs from F,M")
    return {name: fit[name] for name in FIELDS}


def positions(path: Path) -> dict[str, str]:
    """Use the first 54.1 Mb of Chr8L as the external interval."""
    placed = {}
    with path.open() as stream:
        rows = csv.DictReader(
            (line for line in stream if not line.startswith("#")), delimiter="\t"
        )
        for row in rows:
            tag = row["Marker_id"]
            if tag in placed:
                raise ValueError(f"duplicate placement of {tag}")
            in_interval = (
                row["Contig"] == "CM044445.1" and int(row["Position"]) < 54_100_000
            )
            placed[tag] = "region" if in_interval else "elsewhere"
    return placed


def table_rows(path: Path):
    with path.open() as stream:
        header = next(line for line in stream if not line.startswith("#"))
        names = header.rstrip().split("\t")[2:]
        yield names
        for line in stream:
            row = line.rstrip().split("\t")
            if len(row) != len(names) + 2:
                raise ValueError(f"wrong width at marker {row[0]}")
            yield row[0], list(map(int, row[2:]))


def matched_indices(path: Path, pop: dict, fit: dict) -> tuple:
    """Reconstruct the pools independently of the individual calls."""
    rows = table_rows(path)
    names = next(rows)
    if not pop.keys() <= set(names) or len(set(names)) != len(names):
        raise ValueError("population map and table differ")
    groups = [
        [i for i, name in enumerate(names) if pop.get(name) == sex] for sex in "FM"
    ]
    if fit["depth_check"] == "balanced":
        members = groups
    elif fit["depth_check"] == "matched":
        sizes = [0] * len(names)
        for _, depths in rows:
            if all(
                4 * sum(depths[i] > 0 for i in group) >= len(group) for group in groups
            ):
                for i, depth in enumerate(depths):
                    sizes[i] += depth
        left, right = [
            sorted((sizes[i], names[i], i) for i in group if sizes[i])
            for group in groups
        ]
        members = [[], []]
        while left and right:
            a, b = left[0], right[0]
            if 11 * a[0] < 10 * b[0]:
                left.pop(0)
            elif 11 * b[0] < 10 * a[0]:
                right.pop(0)
            else:
                members[0].append(left.pop(0)[2])
                members[1].append(right.pop(0)[2])
    else:
        raise ValueError(f"called system without usable depths: {fit}")
    if [len(g) for g in members] != [int(fit["fit_g1"]), int(fit["fit_g2"])]:
        raise ValueError("different number of animals in the reconstructed pools")
    held = set(groups[0] + groups[1]) - set(members[0] + members[1])
    return names, members, held


def patterns(fit: dict, n1: int, n2: int) -> dict:
    """Recompute the directional calls from the reported mixture proportions."""
    f, m = float(fit["pi_g1"]), float(fit["pi_g2"])
    n = n1 + n2
    calls = {}
    for i in range(n1 + 1):
        for j in range(n2 + 1):
            k = i + j
            if not k:
                continue
            shared = (1 - f - m) / ((n + 1) * math.comb(n, k))
            a = i + n2 - j
            female = f * 0.9**a * 0.1 ** (n - a)
            male = m * 0.1**a * 0.9 ** (n - a)
            total = shared + female + male
            if female / total >= 0.9 and i * n2 > j * n1:
                calls[i, j] = "F"
            if male / total >= 0.9 and j * n1 > i * n2:
                calls[i, j] = "M"
    return calls


def locations(table: Path, placed: dict, pop: dict, recorded: dict, fit: dict):
    """Count the markers of each direction in the interval and in unused samples."""
    names, groups, held = matched_indices(table, pop, fit)
    n1, n2 = map(len, groups)
    original = sum(pop[names[i]] == recorded[names[i]] for g in groups for i in g)
    rules = patterns(fit, n1, n2)
    hits, carriers = Counter(), Counter()
    tested = 0
    rows = table_rows(table)
    next(rows)
    for marker, depths in rows:
        key = tuple(sum(depths[i] > 0 for i in group) for group in groups)
        tested += int(any(key))
        if key not in rules:
            continue
        direction = rules[key]
        hits[direction, placed.get(marker, "unplaced")] += 1
        for i in held:
            sex = recorded[names[i]]
            carriers[direction, sex, "possible"] += 1
            carriers[direction, sex, "seen"] += int(depths[i] > 0)
    if tested != int(fit["n_markers"]):
        raise ValueError(f"reconstructed marker count {tested} differs from {fit}")
    for k, direction in enumerate("FM", start=1):
        counts = [
            hits[direction, place] for place in ("region", "elsewhere", "unplaced")
        ]
        # Do not use rounded mixture weights if a call count cannot be recovered.
        if sum(counts) != int(fit[f"n_g{k}_markers"]):
            raise ValueError(f"directional marker counts {counts} differ from {fit}")
        unseen = [
            carriers[direction, sex, key]
            for sex in "FM"
            for key in ("seen", "possible")
        ]
        yield [n1, n2, original, direction, *counts, *unseen]


def analyse(args: argparse.Namespace) -> None:
    panels = samples(args.samples)
    if args.popmaps:
        args.popmaps.mkdir(exist_ok=True, parents=True)
        for panel, rows in panels.items():
            for name, labels in permutations(panel, rows):
                write_map(args.popmaps / f"{panel}.{name}.tsv", labels)
        return
    calls = [["map", *FIELDS]]
    places = [
        [
            "map",
            "F",
            "M",
            "original_labels",
            "direction",
            "region",
            "elsewhere",
            "unplaced",
            "F_seen",
            "F_possible",
            "M_seen",
            "M_possible",
        ]
    ]
    for source in ("family", "wild"):
        table = args.workdir / "tables" / f"{source}.d5.tsv"
        placed = positions(args.workdir / "maps" / f"{source}.borealis.tsv")
        recorded = next(permutations(source, panels[source]))[1]
        for panel in PANELS:
            if not panel.startswith(source):
                continue
            for name, labels in permutations(panel, panels[panel]):
                key = f"{panel}.{name}"
                fit = run(args.rsx, table, labels)
                calls.append([key, *fit.values()])
                if fit["sex_system"] != "undifferentiated":
                    for values in locations(table, placed, labels, recorded, fit):
                        places.append([key, *values])
            print(panel, len(panels[panel]), "animals", flush=True)
    args.results.mkdir(exist_ok=True, parents=True)
    for kind, rows in (("calls", calls), ("locations", places)):
        path = args.results / f"xenopus_{kind}.tsv"
        with path.open("w", newline="") as stream:
            csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rsx", default="rsx")
    parser.add_argument("--samples", type=Path, default=HERE / "xenopus_borealis.tsv")
    parser.add_argument("--workdir", type=Path, default=Path.cwd())
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--popmaps", type=Path)
    analyse(parser.parse_args())
