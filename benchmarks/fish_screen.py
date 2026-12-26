#!/usr/bin/env python3
"""Repeat the two marker screens for nine species in PRJNA548074.

Start from process -d 5. The popmap names males M and females F. A fish
of unknown sex, N, stays in the depth table and never changes group.
A run writes the recorded labels and 20 permutations, or one of those
comparisons with --round. Rounds 0 to 19 are permutations and 20 keeps
the recorded labels. Power and replication are separate questions.
"""

import argparse
import csv
import tempfile
from pathlib import Path

import numpy as np

if __package__:
    from .simulate_ground_truth import read_result, rsx
else:
    from simulate_ground_truth import read_result, rsx


SEED = 20261225
SPECIES = (
    "abdominalis",
    "aesculapii",
    "albolineatus",
    "choprae",
    "kyathit",
    "oculatus",
    "rossii",
    "ternetzi",
    "vitreus",
)
RECORDED = 20
LEVEL = 0.05 / (2 * len(SPECIES))


def panel(table: Path, popmap: Path) -> tuple[list[str], np.ndarray]:
    with table.open() as handle:
        header = next(line for line in handle if not line.startswith("#"))
    names = header.rstrip("\r\n").split("\t")[2:]
    with popmap.open() as handle:
        entries = list(csv.reader(handle, delimiter="\t"))
    groups = {name: group for name, group in entries}
    if (
        len(names) != len(groups)
        or len(groups) != len(entries)
        or set(names) != set(groups)
        or not {"M", "F"} <= set(groups.values()) <= {"M", "F", "N"}
    ):
        raise ValueError("expected one label per fish and both M and F")
    return names, np.array([groups[name] for name in names])


def comparisons(groups: np.ndarray) -> dict[int, np.ndarray]:
    rng = np.random.default_rng(SEED)
    known = groups != "N"
    result = {}
    for k in range(RECORDED):
        result[k] = groups.copy()
        result[k][known] = rng.permutation(groups[known])
    result[RECORDED] = groups.copy()
    return result


def flag_value(value: str) -> bool:
    if value.lower() not in {"true", "false"}:
        raise ValueError(f"invalid result flag {value}")
    return value.lower() == "true"


def hits(result: Path, flag: str) -> tuple[dict, int, int]:
    settings, table = read_result(result, CorrectedP=float, **{flag: flag_value})
    p = table["CorrectedP"]
    if not (np.isfinite(p) & (p >= 0) & (p <= 1)).all():
        raise ValueError(f"invalid corrected p-value in {result.name}")
    if "n_fitted" in settings and int(settings["n_fitted"]) != len(p):
        raise ValueError("reported and written fit counts differ")
    below = table[flag].astype(bool)
    return settings, int(below.sum()), int((below & (p <= LEVEL)).sum())


def screen(args, names, groups, k, depth, work):
    population = work / "sexes.tsv"
    population.write_text("".join(f"{n}\t{g}\n" for n, g in zip(names, groups)))
    shared = ("-t", str(args.table), "-p", str(population), "-G", "M,F")
    result = work / "output.tsv"

    def run(command, minimum, *extra):
        rsx(
            args.rsx,
            args.threads,
            command,
            *shared,
            "-o",
            str(result),
            "-d",
            str(minimum),
            *extra,
        )

    run("sexcheck", depth)
    sex, _ = read_result(result)
    run("signif", depth)
    test, called = read_result(result, id=int)
    run("triage", depth)
    _, classified = read_result(
        result, id=int, Strict_Call=flag_value, Posterior_Call=flag_value
    )
    strict = classified["Strict_Call"].astype(bool)
    if not np.array_equal(np.sort(classified["id"][strict]), np.sort(called["id"])):
        raise ValueError("signif and the strict calls of triage differ")
    _, present, qualified = hits(result, "Strict_Call")
    run("carriage", 5, "--tested-only", "--all")
    fitted, carried, qualified_carried = hits(result, "Signif")
    if depth == 5 and test["n_markers"] != fitted["n_tested"]:
        raise ValueError("different correction denominators at the same depth")
    row = {
        "species": args.species,
        "round": "recorded" if k == RECORDED else k,
        "males": int((groups == "M").sum()),
        "females": int((groups == "F").sum()),
        "unknown": int((groups == "N").sum()),
        "min_depth": depth,
        "signif_tests": test["n_markers"],
        "signif": present,
        "signif_qualified": qualified,
        "posterior": int(classified["Posterior_Call"].sum()),
        "carriage": carried,
        "carriage_qualified": qualified_carried,
    }
    for key in ("n_tested", "n_fitted", "n_axes", "axes_explain", "excess"):
        row[key] = fitted[key]
    for key in (
        "sex_system",
        "depth_check",
        "fit_g1",
        "fit_g2",
        "n_g1_markers",
        "n_g2_markers",
        "opposite_depths",
    ):
        row[key] = sex[key]
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", required=True, choices=SPECIES)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--popmap", type=Path, required=True)
    parser.add_argument("--rsx", default="rsx")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--round", type=int, choices=range(RECORDED + 1))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    names, groups = panel(args.table, args.popmap)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        path = work / "depth.tsv"
        rsx(
            args.rsx,
            args.threads,
            "depth",
            "-t",
            str(args.table),
            "-p",
            str(args.popmap),
            "-o",
            str(path),
        )
        _, summary = read_result(path, Median_depth=float)
        depth = 5 if np.median(summary["Median_depth"]) >= 20 else 2
        rows = [
            screen(args, names, labels, k, depth, work)
            for k, labels in comparisons(groups).items()
            if args.round is None or args.round == k
        ]
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, rows[0].keys(), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
