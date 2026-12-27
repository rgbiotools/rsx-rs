"""Assess a sexcheck direction under restricted changes of the labels.

The second principal component of read depth separated the two groups of
black tetra in the nine-species comparison. The restricted permutations
are a sensitivity analysis chosen after looking at the recorded labels.
"""

import argparse
import csv
from math import comb, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

if __package__:
    from .fish_screen import RECORDED, SEED, panel
    from .simulate_ground_truth import read_result, rsx
else:
    from fish_screen import RECORDED, SEED, panel
    from simulate_ground_truth import read_result, rsx


def blocks(values, names, size=6):
    """Sort by score with a fixed orientation even if a PC changes sign."""
    if (
        not len(values)
        or not np.isfinite(values).all()
        or len(names) != len(values)
        or size < 2
    ):
        raise ValueError("invalid scores or block size")
    anchor = max(range(len(values)), key=lambda i: (abs(values[i]), names[i]))
    sign = -1 if values[anchor] < 0 else 1
    order = sorted(range(len(values)), key=lambda i: (sign * values[i], names[i]))
    return [order[start : start + size] for start in range(0, len(order), size)]


def permutations(groups, strata):
    """Keep each block's two sample counts fixed and record the finite support."""
    if sorted(i for block in strata for i in block) != list(range(len(groups))):
        raise ValueError("strata must partition the sample indices")
    if set(groups) != {"M", "F"}:
        raise ValueError("the comparison requires M and F")
    count = prod(comb(len(b), int((groups[b] == "M").sum())) for b in strata)
    if count < 2:
        raise ValueError("no exchangeable labels")
    rng = np.random.default_rng(SEED)
    for k in range(RECORDED):
        labels = groups.copy()
        for b in strata:
            labels[b] = rng.permutation(groups[b])
        yield k, labels, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--popmap", type=Path, required=True)
    parser.add_argument("--rsx", default="rsx")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("threads must be positive")
    names, groups = panel(args.table, args.popmap)
    if "N" in groups:
        parser.error("this comparison requires two labelled groups")
    depths = (1, 2, 5, 10)
    rows = []
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        call = root / "calls.tsv"
        pop = root / "popmap.tsv"

        def record(kind, k, labels, possible, depth):
            pop.write_text("".join(f"{n}\t{g}\n" for n, g in zip(names, labels)))
            rsx(
                args.rsx,
                args.threads,
                "sexcheck",
                "-t",
                str(args.table),
                "-p",
                str(pop),
                "-d",
                str(depth),
                "-G",
                "M,F",
                "-o",
                str(call),
            )
            settings, _ = read_result(call)
            row = dict(
                kind=kind,
                round=k,
                depth=depth,
                possible=possible,
                changed=int((labels != groups).sum()),
                labels="".join(labels),
            )
            for key in (
                "sex_system",
                "depth_check",
                "fit_g1",
                "fit_g2",
                "n_g1_markers",
                "n_g2_markers",
                "opposite_depths",
            ):
                row[key] = settings[key]
            rows.append(row)

        for depth in depths:
            record("recorded", 0, groups, 1, depth)
        rsx(
            args.rsx,
            args.threads,
            "pca",
            "-t",
            str(args.table),
            "-o",
            str(root / "pca"),
            "-d",
            "2",
            "-r",
            "10",
        )
        _, scores = read_result(
            root / "pca" / "sample_scores.tsv", individual=str, PC1=float, PC2=float
        )
        if scores["individual"].tolist() != names:
            raise ValueError("PCA changed the sample order")
        for kind, strata in (
            ("free", [list(range(len(names)))]),
            ("PC1", blocks(scores["PC1"], names)),
            ("PC2", blocks(scores["PC2"], names)),
        ):
            for k, labels, count in permutations(groups, strata):
                record(kind, k, labels, count, 2)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, rows[0].keys(), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
