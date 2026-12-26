#!/usr/bin/env python3
"""Compare the work of the carriage screen on the walleye table (PRJNA548074).

Use the table from process -d 5. The three permutations illustrate the
range of fit counts. They were chosen after timing the full set of 20
and must not be used to estimate an error rate.
"""

import argparse
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from simulate_ground_truth import read_result, rsx


SEED = 20261225
CASES = ("recorded", "largest", "5", "8", "18")


def cluster(depth: np.ndarray) -> np.ndarray:
    """Cluster by shared fragments without access to the sex labels.

    Among markers with at least two reads in at least two fish, measure
    the Jaccard similarity for each pair. Cut the average-linkage tree at
    half the median similarity to the five closest neighbours. Label the
    largest group 1.
    """
    present = depth >= 2
    present = present[present.sum(axis=1) >= 2].astype(np.float64)
    both = present.T @ present
    size = np.diag(both)
    if len(size) < 6 or np.any(size == 0):
        raise ValueError("need five neighbours and shared markers in every fish")
    share = both / (size[:, None] + size[None, :] - both)
    near = np.median(np.sort(share, axis=1)[:, -6:-1])
    tree = linkage(squareform(1.0 - share), method="average")
    raw = fcluster(tree, 1.0 - near / 2, criterion="distance")
    order = sorted(set(raw), key=lambda x: (-int((raw == x).sum()), x))
    return np.array([order.index(x) + 1 for x in raw])


def comparison(labels: np.ndarray, case: str) -> np.ndarray:
    """Permute the named groups in table order. Cases are zero based."""
    if case in ("recorded", "largest"):
        return labels.copy()
    rng = np.random.default_rng(SEED)
    return [rng.permutation(labels) for _ in range(20)][int(case)]


def digest(path: Path) -> str:
    value = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            value.update(chunk)
    return value.hexdigest()


def run(args: argparse.Namespace) -> None:
    table = pd.read_csv(args.table, sep="\t", comment="#")
    names = table.columns[2:]
    sex = pd.read_csv(args.popmap, sep="\t", header=None)
    if (
        sex.shape[1] != 2
        or sex[0].duplicated().any()
        or set(sex[0]) != set(names)
        or set(sex[1]) != {"M", "F"}
    ):
        raise ValueError("expected one M or F label for every sample")
    labels = sex.set_index(0).loc[names, 1].to_numpy()
    depth = table[names].to_numpy(dtype=np.int32)
    groups = cluster(depth)
    folder = args.output / args.case
    folder.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(dict(individual=names, sex=labels, group=groups)).to_csv(
        folder / "groups.tsv", sep="\t", index=False
    )
    keep = groups == 1 if args.case == "largest" else np.ones(len(groups), dtype=bool)
    source = args.table
    if args.case == "largest":
        # Apply the process -d 5 rule again to the retained individuals.
        source = folder / "markers.tsv"
        visible = depth[:, keep].max(axis=1) >= 5
        with source.open("w") as handle:
            handle.write(f"#Number of markers : {visible.sum()}\n")
            table.loc[visible, ["id", "sequence", *names[keep]]].to_csv(
                handle, sep="\t", index=False
            )
    compared = comparison(labels, args.case)[keep]
    popmap = folder / "comparison.tsv"
    popmap.write_text(
        "".join(
            f"{fish}\t{group}\n"
            for fish, group in zip(names[keep], compared, strict=True)
        )
    )
    common = ("-t", str(source), "-p", str(popmap), "-G", "M,F", "-d", "5")
    result = folder / "carriage.tsv"
    start = perf_counter()
    rsx(
        args.rsx,
        args.threads,
        "carriage",
        *common,
        "--tested-only",
        "--all",
        "--exposure",
        str(folder / "exposure.tsv"),
        "-o",
        str(result),
    )
    elapsed = perf_counter() - start
    settings, fitted = read_result(result, id=int, CorrectedP=float, Signif=str)
    if len(fitted["id"]) != int(settings["n_fitted"]):
        raise ValueError("reported and written fit counts differ")
    hit = fitted["Signif"] == "True"
    ids = fitted["id"][hit]
    selected = table.set_index("id").loc[ids]
    # Describe every hit in the original fish, even for a restricted fit.
    counts = pd.DataFrame({"id": ids, "corrected_p": fitted["CorrectedP"][hit]})
    for key, mask in (
        ("outside", groups != 1),
        ("main_m", (groups == 1) & (labels == "M")),
        ("main_f", (groups == 1) & (labels == "F")),
    ):
        counts[key] = (selected[names[mask]] >= 5).sum(axis=1).to_numpy()
    counts.to_csv(folder / "hits.tsv", sep="\t", index=False)
    plain = folder / "signif.tsv"
    rsx(args.rsx, args.threads, "signif", *common, "-o", str(plain))
    other, calls = read_result(plain, id=int)
    if int(other["n_markers"]) != int(settings["n_tested"]):
        raise ValueError("tests count different marker sets")
    record = {
        k: settings[k]
        for k in (
            "n_tested",
            "n_eligible",
            "n_fitted",
            "n_panel",
            "n_axes",
            "axes_explain",
            "excess",
            "excess_eligible",
        )
    }
    record.update(
        case=args.case,
        workers=args.threads,
        fish=int(keep.sum()),
        seconds=round(elapsed, 3),
        carriage=len(ids),
        signif=len(calls["id"]),
        table_sha256=digest(source),
        labels_sha256=digest(popmap),
        result_sha256=digest(result),
    )
    pd.DataFrame([record]).to_csv(folder / "summary.tsv", sep="\t", index=False)
    print(record, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rsx", default="rsx")
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--popmap", type=Path, required=True)
    parser.add_argument("--case", choices=CASES, required=True)
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args())
