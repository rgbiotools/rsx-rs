#!/usr/bin/env python3
# GPL-3.0-or-later
# Copyright 2024--present rsx-rs developers
"""RADSex and the rsx commands on the same tables of real fish.

The number of hits does not say which method is right. Three things do:

- the place of the hits, in species with a known sex chromosome (`recorded`);
- hits when the recorded sexes are put in random order, where every hit is false
  (`shuffled`), also when a library goes with the sex (`library`) and when one sex was
  sequenced to a fifth of the depth (`shallow`);
- markers with known carriers that are planted into the table with the shuffled sexes
  (`planted`), which also says whether this table would have shown markers of the sex. They
  have the reads of tags that nearly every fish shows, so they are the easiest to find.

    compare_sex_marker_methods.py all --rsx rsx --radsex radsex       all species in WORKDIR
    compare_sex_marker_methods.py run --species cod --design shuffled one part, for a job array
    compare_sex_marker_methods.py summary                             the table of all parts
    compare_sex_marker_methods.py p-values --rsx rsx --radsex radsex  the p-values of both

WORKDIR/DATASET holds `markers_table.tsv`, `popmap.tsv` and, where the place counts,
`genome.fa`. `run_literature_benchmarks.py` makes the first two from the public reads.
`known_sex_chromosomes.tsv` lists the species, the assemblies and the places.
"""

from __future__ import annotations

import argparse
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from simulate_ground_truth import (  # noqa: E402
    COMMANDS,
    MIN_DEPTHS,
    RULES,
    calls,
    p_values,
    read_csv,
    read_result,
    rsx,
    signif_p,
    write_csv,
    write_lines,
    write_shown,
)

DESIGNS = ("recorded", "shuffled", "library", "shallow", "planted")
ROUNDS = 20
# The library that is planted loses all but this share of the reads of a third of the markers
LOST = 0.05
SHALLOW = 0.2
# Planted markers of each class, and the share of one sex that has them
PLANTED = 100
SHARES = {"all": 1.0, "p80": 0.8, "p60": 0.6}
RUN = ["species", "design", "round", "tool", "command", "rule", "min_depth"]
COUNTS = ["tested", "hits", "placed", "on_place", "top_contig", "on_top"]
COUNTS += [f"found_{name}" for name in SHARES] + ["false", "axes_explain", "excess"]


@dataclass
class Table:
    """A marker depth table with the recorded sexes. `male` is true for the first group."""

    ids: np.ndarray
    sequences: list[str]
    fish: list[str]
    reads: np.ndarray
    male: np.ndarray
    groups: tuple[str, str]


def read_table(folder: Path) -> Table:
    with open(folder / "markers_table.tsv") as handle:
        line = next(handle)
        while line.startswith("#"):
            line = next(handle)
        fish = line.rstrip("\n").split("\t")[2:]
        ids, sequences, reads = [], [], []
        for line in handle:
            name, sequence, rest = line.rstrip("\n").split("\t", 2)
            ids.append(int(name))
            sequences.append(sequence)
            reads.append(np.fromstring(rest, dtype=np.int64, sep="\t"))
    lines = (folder / "popmap.tsv").read_text().splitlines()
    labelled = [line.split("\t")[:2] for line in lines if line]
    sex = dict(labelled)
    if (
        len(sex) != len(labelled)
        or len(set(fish)) != len(fish)
        or set(sex) != set(fish)
    ):
        raise ValueError(f"{folder}: expected exactly one sex per sample")
    if len(set(ids)) != len(ids) or any(len(row) != len(fish) for row in reads):
        raise ValueError(f"{folder}: duplicate marker or incorrect number of depths")
    groups = sorted(set(sex.values()), key=lambda g: g[:1].lower() != "m")
    if [g[:1].lower() for g in groups] != ["m", "f"]:
        raise ValueError(f"{folder}: expected male and female labels")
    male = np.array([sex[name] == groups[0] for name in fish])
    return Table(np.array(ids), sequences, fish, np.array(reads), male, tuple(groups))


def write_input(
    table: Table, reads: np.ndarray, male: np.ndarray, strata: np.ndarray, work: Path
) -> None:
    """The files of one run, with these reads, these sexes and these strata."""
    shown = np.flatnonzero(reads.max(1) > 0)
    lines = [f"#Number of markers : {len(shown)}"]
    lines.append("\t".join(["id", "sequence", *table.fish]))
    for i in shown:
        row = "\t".join(map(str, reads[i].tolist()))
        lines.append(f"{table.ids[i]}\t{table.sequences[i]}\t{row}")
    write_lines(work / "markers.tsv", lines)
    write_sexes(table, male, strata, np.ones(len(male), bool), work)


def write_sexes(
    table: Table, male: np.ndarray, strata: np.ndarray, use: np.ndarray, work: Path
) -> None:
    rows = [
        (name, table.groups[0 if own else 1], stratum)
        for name, own, stratum, kept in zip(table.fish, male, strata, use)
        if kept
    ]
    write_lines(work / "popmap.tsv", [f"{name}\t{sex}" for name, sex, _ in rows])
    write_lines(work / "strata.tsv", [f"{name}\t{own}" for name, _, own in rows])


def radsex(program: str, work: Path, out: str, d: int, groups: str, *more: str) -> Path:
    """Run `radsex signif`, with its Bonferroni correction unless `more` turns it off."""
    args = ["-t", str(work / "markers.tsv"), "-p", str(work / "popmap.tsv")]
    args += ["-d", str(d), "-G", groups, "-o", str(work / out), *more]
    done = subprocess.run([program, "signif", *args], capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(
            f"radsex signif returned {done.returncode}: {(done.stderr + done.stdout)[-800:]}"
        )
    return work / out


def every_method(
    args: argparse.Namespace, table: Table, work: Path
) -> dict[tuple, tuple]:
    """Settings and hits of each tool, command, rule and least depth on the table in `work`."""
    groups = ",".join(table.groups)
    out = {}
    for d in MIN_DEPTHS:
        path = radsex(args.radsex, work, "radsex.tsv", d, groups)
        own = read_result(path, id=int)[1]["id"]
        out["RADSex", "signif", "bonferroni", d] = ({}, own)
        # Carriage uses the reads themselves, but its screen and the number
        # of tests depend on the least depth.
        found, _ = calls(args.rsx, args.threads, work, d, groups, COMMANDS)
        for (command, rule), (settings, hits, _) in found.items():
            out["rsx", command, rule, d] = (settings, hits)
    return out


def places(
    args: argparse.Namespace, folder: Path, table: Table, hits: set, work: Path
) -> dict:
    """The contig of each hit that `rsx map` places in the genome of the species."""
    genome = folder / "genome.fa"
    if not genome.exists() or not hits:
        return {}
    row = {int(marker): i for i, marker in enumerate(table.ids)}
    own = np.array([row[marker] for marker in sorted(hits)])
    some = Table(
        table.ids[own],
        [table.sequences[i] for i in own],
        table.fish,
        table.reads[own],
        table.male,
        table.groups,
    )
    write_input(some, some.reads, table.male, np.zeros(len(table.fish), int), work)
    options = ["-t", str(work / "markers.tsv"), "-p", str(work / "popmap.tsv")]
    options += ["-g", str(genome), "-o", str(work / "map.tsv"), "-Q", "0"]
    rsx(args.rsx, args.threads, "map", *options)
    columns = read_result(work / "map.tsv", Marker_id=int, Contig=str)[1]
    return dict(
        zip(columns["Marker_id"].astype(int).tolist(), columns["Contig"].tolist())
    )


def plant(table: Table, male: np.ndarray, rng: np.random.Generator) -> Table:
    """The table with markers that only males have.

    Each has the reads of a tag that nearly every fish shows, thinned to one copy of two. So
    it has the depth, the libraries and the unevenness of the real reads. A tag that a library
    loses or that has few reads is never chosen, so the power is the one for the best tags.
    """
    common = np.flatnonzero((table.reads > 0).mean(1) >= 0.9)
    chosen = rng.choice(common, PLANTED * len(SHARES), replace=False)
    share = np.repeat(list(SHARES.values()), PLANTED)
    has = male & (rng.random((len(chosen), len(male))) < share[:, None])
    reads = np.where(has, rng.binomial(table.reads[chosen], 0.5), 0)
    first = int(table.ids.max()) + 1
    length = len(table.sequences[0])
    letters = np.array(list("ACGT"))[rng.integers(0, 4, (len(chosen), length))]
    return Table(
        np.concatenate([table.ids, first + np.arange(len(chosen))]),
        table.sequences + ["".join(row) for row in letters],
        table.fish,
        np.concatenate([table.reads, reads]),
        male,
        table.groups,
    )


def one_round(
    args: argparse.Namespace, table: Table, design: str, number: int
) -> list[dict]:
    """The sexes in random order, one run of every method, and what it reports."""
    seed = [20261225, DESIGNS.index(design), number]
    # Round k has the same order of the sexes in every design
    male = np.random.default_rng([20261225, number]).permutation(table.male)
    rng = np.random.default_rng(seed)
    n = len(male)
    strata = np.zeros(n, int)
    reads, changed = table.reads, table
    if design == "library":
        for group, share in ((np.flatnonzero(male), 0.2), (np.flatnonzero(~male), 0.8)):
            strata[rng.permutation(group)[: round(len(group) * share)]] = 1
        block = np.ix_(rng.random(len(reads)) < 1 / 3, strata == 1)
        reads = reads.copy()
        reads[block] = rng.binomial(reads[block], LOST)
    elif design == "shallow":
        reads = reads.copy()
        reads[:, male] = rng.binomial(reads[:, male], SHALLOW)
    elif design == "planted":
        changed = plant(table, male, rng)
        reads = changed.reads
    first = int(table.ids.max()) + 1
    rows = []
    with tempfile.TemporaryDirectory(prefix="rsx-methods-") as folder:
        work = Path(folder)
        write_input(changed, reads, male, strata, work)
        for key, (settings, hits) in every_method(args, table, work).items():
            row = dict(zip(RUN, (args.species, design, number, *key)))
            row |= {"tested": tested(settings), "hits": len(hits)}
            row["false"] = int((hits < first).sum())
            if design == "planted":
                which, counts = np.unique(
                    (hits[hits >= first] - first) // PLANTED, return_counts=True
                )
                of = dict(zip(which.tolist(), counts.tolist()))
                row |= {f"found_{name}": of.get(k, 0) for k, name in enumerate(SHARES)}
            row |= {name: settings.get(name, "") for name in ("axes_explain", "excess")}
            rows.append(row)
    print(args.species, design, number, flush=True)
    return rows


def tested(settings: dict[str, str]) -> str:
    """The number of markers that a result of rsx says it has tested."""
    return settings.get("n_tested", settings.get("n_markers", ""))


def recorded(
    args: argparse.Namespace, table: Table, folder: Path, known: dict
) -> list[dict]:
    """The recorded sexes, and once more without the fish whose chromosomes differ from them."""
    reversed_ = [
        name for name in known["sex_reversed"].split(",") if name in table.fish
    ]
    use = {"recorded": np.ones(len(table.fish), bool)}
    if reversed_:
        use["agreeing"] = ~np.isin(table.fish, reversed_)
    rows, results = [], {}
    with tempfile.TemporaryDirectory(prefix="rsx-methods-") as name:
        work = Path(name)
        strata = np.zeros(len(table.fish), int)
        write_input(table, table.reads, table.male, strata, work)
        for design, own in use.items():
            write_sexes(table, table.male, strata, own, work)
            results[design] = every_method(args, table, work)
        hits = {
            int(i)
            for found in results.values()
            for _, own in found.values()
            for i in own
        }
        contig = places(args, folder, table, hits, work)
    for design, found in results.items():
        for key, (settings, own) in found.items():
            row = dict(zip(RUN, (args.species, design, 0, *key)))
            row |= {"tested": tested(settings), "hits": len(own)}
            if contig or (folder / "genome.fa").exists():
                at = Counter(contig[int(i)] for i in own if int(i) in contig)
                row["placed"] = at.total()
                if known["place"] != ".":
                    row["on_place"] = at[known["place"]]
                if at:
                    row["top_contig"], row["on_top"] = at.most_common(1)[0]
            row |= {name: settings.get(name, "") for name in ("axes_explain", "excess")}
            rows.append(row)
    print(args.species, "recorded", flush=True)
    return rows


def run(args: argparse.Namespace, known: dict) -> None:
    folder = args.workdir / known["dataset"]
    table = read_table(folder)
    if (int(table.male.sum()), int((~table.male).sum())) != (
        int(known["males"]),
        int(known["females"]),
    ):
        raise ValueError(f"{args.species}: sample counts do not match the study")
    print(
        args.species,
        len(table.ids),
        "markers",
        table.male.sum(),
        "of",
        len(table.male),
        flush=True,
    )
    if args.design == "recorded":
        rows = recorded(args, table, folder, known)
    else:
        with ThreadPoolExecutor(args.workers) as pool:
            jobs = [
                pool.submit(one_round, args, table, args.design, k)
                for k in range(args.rounds)
            ]
            rows = [row for job in jobs for row in job.result()]
    write_csv(args.parts / f"{args.species}.{args.design}.csv", rows, [*RUN, *COUNTS])


# --- Summary ------------------------------------------------------------------------------

SUMMARY = ["species", "males", "females", "tool", "command", "rule", "min_depth"]
SUMMARY += ["tested", "hits", "placed", "on_place", "top_contig", "on_top"]
SUMMARY += ["agreeing_tested", "agreeing_hits", "agreeing_placed", "agreeing_on_place"]
SUMMARY += ["rounds", *(f"{design}_with_false" for design in DESIGNS[1:4])]
SUMMARY += [f"{design}_false" for design in DESIGNS[1:4]]
SUMMARY += [f"power_{name}" for name in SHARES] + ["axes_explain", "excess"]


def summary(args: argparse.Namespace, every: dict[str, dict]) -> None:
    """One row per method, with the same rounds of all four controls."""
    runs = []
    for species in every:
        for design in DESIGNS:
            path = args.parts / f"{species}.{design}.csv"
            if not path.is_file():
                sys.exit(f"missing comparison: {path}")
            part = read_csv(path)
            if not part or any(
                row["species"] != species
                or not (
                    row["design"] == design
                    or (design == "recorded" and row["design"] == "agreeing")
                )
                for row in part
            ):
                sys.exit(f"empty or misplaced comparison: {path}")
            runs.extend(part)
    groups = defaultdict(lambda: defaultdict(list))
    for row in runs:
        key = tuple(
            row[name] for name in ("species", "tool", "command", "rule", "min_depth")
        )
        groups[key][row["design"]].append(row)
    expected_keys = {
        (species, tool, command, rule, str(d))
        for species in every
        for tool, command, rule in (
            ("RADSex", "signif", "bonferroni"),
            *(("rsx", command, rule) for command, rule in RULES),
        )
        for d in MIN_DEPTHS
    }
    if groups.keys() != expected_keys:
        sys.exit(
            f"unexpected or missing methods: {sorted(groups.keys() ^ expected_keys)}"
        )
    lines = []
    for (species, *method), designs in groups.items():
        for design in DESIGNS:
            rounds = sorted(int(row["round"]) for row in designs[design])
            expected = [0] if design == "recorded" else list(range(args.rounds))
            if rounds != expected:
                sys.exit(f"incomplete rounds for {species}, {design}, {method}")
        agrees = int(every[species]["sex_reversed"] != ".")
        if [int(row["round"]) for row in designs["agreeing"]] != [0] * agrees:
            sys.exit(f"incomplete sex comparison for {species}, {method}")
        line = {"species": species, **dict(zip(SUMMARY[3:7], method))}
        line |= {name: every[species][name] for name in ("males", "females")}
        for row in designs["recorded"]:
            line |= {name: row[name] for name in COUNTS[:6]}
            line |= {name: row[name] for name in ("axes_explain", "excess")}
        for row in designs["agreeing"]:
            line |= {
                f"agreeing_{k}": row[k]
                for k in ("tested", "hits", "placed", "on_place")
            }
        for design in DESIGNS[1:4]:
            false = [int(row["false"]) for row in designs[design]]
            if false:
                line["rounds"] = len(false)
                line[f"{design}_with_false"] = sum(n > 0 for n in false)
                line[f"{design}_false"] = sum(false)
        for name in SHARES if designs["planted"] else ():
            found = [int(row[f"found_{name}"]) for row in designs["planted"]]
            line[f"power_{name}"] = f"{np.mean(found) / PLANTED:.3f}"
        lines.append(line)
    write_csv(args.results / "sex_marker_methods_runs.csv.gz", runs, [*RUN, *COUNTS])
    write_csv(args.results / "sex_marker_methods.csv", lines, SUMMARY)
    print(f"{len(runs)} runs of {len(lines)} species and methods in {args.results}")


P_VALUES = ["males", "females", "with_males", "with_females", "exact", "rsx", "radsex"]


def yates_p(males: int, females: int, m: int, f: int) -> float:
    """The chi-squared test with the correction of Yates, by its formula.

    With one degree of freedom the tail of the distribution is a complementary error function.
    """
    n, shown = males + females, m + f
    if shown in (0, n):
        return 1.0
    apart = max(abs(m * (females - f) - f * (males - m)) - n / 2, 0)
    x = n * apart**2 / (shown * (n - shown) * males * females)
    return math.erfc(math.sqrt(x / 2))


def carrier_counts(males: int, females: int) -> list[tuple[int, int]]:
    """Every pair of counts with at least one carrier and one noncarrier.

    RADSex 1.2.0 divides by the number of markers in one percent of the
    table in its progress display. A table of the male-only cases is too
    short for that calculation. The full grid also checks the other tail
    and markers in both groups. Both programs run without a correction.
    """
    pairs = [
        (m, f)
        for f in range(females + 1)
        for m in range(males + 1)
        if 0 < m + f < males + females
    ]
    if len(pairs) < 100:
        raise ValueError(
            "RADSex 1.2.0 needs at least 100 markers for progress reporting"
        )
    return pairs


def compare_p_values(args: argparse.Namespace, every: dict[str, dict]) -> None:
    """Compare uncorrected tails at the group sizes of each species."""
    rows = []
    sizes = dict.fromkeys((int(r["males"]), int(r["females"])) for r in every.values())
    for males, females in sizes:
        shown = carrier_counts(males, females)
        exact = [yates_p(males, females, *pair) for pair in shown]
        own = signif_p(args.rsx, (males, females), shown, "chisq")
        with tempfile.TemporaryDirectory(prefix="rsx-methods-") as folder:
            work = Path(folder)
            write_shown(work, (males, females), shown)
            radsex(args.radsex, work, "radsex.fa", 1, "M,F", "-a", "-C", "-S", "1")
            other = p_values(work, len(shown), "radsex.fa")
        for program, values in (("rsx", own), ("RADSex", other)):
            if any(not 0 <= p <= 1 for p in values):
                raise ValueError(f"{program} returned an invalid probability")
            for pair in [(males, 0), (0, females)]:
                i = shown.index(pair)
                if exact[i] < 0.05 and values[i] == 1:
                    raise ValueError(f"{program} omitted the positive control {pair}")
        for pair, *p in zip(shown, exact, own, other, strict=True):
            values = (males, females, *pair, *(f"{value:.6g}" for value in p))
            rows.append(dict(zip(P_VALUES, values)))
    write_csv(args.results / "radsex_p_values.csv", rows, P_VALUES)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    every = {
        row["species"]: row for row in read_known(HERE / "known_sex_chromosomes.tsv")
    }
    parser.add_argument("command", choices=["all", "run", "summary", "p-values"])
    parser.add_argument("--species", choices=list(every))
    parser.add_argument("--design", choices=DESIGNS)
    parser.add_argument("--workdir", type=Path, default=HERE / "literature-workdir")
    parser.add_argument("--parts", type=Path, default=HERE / "methods-parts")
    parser.add_argument("--results", type=Path, default=HERE / "results")
    parser.add_argument("--rsx", default="rsx")
    parser.add_argument("--radsex", default="radsex")
    parser.add_argument("--rounds", type=int, default=ROUNDS)
    parser.add_argument(
        "--threads", type=int, default=4, help="threads of each rsx run"
    )
    cores = os.cpu_count() or 4
    parser.add_argument("--workers", type=int, default=max(1, cores // 4))
    args = parser.parse_args()
    if args.command == "run":
        if not (args.species and args.design):
            parser.error("run needs --species and --design")
        run(args, every[args.species])
    if args.command == "all":
        for args.species, known in every.items():
            for args.design in DESIGNS:
                run(args, known)
    if args.command in ("all", "summary"):
        summary(args, every)
    if args.command in ("all", "p-values"):
        compare_p_values(args, every)


def read_known(path: Path) -> list[dict[str, str]]:
    lines = [line for line in path.read_text().splitlines() if not line.startswith("#")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


if __name__ == "__main__":
    main()
