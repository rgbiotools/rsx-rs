# GPL-3.0-or-later
# Copyright 2024--present rsx-rs developers
"""How often the kinds that `rsx classify` names are right, on simulated tables.

`simulate` writes a depth table, a population map and the true kind of every
marker. `evaluate` compares the output of `rsx classify` with these kinds.

- `model`: frequencies, copies and reads follow the copy model, so a kind with a
  stated probability of 0.9 has to be right in nine of ten cases.
- `varied`: every place has its own spread of depth and shares, and the bias has
  another distribution. The strata form two pairs, each of them has its own
  distance to the others, and X and Y differ more between strata than other
  chromosomes do, as they have fewer copies in a population. The number of copies
  elsewhere differs between individuals. The model knows none of this.

In both, the same individuals have the wrong label at every marker.

Run:

    python scripts/classify_calibration.py simulate varied 1 FOLDER
    rsx classify -t FOLDER/table.tsv -p FOLDER/popmap.tsv -o FOLDER/kinds.tsv \\
        --groups M,F --heterogametic M --markers FOLDER/truth.tsv
    python scripts/classify_calibration.py evaluate FOLDER...

with `uv run --with numpy` in front of `python`.
"""

import csv
import sys
from collections import Counter
from pathlib import Path

import numpy as np

STRATA, PER_SEX, LENGTH = 4, 18, 100
LINKED, UNLINKED, COMMON = 1000, 5000, 2000
LABEL_ERROR = 0.05
# F_ST between the strata of `model`. In `varied`, F_ST of each pair of strata to
# the ancestor of both pairs, and of each stratum to the ancestor of its pair.
FST = 0.1
PAIR_FST, STRATUM_FST = (0.05, 0.2), (0.02, 0.1, 0.05, 0.3)
# Copies of a chromosome in a population, relative to those of an autosome.
AUTOSOME, X, Y = 1, 3 / 4, 1 / 4
# Values of a table from double-digest RAD-seq, the defaults of the read model.
SHAPE, SPREAD, BIAS_SD, BACKGROUND = 3.0, 0.01, 0.14, 0.0035
ERRORS_TO_TAG, ERRORS_FROM_TAG = 3e-4, 0.0065
# Sequences with one error in the tag, each as common as the other version.
ERROR_SEQUENCES = 20
KINDS = ["YW-only", "YW-version", "YW-repeat", "XZ-shared", "XZ-linked", "unlinked"]
# How many X and how many Y chromosomes carry the tag.
PATTERNS = [
    ("none", "all"),
    ("none", "some"),
    ("all", "none"),
    ("some", "none"),
    ("some", "all"),
    ("all", "some"),
    ("some", "some"),
]
RESTS = ["other", "nothing", "both"]


class Panel:
    """Individuals of four strata and the reads of places in their genomes."""

    def __init__(self, varied, seed):
        self.rng = np.random.default_rng(seed)
        self.varied = varied
        self.stratum = np.repeat(np.arange(STRATA), 2 * PER_SEX)
        self.male = np.tile(np.repeat([True, False], PER_SEX), STRATA)
        self.n = len(self.male)
        self.recorded = self.male ^ (self.rng.random(self.n) < LABEL_ERROR)
        self.size = self.rng.lognormal(0, 0.5, self.n)

    def scatter(self, frequency, fst):
        """Beta distributions around frequencies, with the variance F_ST q (1 - q)."""
        q = np.clip(frequency, 1e-9, 1 - 1e-9)
        total = (1 - np.array(fst)) / fst
        return self.rng.beta(q * total, (1 - q) * total)

    def shares(self, copies):
        """One frequency for each stratum, on a chromosome with so many copies."""
        common = self.rng.beta(0.5, 0.5, 1)
        if not self.varied:
            return self.scatter(common, np.full(STRATA, FST))
        # The fewer copies a population has, the faster a frequency drifts.
        pair, stratum = (1 - (1 - np.array(fst)) ** (1 / copies) for fst in (PAIR_FST, STRATUM_FST))
        return self.scatter(np.repeat(self.scatter(common, pair), STRATA // 2), stratum)

    def chromosomes(self, carried, rest, copies):
        """Frequencies of tag, other version and nothing in each stratum."""
        tag = {"none": np.zeros(STRATA), "all": np.ones(STRATA)}.get(carried)
        tag = self.shares(copies) if tag is None else tag
        silent = {"other": np.zeros(STRATA), "nothing": np.ones(STRATA)}.get(rest)
        silent = self.shares(copies) if silent is None else silent
        return np.stack([tag, (1 - tag) * (1 - silent), (1 - tag) * silent], 1)

    def genotypes(self, x, y):
        """Copies of the tag and of the other version in every individual."""
        first = np.array([self.rng.choice(3, p=x[s]) for s in self.stratum])
        second = np.array(
            [self.rng.choice(3, p=(y if male else x)[s]) for s, male in zip(self.stratum, self.male)]
        )
        return tuple((first == version) * 1 + (second == version) for version in (0, 1))

    def place(self):
        """Shape of the depth, spread of the shares and bias of one place."""
        rng = self.rng
        if not self.varied:
            width = 0.25 if rng.random() < 0.9 else 3
            return SHAPE, SPREAD, rng.normal(0, width * BIAS_SD)
        return (
            rng.lognormal(np.log(SHAPE), 0.4),
            np.clip(rng.gamma(0.4, SPREAD / 0.4), 1e-5, 0.3),
            BIAS_SD / 3**0.5 * rng.standard_t(3),
        )

    def reads(self, tag, other, copies, two_versions):
        """Reads of the tag, of the other version and of errors in the tag."""
        rng = self.rng
        shape, spread, bias = self.place()
        if self.varied:
            copies = copies * rng.lognormal(0, 0.1, self.n)
        tag, other = tag + BACKGROUND, other + copies + BACKGROUND * two_versions
        errors = ERRORS_FROM_TAG * tag
        of_tag = (tag + ERRORS_TO_TAG * other) * np.exp(bias / 2)
        of_other = (other + errors) * np.exp(-bias / 2)
        depth = rng.lognormal(np.log(12), 0.5) * self.size * rng.gamma(shape, 1 / shape, self.n)
        total = rng.poisson(depth * (of_tag + of_other))
        share, sum_of_both = of_tag / (of_tag + of_other), (1 - spread) / spread
        seen = rng.binomial(total, rng.beta(share * sum_of_both, (1 - share) * sum_of_both))
        # A few of the errors turn the tag into the other version.
        elsewhere = (1 - ERRORS_TO_TAG / ERRORS_FROM_TAG) * errors / (other + errors)
        wrong = rng.binomial(total - seen, elsewhere)
        each = np.full(ERROR_SEQUENCES, 1 / ERROR_SEQUENCES)
        return [seen, total - seen - wrong, *rng.multinomial(wrong, each).T]

    def sequences(self):
        """A tag, another version with up to three substitutions, and errors."""
        tag = self.rng.integers(0, 4, LENGTH)
        at = self.rng.permutation(LENGTH)
        changes = [at[: self.rng.integers(1, 4)], *at[3 : 3 + ERROR_SEQUENCES, None]]
        yield "".join("ACGT"[base] for base in tag)
        for change in changes:
            version = tag.copy()
            version[change] += self.rng.integers(1, 4, len(change))
            yield "".join("ACGT"[base % 4] for base in version)


def kind_of(on_x, rest_of_x, on_y, copies):
    if on_x == "all" or on_y == "none":
        return "XZ-linked"
    if on_x == "some":
        return "XZ-shared"
    if copies:
        return "YW-repeat"
    return "YW-only" if rest_of_x == "nothing" else "YW-version"


def simulate(varied, seed, folder):
    panel = Panel(varied, seed)
    rng, rows, truth = panel.rng, [], []

    def add(name, tag, other, copies=0, two_versions=True):
        reads = panel.reads(tag, other, copies, two_versions)
        for number, (sequence, row) in enumerate(zip(panel.sequences(), reads)):
            if row.any():
                version = "ab"[number] if number < 2 else f"e{number - 1}"
                rows.append(f"{name}{version}\t{sequence}\t" + "\t".join(map(str, row)))

    for number in range(COMMON):
        add(f"common{number}", np.full(panel.n, 2), 0, two_versions=False)
    for number in range(UNLINKED):
        frequency = panel.shares(AUTOSOME)
        x = np.stack([frequency, 1 - frequency, np.zeros(STRATA)], 1)
        add(f"unlinked{number}", *panel.genotypes(x, x))
    while len(truth) < LINKED:
        on_x, on_y = PATTERNS[rng.integers(len(PATTERNS))]
        rest_of_x, rest_of_y = rng.choice(RESTS, 2)
        copies = 0
        if rng.random() < 1 / 3:
            copies = round(2 ** rng.uniform(1, 8)) if varied else 2 ** int(rng.integers(1, 9))
        x, y = panel.chromosomes(on_x, rest_of_x, X), panel.chromosomes(on_y, rest_of_y, Y)
        name = f"linked{len(truth)}"
        add(name, *panel.genotypes(x, y), copies)
        kind = kind_of(on_x, rest_of_x, on_y, copies)
        shares = (f"{share.mean():.6f}" for share in (x[:, 0], x[:, 2], y[:, 0]))
        truth.append("\t".join([f"{name}a", kind, str(copies), *shares]))

    folder.mkdir(parents=True, exist_ok=True)
    names = [f"i{i}" for i in range(panel.n)]
    header = f"#Number of markers : {len(rows)}\nid\tsequence\t" + "\t".join(names)
    (folder / "table.tsv").write_text("\n".join([header, *rows]) + "\n")
    labels = [
        f"{name}\t{'M' if male else 'F'}\tstratum{stratum}\n"
        for name, male, stratum in zip(names, panel.recorded, panel.stratum)
    ]
    (folder / "popmap.tsv").write_text("".join(labels))
    (folder / "truth.tsv").write_text("\n".join(["id\tkind\tcopies\ton_x\tsilent_x\ton_y", *truth]) + "\n")


def table_of(path):
    with open(path) as handle:
        return list(csv.DictReader((line for line in handle if line[0] != "#"), delimiter="\t"))


def print_shares(rows, what):
    """How the shares of chromosomes with the tag compare with the true ones."""
    print(f"\n{what}\tmarkers\tmean difference\troot mean square\twithin the limit of 95 %")
    for column, true, limit in (
        ("XZ_Frequency", "on_x", "XZ_Upper95"),
        ("XZ_Silent", "silent_x", None),
        ("YW_Frequency", "on_y", "YW_Lower95"),
    ):
        # Shares of zero and one lie within any limit.
        chosen = [
            (float(row[column]), float(known[true]), float(row[limit]) if limit else np.nan)
            for row, known in rows
            if row[column] != "NA" and 0 < float(known[true]) < 1
        ]
        if not chosen:
            continue
        found, expected, limits = np.array(chosen).T
        kept = limits >= expected if column.startswith("XZ") else limits <= expected
        print(
            column,
            len(chosen),
            f"{np.mean(found - expected):+.4f}",
            f"{np.mean((found - expected) ** 2) ** 0.5:.4f}",
            f"{kept.mean():.4f}" if limit else "",
            sep="\t",
        )


def evaluate(folders):
    named, listed, copies_found = [], [], []
    for folder in folders:
        truth = {row["id"]: row for row in table_of(folder / "truth.tsv")}
        for row in table_of(folder / "kinds.tsv"):
            known = truth.get(row["id"])
            significant = float(row["CorrectedP"]) < 0.05
            if known:
                listed.append((row, known, significant))
            if not significant or not (known or row["id"].startswith("unlinked")):
                continue
            true = known["kind"] if known else "unlinked"
            if known:
                copies_found.append((int(known["copies"]) > 0, float(row["P_Copies_Elsewhere"]) > 0.5))
            posterior = [float(row[f"P_{kind}"]) for kind in KINDS]
            best = int(np.argmax(posterior))
            named.append((KINDS[best], posterior[best], true, posterior[KINDS.index(true)]))
    stated = np.array([p for _, p, _, _ in named])
    right = np.array([kind == true for kind, _, true, _ in named])
    print(f"{len(named)} significant markers in {len(folders)} tables")
    print("stated probability\tmarkers\tmean\tright")
    limits = [0, 0.5, 0.8, 0.9, 0.95, 0.99, 1.000001]
    for low, high in zip(limits, limits[1:]):
        chosen = (stated >= low) & (stated < high)
        if chosen.any():
            print(
                f"{low} to {min(high, 1)}\t{chosen.sum()}\t{stated[chosen].mean():.4f}\t{right[chosen].mean():.4f}"
            )
    print(f"all\t{len(named)}\t{stated.mean():.4f}\t{right.mean():.4f}")
    log_score = -np.mean(np.log(np.maximum([p for *_, p in named], 1e-6)))
    print(f"mean -log probability of the true kind: {log_score:.4f}")
    for elsewhere in (False, True):
        found = [found for has, found in copies_found if has == elsewhere]
        print(f"copies elsewhere {'present' if elsewhere else 'absent'}: {len(found)}, named {sum(found)}")

    print("\ntrue kind\t" + "\t".join(KINDS) + "\tunresolved")
    counts = Counter((true, kind if p >= 0.8 else "unresolved") for kind, p, true, _ in named)
    for true in KINDS:
        if any(row == true for row, _ in counts):
            print(true, *(counts[true, kind] for kind in [*KINDS, "unresolved"]), sep="\t")

    print_shares([(row, known) for row, known, _ in listed], "all linked markers")
    print_shares([(row, known) for row, known, found in listed if found], "significant ones")


def main():
    if sys.argv[1] == "simulate":
        assumptions, seed, folder = sys.argv[2:5]
        simulate({"model": False, "varied": True}[assumptions], int(seed), Path(folder))
    else:
        evaluate([Path(folder) for folder in sys.argv[2:]])


if __name__ == "__main__":
    main()
