#!/usr/bin/env python3
# GPL-3.0-or-later
# Copyright 2024--present rsx-rs developers
"""Marker tables with known carriers, and what the rsx commands find in them.

The question is the one of a study that is being planned, or that found nothing: with this
many fish and this read depth, would the commands have found the markers of the sex?

    simulate_ground_truth.py all --rsx target/release/rsx         every run, then the summary
    simulate_ground_truth.py run --rsx rsx --task 3 --tasks 100   one part, for a job array
    simulate_ground_truth.py summary --rsx rsx                    the summary of all parts
    simulate_ground_truth.py table --outdir DIR --fish 20         one table with its truth

The simulation is not the model of any command. Fish get chromosomes, by descent when they
are related. Reads are drawn from molecules that were amplified, so the counts are clumped.
A library loses tags by the length of their fragment, along a smooth curve. Every number in
the results is counted from the output of a command and the truth.

Truth of a table
----------------
`table` writes seven files. All but the last are tables with tabs and one header line, except
that popmap.tsv and strata.tsv have none and markers.tsv starts with the number of markers.

markers.tsv   The depth table, as `rsx process` writes it. Tags without a read are not in it.
popmap.tsv    Fish and recorded sex (M or F). Fish of unknown sex are absent.
strata.tsv    Fish and the stratum for `rsx cmh`: the library, or else the population.
fish.tsv      One row for each fish, in the order of the columns of markers.tsv:
              fish, recorded_sex (M, F or .), genetic_sex (XX, XY, ZZ, ZW or .), y_type (type
              of its Y or W, or .), population, family (. for unrelated fish), library,
              size_factor (its reads relative to the others).
contigs.tsv   One row for each chromosome: contig, length, role (autosome or sex), and
              region_start and region_end of the part that does not recombine in males (XY)
              or females (ZW), 0 and 0 for autosomes.
truth.tsv     One row for each tag, also for those without a read:
              id          the id in markers.tsv
              kind        see below
              contig      chromosome, or . for a tag without a known place
              position    bases from the start of the chromosome, counted from 1, or 0
              copies_x    copies on an X, as a mean over all X of the species (0 to 1)
              copies_y    the same for the Y. For tags outside the sex chromosomes both are
                          the frequency. In a ZW species read Z for X and W for Y.
              y_types     types of the Y that can have the tag, as A,B, or . for all of them
              length      bases of the fragment that carries the tag
              pair        id of the tag that is the other allele at the same site, or .
              carriers    one digit for each fish, in the order of fish.tsv: the copies of
                          the tag that it has (0, 1 or 2). A carrier has 1 or 2.
design.json   The settings and the seed from which the table was made.

Kinds: `shared` is on every chromosome. `snp` is one of the two alleles of a variable site.
`cut_site` is missing where the cut site is mutated. `limited` is on the Y, or on a part of
the Y chromosomes, and on few X or none: these are the markers to be found. `gametolog` is
the X allele of a limited tag. `x_only` is on the X alone. `two_lengths` is on every
chromosome, on a fragment of one of two lengths. `star` is on every chromosome, but only some
libraries cut there. `private` is a rare allele on one chromosome of a single fish, and `error`
is a misread tag, which nobody carries. These two have no place, and their copies are 0. A
`snp` or `cut_site` in the region that does not recombine has the same state on all Y of one
type.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import os
import subprocess
import sys
import tempfile
import zlib
from array import array
from collections import defaultdict
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"

CONTIGS = 24
SEX_CONTIG = 11
REGION = 6_000_000
# Loci of a full table. A `snp` locus gives two tags.
LOCI = {"shared": 8000, "snp": 10000, "cut_site": 4000, "x_only": 50}
EXTRA_LOCI = 4000
# Tags that a single fish shows: rare alleles, which it carries, and misread ones. With them a
# full table has about 170,000 tags, the median of the six species that
# compare_sex_marker_methods.py reads. Those tables hold the tags with five reads or more in
# one fish. With every tag of the reads the same species have 7 to 29 million.
PRIVATE = 130_000
MISREAD = 8000
# Tags of each class of markers to be found, and the share of the first with an X allele
OF_CLASS = 150
WITH_GAMETOLOG = 2 / 3
SEQUENCE = 80
PIECE = 100_000
F_ST = 0.1
MOLECULES = 1.5
AMPLIFICATION = 5.0
STRAY = 0.002
# Spread of the reads between fish (of the logarithm) and between loci (shape of a gamma)
FISH_SPREAD = 0.35
LOCUS_SHAPE = 4.0

# Share of the fish in libraries that lose long fragments: of the sex with two kinds of sex
# chromosomes, and of the other. None stands for one library, which loses nothing.
LIBRARIES = {
    "one": None,
    "balanced": (0.5, 0.5),
    "skewed": (0.8, 0.2),
    "separate": (1.0, 0.0),
    "shallow": None,
}
# Reads of the sex with two kinds of sex chromosomes in the design `shallow`
SHALLOW = 0.2
# Bases of a fragment, the length of which each library keeps half, and how steep the loss is
LENGTHS = (150, 450)
HALF_KEPT = np.array([600.0, 560.0, 335.0, 350.0])
STEEP = np.array([40.0, 40.0, 14.0, 18.0])

# Classes of markers to be found: share of the Y with the tag, share of the other sex that
# has it, and the types of the Y that can have it
CLASSES = {
    "all": (1.0, 0.0, None),
    "p80": (0.8, 0.0, None),
    "p60": (0.6, 0.0, None),
    "leaky": (0.9, 0.1, None),
}
CLASSES_BY_TYPE = {
    "all": (1.0, 0.0, None),
    "type_a": (1.0, 0.0, (0,)),
    "type_b": (1.0, 0.0, (1,)),
    "type_c": (1.0, 0.0, (2,)),
}
FOUND = ["all", "p80", "p60", "leaky", "type_a", "type_b", "type_c"]
TYPES = "ABCDEFGHIJ"


@dataclass(frozen=True)
class Design:
    """The settings of one table.

    fish          individuals of each recorded sex
    depth         reads of a tag that both chromosomes carry, median over tags and fish of a
                  library that loses no fragments
    library       a key of LIBRARIES
    system        XY, ZW or none
    y_types       frequencies of the types of the Y (W)
    families      none, shared (three families with both sexes), apart (three for each sex)
                  or one (the sex with two kinds of sex chromosomes is one family)
    populations   one, balanced, or skewed (80% of one sex and 20% of the other are from the
                  first of two)
    wrong_sex     share of the fish of each sex with the wrong label, at least one fish
    others        fish in the table without a recorded sex
    two_lengths   add tags on fragments of two lengths
    star          add tags that only some of the libraries cut
    private       tags of a full table that a single fish carries
    misread       tags of a full table that are errors, with a read or two in a single fish
    scale         share of the tags of a full table
    """

    scenario: str = "grid"
    fish: int = 30
    depth: float = 20.0
    library: str = "one"
    system: str = "XY"
    y_types: tuple[float, ...] = (1.0,)
    families: str = "none"
    populations: str = "one"
    wrong_sex: float = 0.0
    others: int = 0
    two_lengths: bool = False
    star: bool = False
    private: int = PRIVATE
    misread: int = MISREAD
    scale: float = 1.0


GRID_FISH = (5, 10, 15, 20, 30, 50)
GRID_DEPTH = (5.0, 10.0, 20.0, 40.0)
SCENARIO_FISH = (15, 30)
SCENARIOS = {
    "zw": Design(system="ZW"),
    "y_types": Design(y_types=(0.5, 0.3, 0.2)),
    "wrong_1_in_15": Design(wrong_sex=1 / 15),
    "wrong_1_in_5": Design(wrong_sex=1 / 5),
    "families_shared": Design(families="shared"),
    "families_apart": Design(families="apart"),
    "family_one": Design(families="one"),
    "populations_balanced": Design(populations="balanced"),
    "populations_skewed": Design(populations="skewed"),
    "no_sex": Design(system="none"),
    "no_sex_skewed": Design(system="none", library="skewed"),
    "two_lengths": Design(library="skewed", two_lengths=True),
    "star": Design(library="skewed", star=True),
    "separate_others": Design(library="separate", others=40),
}
# The same species with fewer or more tags that a single fish shows
SIZE_FISH = (15, 20, 30, 50)
SIZES = {
    "small_table": Design(private=0),
    "large_table": Design(private=460_000),
    "every_read": Design(misread=10_000_000),
}


def designs() -> list[Design]:
    """The grid over group size, depth and library, then the scenarios and the table sizes."""
    grid = [
        Design(fish=fish, depth=depth, library=library)
        for library in LIBRARIES
        for depth in GRID_DEPTH
        for fish in GRID_FISH
    ]
    named = [
        replace(design, scenario=name, fish=fish)
        for group, sizes in ((SCENARIOS, SCENARIO_FISH), (SIZES, SIZE_FISH))
        for name, design in group.items()
        for fish in sizes
    ]
    return grid + named


# --- The table ----------------------------------------------------------------------------


@dataclass
class Fish:
    """Arrays with one value for each fish.

    `two_kinds` says that it is XY (ZW), and `family` is -1 for unrelated fish.
    """

    recorded: np.ndarray
    two_kinds: np.ndarray
    y_type: np.ndarray
    population: np.ndarray
    family: np.ndarray
    library: np.ndarray
    size: np.ndarray

    def __len__(self) -> int:
        return len(self.recorded)


@dataclass
class Loci:
    """Arrays with one row for each locus.

    `on_x` has the frequency of the first allele in each population, on the X or on an
    autosome. `on_y` has the one of each type of the Y and counts where `in_region` is true.
    `class_` names the class of a marker to be found.
    """

    kind: np.ndarray
    contig: np.ndarray
    position: np.ndarray
    length: np.ndarray
    other_length: np.ndarray
    on_x: np.ndarray
    on_y: np.ndarray
    in_region: np.ndarray
    class_: np.ndarray


@dataclass
class Tags:
    """The tags of all loci, one row for each.

    `second` marks the tag of the second allele of a locus, and `pair` has the row of the other
    allele, or -1.
    """

    kind: np.ndarray
    locus: np.ndarray
    second: np.ndarray
    pair: np.ndarray
    copies: np.ndarray
    reads: np.ndarray

    def __len__(self) -> int:
        return len(self.kind)


@dataclass
class Singles:
    """Tags that a single fish shows. It carries the `private` ones and not the misread ones."""

    private: np.ndarray
    fish: np.ndarray
    reads: np.ndarray

    def __len__(self) -> int:
        return len(self.fish)


# What a hit on a tag means, see `Simulation.codes`
MEANINGS = ["null", "near", "region", *FOUND]


@dataclass
class Simulation:
    """`ids` has the ids of the tags of all loci, and after them those of the single ones."""

    design: Design
    seed: int
    lengths: np.ndarray
    region: tuple[int, int]
    fish: Fish
    loci: Loci
    tags: Tags
    singles: Singles
    ids: np.ndarray

    def shares(self) -> tuple[np.ndarray, np.ndarray]:
        """Mean copies of each tag of a locus on an X and on a Y chromosome."""
        loci, tags = self.loci, self.tags
        x = loci.on_x.mean(1)
        y = np.where(loci.in_region, loci.on_y @ np.array(self.design.y_types), x)
        out = []
        for share in (x, y):
            value = share[tags.locus]
            value[tags.second] = 1.0 - value[tags.second]
            value[(tags.kind == "two_lengths") | (tags.kind == "star")] = 1.0
            out.append(value)
        return out[0], out[1]

    def codes(self) -> np.ndarray:
        """What a hit on each tag of a locus means, as a place in `MEANINGS`.

        The name of its class for a marker to be found, `region` for other tags whose copies
        differ between X and Y, `near` for the rest of the sex chromosome when fish are
        related, because a family inherits it with the region in part, and `null` for others.
        A hit that is `near` counts neither as right nor as false.
        """
        loci, tags = self.loci, self.tags
        x, y = self.shares()
        code = np.zeros(len(tags), np.int8)
        if self.design.families != "none" and self.design.system != "none":
            code[loci.contig[tags.locus] == SEX_CONTIG] = MEANINGS.index("near")
        code[np.abs(x - y) > 1e-12] = MEANINGS.index("region")
        class_ = loci.class_[tags.locus]
        for name in FOUND:
            code[(tags.kind == "limited") & (class_ == name)] = MEANINGS.index(name)
        return code

    def labels(self) -> np.ndarray:
        """The same as `codes`, by name."""
        return np.array(MEANINGS)[self.codes()]

    def codes_by_id(self) -> np.ndarray:
        """The code of each id of the table. A tag that a single fish shows is `null`."""
        code = np.zeros(len(self.ids), np.int8)
        code[self.ids[: len(self.tags)]] = self.codes()
        return code


def draw_fish(design: Design, rng: np.random.Generator) -> Fish:
    n, others = design.fish, design.others
    total = 2 * n + others
    recorded = np.array(["M"] * n + ["F"] * n + ["."] * others)
    first, other = ("F", "M") if design.system == "ZW" else ("M", "F")
    groups = [np.flatnonzero(recorded == g) for g in (first, other, ".")]
    two_kinds = recorded == first
    two_kinds[groups[2][::2]] = True
    if design.wrong_sex > 0:
        for group in groups[:2]:
            wrong = rng.permutation(group)[: max(1, round(design.wrong_sex * n))]
            two_kinds[wrong] = ~two_kinds[wrong]
    if design.system == "none":
        two_kinds[:] = False

    def split(shares: tuple[float, float]) -> np.ndarray:
        """True for a share of the fish of each sex, and for half of the others."""
        side = np.zeros(total, bool)
        for group, share in zip(groups, (*shares, 0.5)):
            side[rng.permutation(group)[: round(len(group) * share)]] = True
        return side

    library = np.zeros(total, int)
    losing = LIBRARIES[design.library]
    if losing is not None:
        library = 2 * split(losing) + rng.integers(0, 2, total)
    population = np.zeros(total, int)
    if design.populations != "one":
        share = {"balanced": (0.5, 0.5), "skewed": (0.8, 0.2)}[design.populations]
        population = 1 - split(share).astype(int)

    family = np.full(total, -1)
    if design.families == "shared":
        for group in groups[:2]:
            family[group] = np.arange(len(group)) % 3
    elif design.families == "apart":
        for k, group in enumerate(groups[:2]):
            family[group] = 3 * k + np.arange(len(group)) % 3
    elif design.families == "one":
        family[groups[0]] = 0

    size = np.exp(rng.normal(0, FISH_SPREAD, total))
    if design.library == "shallow":
        size[groups[0]] *= SHALLOW
    # Sons have the Y of their father
    share = np.array(design.y_types)
    y_type = rng.choice(len(share), total, p=share)
    fathers = rng.choice(len(share), max(family.max() + 1, 1), p=share)
    y_type = np.where(family >= 0, fathers[family], y_type)
    return Fish(recorded, two_kinds, y_type, population, family, library, size)


def draw_loci(
    design: Design,
    lengths: np.ndarray,
    region: tuple[int, int],
    rng: np.random.Generator,
) -> Loci:
    def count(full: int) -> int:
        return max(1, round(full * design.scale))

    sexes = design.system != "none"
    kinds = [np.repeat(k, count(n)) for k, n in LOCI.items() if sexes or k != "x_only"]
    if design.two_lengths:
        kinds.append(np.repeat("two_lengths", count(EXTRA_LOCI)))
    if design.star:
        kinds.append(np.repeat("star", count(EXTRA_LOCI)))
    classes = CLASSES if len(design.y_types) == 1 else CLASSES_BY_TYPE
    own = count(OF_CLASS)
    if sexes:
        kinds.append(np.repeat("limited", own * len(classes)))
    kind = np.concatenate(kinds)
    n = len(kind)

    ends = np.cumsum(lengths)
    place = rng.integers(0, ends[-1], n)
    contig = np.searchsorted(ends, place, side="right")
    position = place - (ends[contig] - lengths[contig]) + 1
    of_sex = (kind == "limited") | (kind == "x_only")
    contig[of_sex] = SEX_CONTIG
    position[of_sex] = rng.integers(region[0], region[1] + 1, of_sex.sum())
    everywhere = (kind == "two_lengths") | (kind == "star")
    in_region = (contig == SEX_CONTIG) & ~everywhere & sexes
    in_region &= (position >= region[0]) & (position <= region[1])

    variable = (kind == "snp") | (kind == "cut_site") | (kind == "two_lengths")
    mean = np.where(variable, rng.beta(0.8, 1.2, n).clip(0.03, 0.97), 1.0)
    n_populations = 1 if design.populations == "one" else 2
    on_x = np.repeat(mean[:, None], n_populations, axis=1)
    if n_populations > 1:
        spread = (1 - F_ST) / F_ST
        p = mean[variable, None]
        on_x[variable] = rng.beta(p * spread, (1 - p) * spread, (len(p), n_populations))
    # The Y of one type descend from one copy not long ago, so they share their alleles
    n_types = len(design.y_types)
    on_y = (rng.random((n, n_types)) < mean[:, None]).astype(float)
    on_y[kind == "x_only"] = 0.0
    class_ = np.full(n, "", dtype="U8")
    if sexes:
        start = n - own * len(classes)
        for name, (share, leak, types) in classes.items():
            part = slice(start, start + own)
            class_[part] = name
            on_x[part] = 1 - math.sqrt(1 - leak)
            on_y[part] = [
                share if types is None or t in types else 0.0 for t in range(n_types)
            ]
            start += own
    length = rng.uniform(*LENGTHS, n).round()
    other = rng.uniform(*LENGTHS, n).round()
    return Loci(kind, contig, position, length, other, on_x, on_y, in_region, class_)


def gamete(
    parent: np.ndarray,
    loci: Loci,
    lengths: np.ndarray,
    region: tuple[int, int],
    rng: np.random.Generator,
    sex: bool | None = None,
) -> np.ndarray:
    """One set of chromosomes for a child, with about one crossover on each.

    `sex` is set for a parent with two kinds of sex chromosomes and says whether it passes on
    the second. Its crossovers fall outside the region.
    """
    second = np.zeros(len(loci.kind), bool)
    for c in range(CONTIGS):
        own = loci.contig == c
        cross = np.sort(rng.uniform(0, lengths[c], rng.poisson(1.0)))
        if c == SEX_CONTIG and sex is not None:
            cross = cross[(cross < region[0]) | (cross > region[1])]
            start = np.searchsorted(cross, sum(region) / 2) + int(sex)
        else:
            start = rng.integers(0, 2)
        second[own] = (np.searchsorted(cross, loci.position[own]) + start) % 2 == 1
    return np.where(second, parent[1], parent[0])


def draw_chromosomes(
    fish: Fish,
    loci: Loci,
    lengths: np.ndarray,
    region: tuple[int, int],
    rng: np.random.Generator,
) -> np.ndarray:
    """Whether each of the two chromosomes of each fish has the first allele of each locus."""

    def founder(two_kinds: np.ndarray, i: np.ndarray) -> np.ndarray:
        """Unrelated fish of the population and with the type of the Y of the fish `i`."""
        x = loci.on_x[:, fish.population[i]]
        y = np.where(loci.in_region[:, None], loci.on_y[:, fish.y_type[i]], x)
        draw = rng.random((2, *x.shape))
        return np.stack([draw[0] < x, draw[1] < np.where(two_kinds, y, x)])

    out = founder(fish.two_kinds, np.arange(len(fish)))
    for number in range(fish.family.max() + 1):
        members = np.flatnonzero(fish.family == number)
        mother = founder(np.array([False]), members[:1])[:, :, 0]
        father = founder(np.array([True]), members[:1])[:, :, 0]
        for i in members:
            sex = bool(fish.two_kinds[i])
            out[0, :, i] = gamete(mother, loci, lengths, region, rng)
            out[1, :, i] = gamete(father, loci, lengths, region, rng, sex)
    return out


@lru_cache
def mean_depth(median: float) -> float:
    """The mean reads of a locus for which the median over loci and fish is `median`.

    Loci, fish, molecules and amplification all skew the reads, so the mean is above the median.
    The search halves an interval on draws of its own, so a table does not depend on it.
    """
    low, high = median / 2, 4 * median
    for _ in range(20):
        middle = (low + high) / 2
        rng = np.random.default_rng(0)
        n = 200_000
        mean = middle * rng.gamma(LOCUS_SHAPE, 1 / LOCUS_SHAPE, n)
        mean *= np.exp(rng.normal(0, FISH_SPREAD, n))
        noise = rng.gamma(AMPLIFICATION, 1 / AMPLIFICATION, n)
        reads = rng.poisson(rng.poisson(mean * MOLECULES) / MOLECULES * noise)
        below = (reads < median).mean() + (reads == median).mean() / 2
        low, high = (middle, high) if below > 0.5 else (low, middle)
    return middle


def kept_share(length: np.ndarray, library: np.ndarray) -> np.ndarray:
    """The share of the fragments of this length that a library keeps."""
    return 1 / (1 + np.exp((length - HALF_KEPT[library]) / STEEP[library]))


def reads_of(mean: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Reads of molecules that were amplified, some more than others."""
    molecules = rng.poisson(mean * MOLECULES)
    noise = rng.gamma(AMPLIFICATION, 1 / AMPLIFICATION, mean.shape)
    return rng.poisson(molecules / MOLECULES * noise)


def draw_reads(
    design: Design,
    fish: Fish,
    loci: Loci,
    chromosomes: np.ndarray,
    rng: np.random.Generator,
) -> Tags:
    n, total = len(loci.kind), len(fish)
    first = chromosomes.sum(0, dtype=np.int8)
    wobble = np.exp(rng.normal(0, 0.15, (n, len(HALF_KEPT))))[:, fish.library]
    if LIBRARIES[design.library] is None:
        kept = other = wobble = np.ones((n, total))
    else:
        kept = kept_share(loci.length[:, None], fish.library)
        other = kept_share(loci.other_length[:, None], fish.library)
    depth = rng.gamma(LOCUS_SHAPE, mean_depth(design.depth) / LOCUS_SHAPE, n)
    scale = depth[:, None] / 2 * wobble * fish.size

    copies, mean = first.copy(), scale * first * kept
    two = loci.kind == "two_lengths"
    mean[two] += scale[two] * (2 - first[two]) * other[two]
    copies[two] = 2
    star = loci.kind == "star"
    if star.any():
        # Only the losing libraries cut here, a few molecules at a time and unevenly
        uneven = rng.gamma(0.7, 1 / 0.7, (star.sum(), total))
        mean[star] = 0.6 * scale[star] * uneven * (fish.library >= 2)

    # Tags of the second allele: of every variable site, and of a part of the limited tags
    snp = np.flatnonzero(loci.kind == "snp")
    paired = np.flatnonzero(loci.class_ == "all")
    paired = paired[: round(len(paired) * WITH_GAMETOLOG)]
    both = np.concatenate([snp, paired])
    copies = np.concatenate([copies, 2 - first[both]])
    mean = np.concatenate([mean, scale[both] * (2 - first[both]) * kept[both]])
    kind = np.concatenate(
        [loci.kind, np.repeat("snp", len(snp)), np.repeat("gametolog", len(paired))]
    )
    pair = np.full(len(kind), -1)
    pair[both] = n + np.arange(len(both))
    pair[n:] = both
    reads = reads_of(mean, rng) + rng.poisson(STRAY, mean.shape)
    return Tags(
        kind=kind,
        locus=np.concatenate([np.arange(n), both]),
        second=np.arange(len(kind)) >= n,
        pair=pair,
        copies=copies,
        reads=reads.clip(0, 60000),
    )


def draw_singles(design: Design, fish: Fish, rng: np.random.Generator) -> Singles:
    """One copy in one fish, or an error with a read or two, more often in a deep fish."""
    private, misread = (
        round(count * design.scale) for count in (design.private, design.misread)
    )
    carrier = rng.integers(0, len(fish), private)
    mean = rng.gamma(LOCUS_SHAPE, mean_depth(design.depth) / LOCUS_SHAPE, private) / 2
    mean *= fish.size[carrier]
    if LIBRARIES[design.library] is not None:
        mean *= kept_share(rng.uniform(*LENGTHS, private), fish.library[carrier])
    chosen = rng.choice(len(fish), misread, p=fish.size / fish.size.sum())
    wrong = 1 + (rng.random(misread) < 0.1)
    return Singles(
        private=np.arange(private + misread) < private,
        fish=np.concatenate([carrier, chosen]),
        reads=np.concatenate([reads_of(mean, rng), wrong]).clip(0, 60000),
    )


def simulate(design: Design, seed: int) -> Simulation:
    key = json.dumps(asdict(design), sort_keys=True).encode()
    rng = np.random.default_rng([seed, zlib.crc32(key)])
    lengths = rng.integers(20_000_000, 50_000_000, CONTIGS)
    start = int(lengths[SEX_CONTIG] * 0.4)
    region = (start, start + REGION)
    fish = draw_fish(design, rng)
    loci = draw_loci(design, lengths, region, rng)
    chromosomes = draw_chromosomes(fish, loci, lengths, region, rng)
    tags = draw_reads(design, fish, loci, chromosomes, rng)
    singles = draw_singles(design, fish, rng)
    # The order of the rows does not tell the kind
    ids = rng.permutation(len(tags) + len(singles))
    return Simulation(design, seed, lengths, region, fish, loci, tags, singles, ids)


def fish_names(sim: Simulation) -> list[str]:
    return [f"fish{i + 1:03d}" for i in range(len(sim.fish))]


def strata(sim: Simulation) -> list[str]:
    if len(np.unique(sim.fish.library)) > 1:
        return [f"library{k + 1}" for k in sim.fish.library]
    return [f"population{k + 1}" for k in sim.fish.population]


def write_lines(path: Path, lines: list[str]) -> None:
    path.write_bytes(("\n".join(lines) + "\n").encode())


def write_table(sim: Simulation, outdir: Path) -> None:
    """The files that a command needs: markers.tsv, popmap.tsv and strata.tsv."""
    names, tags, singles, fish = fish_names(sim), sim.tags, sim.singles, sim.fish
    n, total = len(tags), len(fish)
    rng = np.random.default_rng([sim.seed, SEQUENCE])
    bases = rng.integers(0, 4, (n, SEQUENCE), np.uint8)
    # The two alleles of a site differ in one base
    one = np.flatnonzero(~tags.second & (tags.pair >= 0))
    other = tags.pair[one]
    site = rng.integers(0, SEQUENCE, len(one))
    bases[other] = bases[one]
    bases[other, site] = (bases[one, site] + rng.integers(1, 4, len(one))) % 4

    shown = np.append(tags.reads.max(1) > 0, singles.reads > 0)
    rows = np.argsort(sim.ids)
    # Fish and reads of each row, which say nothing for the tags of the loci
    at = np.append(np.zeros(n, int), singles.fish)
    reads = np.append(np.zeros(n, int), singles.reads)
    before = ["\t" + "0\t" * k for k in range(total)]
    after = ["\t0" * (total - k - 1) + "\n" for k in range(total)]
    # A table can have millions of rows, so it is written in pieces
    with open(outdir / "markers.tsv", "w", newline="\n") as handle:
        handle.write(f"#Number of markers : {shown.sum()}\n")
        handle.write("\t".join(["id", "sequence", *names]) + "\n")
        for start in range(0, len(rows), PIECE):
            own = rows[start : start + PIECE]
            single = own >= n
            piece = np.empty((len(own), SEQUENCE), np.uint8)
            piece[~single] = bases[own[~single]]
            piece[single] = rng.integers(0, 4, (single.sum(), SEQUENCE), np.uint8)
            letters = np.frombuffer(b"ACGT", np.uint8)[piece].tobytes().decode()
            lines = []
            columns = (values[own].tolist() for values in (shown, at, reads))
            for i, (row, seen, k, depth) in enumerate(zip(own.tolist(), *columns)):
                if not seen:
                    continue
                line = f"{start + i}\t{letters[i * SEQUENCE : (i + 1) * SEQUENCE]}"
                if row < n:
                    line += "\t" + "\t".join(map(str, tags.reads[row].tolist())) + "\n"
                else:
                    line += f"{before[k]}{depth}{after[k]}"
                lines.append(line)
            handle.writelines(lines)
    known = [
        (n, s, k) for n, s, k in zip(names, fish.recorded, strata(sim)) if s != "."
    ]
    write_lines(outdir / "popmap.tsv", [f"{name}\t{sex}" for name, sex, _ in known])
    write_lines(outdir / "strata.tsv", [f"{name}\t{own}" for name, _, own in known])


def write_truth(sim: Simulation, outdir: Path) -> None:
    """The files that say what is true: fish, contigs, truth and design."""
    design, fish, loci, tags = sim.design, sim.fish, sim.loci, sim.tags
    singles = sim.singles
    sexes = {"XY": ("XX", "XY"), "ZW": ("ZZ", "ZW"), "none": (".", ".")}[design.system]
    names = "fish recorded_sex genetic_sex y_type population family library size_factor"
    lines = ["\t".join(names.split())]
    for i, name in enumerate(fish_names(sim)):
        two = bool(fish.two_kinds[i])
        row = [
            name,
            fish.recorded[i],
            sexes[two],
            TYPES[fish.y_type[i]] if two else ".",
        ]
        row.append(f"population{fish.population[i] + 1}")
        row.append(f"family{fish.family[i] + 1}" if fish.family[i] >= 0 else ".")
        row += [f"library{fish.library[i] + 1}", f"{fish.size[i]:.3f}"]
        lines.append("\t".join(row))
    write_lines(outdir / "fish.tsv", lines)

    lines = ["\t".join("contig length role region_start region_end".split())]
    for c, length in enumerate(sim.lengths):
        sex = c == SEX_CONTIG and design.system != "none"
        start, end = sim.region if sex else (0, 0)
        role = "sex" if sex else "autosome"
        lines.append(f"LG{c + 1:02d}\t{length}\t{role}\t{start}\t{end}")
    write_lines(outdir / "contigs.tsv", lines)

    x, y = sim.shares()
    names = "id kind contig position copies_x copies_y y_types length pair carriers"
    lines = ["\t".join(names.split())]
    for i, k in enumerate(np.argsort(sim.ids).tolist()):
        if k >= len(tags):
            k -= len(tags)
            carriers = ["0"] * len(fish)
            carriers[singles.fish[k]] = str(int(singles.private[k]))
            kind = "private" if singles.private[k] else "error"
            row = [str(i), kind, ".", "0", "0.000", "0.000", ".", ".", "."]
            lines.append("\t".join([*row, "".join(carriers)]))
            continue
        own, types = tags.locus[k], "."
        if tags.kind[k] == "limited" and (loci.on_y[own] == 0).any():
            types = ",".join(TYPES[t] for t in np.flatnonzero(loci.on_y[own]))
        row = [str(i), tags.kind[k], f"LG{loci.contig[own] + 1:02d}"]
        row += [str(loci.position[own]), f"{x[k]:.3f}", f"{y[k]:.3f}", types]
        row.append(f"{loci.length[own]:.0f}")
        row.append(str(sim.ids[tags.pair[k]]) if tags.pair[k] >= 0 else ".")
        lines.append("\t".join([*row, "".join(map(str, tags.copies[k].tolist()))]))
    write_lines(outdir / "truth.tsv", lines)
    settings = {**asdict(design), "seed": sim.seed}
    write_lines(outdir / "design.json", [json.dumps(settings, indent=2)])


# --- What the commands find ---------------------------------------------------------------

KEY = ["scenario", "library", "fish", "depth"]
RUN = [*KEY, "seed", "command", "min_depth", "rule"]
COUNTS = ["tested", "of_class", *(f"found_{name}" for name in FOUND)]
COUNTS += ["region", "near", "false"]
EXTRA = ["axes_explain", "excess", "median_depth", "note"]
STATED = [*KEY, "seed", "min_depth", "low", "high"]
STATED += ["markers", "sum_posterior", "limited", "linked", "near"]
MIN_DEPTHS = (1, 5)
LEVEL = 0.05
POSTERIOR = 0.9
BAYES_FACTOR = 10.0
BINS = (0.0, 0.01, 0.1, 0.5, 0.9, 0.99, 1.0)
# A species with this many markers in its region stands for a small one
FEW = 10


class NoTest(Exception):
    """The command cannot make a test from this design."""


def rsx(program: str, threads: int, *args: str) -> None:
    done = subprocess.run(
        [program, *args],
        capture_output=True,
        text=True,
        env={**os.environ, "RSX_NO_CITE": "1", "RAYON_NUM_THREADS": str(threads)},
    )
    if done.returncode:
        if "no stratum contains individuals from both" in done.stderr:
            raise NoTest("no stratum with both sexes")
        raise RuntimeError(f"rsx {' '.join(args)}: {done.stderr[-800:]}")


def read_result(path: Path, **kinds: Callable) -> tuple[dict[str, str], dict]:
    """The settings in the first line of a result, and the named columns as arrays.

    `kinds` has a function for each column that reads a value. A result can have millions of
    rows, so the other columns are not kept.
    """
    settings: dict[str, str] = {}
    header: list[str] = []
    kept = {name: [] if kind is str else array("d") for name, kind in kinds.items()}
    with open(path) as handle:
        for line in handle:
            if not line.startswith("#"):
                header = line.rstrip("\n").split("\t")
                break
            for item in line[1:].strip().split(";"):
                name, _, value = item.partition(":")
                settings[name] = value
        columns = [
            (header.index(name), kind, kept[name]) for name, kind in kinds.items()
        ]
        for line in handle:
            row = line.rstrip("\n").split("\t")
            for place, kind, values in columns:
                values.append(kind(row[place]))
    arrays = {name: np.array(values) for name, values in kept.items()}
    if "id" in arrays:
        arrays["id"] = arrays["id"].astype(np.int64)
    return settings, arrays


def is_true(value: str) -> bool:
    return value == "True"


COMMANDS = ("signif", "triage", "cmh", "carriage")
# With the size of each fish alone, and no axes for the libraries
NO_AXES = "carriage --max-axes 0"
# The planned comparisons are independent of the rows a run happened to return.
RULES = (
    ("signif", "bonferroni"),
    ("signif", "fdr"),
    ("triage", "posterior"),
    ("triage", "bayes_factor"),
    ("cmh", "fdr"),
    ("carriage", "bonferroni"),
    ("carriage", "fdr"),
    (NO_AXES, "bonferroni"),
    (NO_AXES, "fdr"),
)


def calls(
    program: str,
    threads: int,
    work: Path,
    d: int,
    groups: str = "M,F",
    commands: tuple[str, ...] = COMMANDS,
) -> tuple[dict, tuple]:
    """Run the commands on the table in `work` at one `--min-depth`.

    Gives the settings of the result, the ids of the hits and a note for each command and
    rule, and then the ids of all markers with the posterior that `triage` states. `carriage`
    runs twice, the second time with `--max-axes 0`.
    """
    out = work / "out.tsv"
    table = ["-t", str(work / "markers.tsv"), "-p", str(work / "popmap.tsv")]
    table += ["-d", str(d), "-G", groups, "-o", str(out)]
    found = {}
    stated = (np.empty(0, int), np.empty(0))

    for rule in ("bonferroni", "fdr") if "signif" in commands else ():
        rsx(program, threads, "signif", *table, "-S", str(LEVEL), "--correction", rule)
        settings, columns = read_result(out, id=int)
        found["signif", rule] = (settings, columns["id"], "")

    if "triage" in commands:
        # A threshold below zero makes the command write every marker
        rsx(program, threads, "triage", *table, "--posterior-threshold=-1")
        settings, columns = read_result(
            out, id=int, Posterior_SexLinked=float, Bayes_Factor=float
        )
        own, posterior = columns["id"], columns["Posterior_SexLinked"]
        found["triage", "posterior"] = (settings, own[posterior > POSTERIOR], "")
        hits = own[columns["Bayes_Factor"] > BAYES_FACTOR]
        found["triage", "bayes_factor"] = (settings, hits, "")
        stated = (own, posterior)

    if "cmh" in commands:
        strata = str(work / "strata.tsv")
        try:
            rsx(program, threads, "cmh", *table, "--strata", strata, "-q", str(LEVEL))
            # It also writes markers whose strata disagree
            settings, columns = read_result(out, id=int, CMH_Q=float)
            hits = columns["id"][columns["CMH_Q"] < LEVEL]
            found["cmh", "fdr"] = (settings, hits, "")
        except NoTest as reason:
            found["cmh", "fdr"] = ({}, np.empty(0, int), str(reason))

    for name in (COMMANDS[-1], NO_AXES) if "carriage" in commands else ():
        rsx(program, threads, *name.split(), *table, "-q", str(LEVEL))
        settings, columns = read_result(out, id=int, Signif=is_true, Q=float)
        hits = columns["id"][columns["Signif"] > 0]
        found[name, "bonferroni"] = (settings, hits, "")
        found[name, "fdr"] = (settings, columns["id"][columns["Q"] < LEVEL], "")
    return found, stated


def measured_depth(program: str, threads: int, work: Path) -> float:
    """What `rsx depth` says about the table: the median over fish of the median depth."""
    table = ["-t", str(work / "markers.tsv"), "-p", str(work / "popmap.tsv")]
    rsx(program, threads, "depth", *table, "-o", str(work / "out.tsv"))
    columns = read_result(work / "out.tsv", Median_depth=float)[1]
    return float(np.median(columns["Median_depth"]))


def score(
    design: Design, seed: int, program: str, threads: int
) -> tuple[list[dict], list[dict]]:
    """One table: a row for each command, depth and rule, and the stated posteriors."""
    sim = simulate(design, seed)
    code = sim.codes_by_id()

    def count(ids: np.ndarray) -> dict[str, int]:
        """How many of these tags have each meaning."""
        return dict(
            zip(MEANINGS, np.bincount(code[ids], minlength=len(MEANINGS)).tolist())
        )

    size = count(np.arange(len(code)))
    key = {name: getattr(design, name) for name in KEY} | {"seed": seed}
    runs, stated = [], []
    with tempfile.TemporaryDirectory(prefix="rsx-truth-") as folder:
        work = Path(folder)
        write_table(sim, work)
        median = f"{measured_depth(program, threads, work):g}"
        for d in MIN_DEPTHS:
            found, (own, posterior) = calls(program, threads, work, d)
            stated += reliability({**key, "min_depth": d}, code[own], posterior)
            for (command, rule), (settings, hits, note) in found.items():
                of = count(hits)
                row = {**key, "command": command, "min_depth": d, "rule": rule}
                row["tested"] = settings.get("n_tested", settings.get("n_markers", ""))
                row["of_class"] = max(size[c] for c in FOUND)
                row |= {f"found_{c}": of[c] if size[c] else "" for c in FOUND}
                row |= {"region": of["region"], "near": of["near"], "false": of["null"]}
                row |= {"median_depth": median, "note": note}
                row |= {k: settings.get(k, "") for k in ("axes_explain", "excess")}
                runs.append(row)
    return runs, stated


def reliability(key: dict, code: np.ndarray, posterior: np.ndarray) -> list[dict]:
    """The stated posterior of sex linkage against the truth, in bins of the posterior.

    `code` has the place of each marker in `MEANINGS`. Those that are `near` have a column of
    their own and count neither as linked nor as not linked.
    """
    which = np.searchsorted(BINS, posterior, side="right").clip(1, len(BINS) - 1) - 1
    near = code == MEANINGS.index("near")
    rows = []
    for k in range(len(BINS) - 1):
        own = (which == k) & ~near
        rows.append(
            {
                **key,
                "low": BINS[k],
                "high": BINS[k + 1],
                "markers": int(own.sum()),
                "sum_posterior": f"{posterior[own].sum():.6g}",
                "limited": int((code[own] > MEANINGS.index("region")).sum()),
                "linked": int((code[own] >= MEANINGS.index("region")).sum()),
                "near": int((which == k).sum() - own.sum()),
            }
        )
    return rows


# --- The smallest groups that can pass ----------------------------------------------------

LIMITS = ["fish", "share", "shown", "test", "p", "most_markers"]


def write_shown(
    work: Path, sizes: tuple[int, int], shown: list[tuple[int, int]]
) -> None:
    """A table of markers that so many fish of each sex show, for groups of these sizes."""
    males, females = sizes
    names = [f"m{i}" for i in range(males)] + [f"f{i}" for i in range(females)]
    write_lines(work / "popmap.tsv", [f"{x}\t{x[0].upper()}" for x in names])
    lines = [
        f"#Number of markers : {len(shown)}",
        "\t".join(["id", "sequence", *names]),
    ]
    for i, (m, f) in enumerate(shown):
        reads = "\t".join(
            ["9"] * m + ["0"] * (males - m) + ["9"] * f + ["0"] * (females - f)
        )
        lines.append(f"{i}\tACGT\t{reads}")
    write_lines(work / "markers.tsv", lines)


def p_values(work: Path, markers: int, name: str = "out.fa") -> list[float]:
    """The p-values in the FASTA file that `signif` wrote, 1 for a marker that is not there."""
    p = [1.0] * markers
    for line in (work / name).read_text().split("\n"):
        if line.startswith(">"):
            p[int(line[1:].split("_")[0])] = float(line.split("_p:")[1].split("_")[0])
    return p


def signif_p(
    program: str, sizes: tuple[int, int], shown: list[tuple[int, int]], test: str
) -> list[float]:
    """The p-value of `rsx signif` for markers that so many fish of each sex show."""
    with tempfile.TemporaryDirectory(prefix="rsx-truth-") as folder:
        work = Path(folder)
        write_shown(work, sizes, shown)
        table = ["-t", str(work / "markers.tsv"), "-p", str(work / "popmap.tsv")]
        table += ["-G", "M,F", "-a", "-o", str(work / "out.fa"), "-S", "1"]
        rsx(program, 1, "signif", *table, "--correction", "none", "--test", test)
        return p_values(work, len(shown))


def most_tests(raw: float) -> int:
    """Largest count that passes the same strict inequality as rsx signif."""
    if not 0.0 < raw <= 1.0:
        raise ValueError(f"invalid p-value {raw}")
    # The CLI reads the level as f32. Corrected tests have a compatibility
    # floor, while the uncorrected FASTA reports the raw tail.
    level = float(np.float32(LEVEL))
    corrected = max(1e-16, raw)
    near = int(level / corrected)
    for tests in (near + 1, near):
        if tests and corrected < level / tests:
            return tests
    return max(near - 1, 0)


def limits(program: str) -> list[dict]:
    """The best p-value that a group size allows, for each test of `signif`.

    `share` of one sex and none of the other show the marker. `most_markers` is the largest
    number of tested markers at which it still passes the Bonferroni correction.
    """
    rows = []
    for fish in range(3, 61):
        shown = {share: round(share * fish) for share in (1.0, 0.8, 0.6)}
        found = {
            test: signif_p(
                program, (fish, fish), [(n, 0) for n in shown.values()], test
            )
            for test in ("chisq", "fisher", "gtest")
        }
        for k, (share, n) in enumerate(shown.items()):
            for test, p in found.items():
                row = {"fish": fish, "share": share, "shown": n, "test": test}
                row |= {"p": f"{p[k]:.3g}", "most_markers": most_tests(p[k])}
                rows.append(row)
    return rows


# --- Summary ------------------------------------------------------------------------------


def write_csv(path: Path, rows: list[dict], names: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(
        stream, fieldnames=names, extrasaction="ignore", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)
    data = stream.getvalue().encode()
    path.write_bytes(gzip.compress(data, mtime=0) if path.suffix == ".gz" else data)


def read_csv(path: Path) -> list[dict[str, str]]:
    data = path.read_bytes()
    text = (gzip.decompress(data) if path.suffix == ".gz" else data).decode()
    return list(csv.DictReader(io.StringIO(text, newline="")))


def one_of_few(found: int, of: int) -> float:
    """Chance that a random `FEW` of the markers hold one or more that were found."""
    if of - found < FEW:
        return 1.0
    return 1.0 - math.comb(of - found, FEW) / math.comb(of, FEW)


def is_lost(row: dict[str, str]) -> bool:
    """Whether a run reports fewer than half of the markers of every Y."""
    return 2 * int(row["found_all"]) < int(row["of_class"])


def kept(rule: str, false: np.ndarray, share: np.ndarray) -> str:
    """Whether the false hits agree with what the rule promises, at a level of 1%.

    The Bonferroni correction promises a false hit in at most 5% of the tables. The other rules
    promise a mean share of false hits. One table alone tells nothing.
    """
    n = len(false)
    if rule == "bayes_factor" or n < 2:
        return ""
    if rule == "bonferroni":
        k = int((false > 0).sum())
        ways = (
            math.comb(n, i) * LEVEL**i * (1 - LEVEL) ** (n - i) for i in range(k, n + 1)
        )
        return "no" if sum(ways) < 0.01 else "yes"
    promised = 1 - POSTERIOR if rule == "posterior" else LEVEL
    error = share.std(ddof=1) / math.sqrt(n)
    return "no" if share.mean() - 2.33 * error > promised + 1e-9 else "yes"


def summarise(runs: list[dict[str, str]]) -> list[dict]:
    """Means over the seeds.

    `power_CLASS` is the share of the markers of a class that a command reports, and
    `any_CLASS` the chance that it reports one or more of ten such markers. `lost` is the
    share of the runs that report fewer than half of the markers of the class `all`, and
    `empty` the share without any hit. `with_false` is the share of the runs with a false hit,
    and `false_share` the mean share of false hits among those that are right or false, 0 for a
    run without hits. `level` is what the rule promises, for `with_false` with the Bonferroni
    correction and for `false_share` otherwise, and `kept` says whether the runs agree with it.
    """
    keys = [*KEY, "command", "min_depth", "rule"]
    groups: dict[tuple, list[dict[str, str]]] = defaultdict(list)
    for row in runs:
        groups[tuple(row[name] for name in keys)].append(row)
    summary = []
    for key, rows in groups.items():
        line = {**dict(zip(keys, key)), "runs": len(rows)}
        for c in FOUND:
            found = [
                (int(r[f"found_{c}"]), int(r["of_class"]))
                for r in rows
                if r[f"found_{c}"]
            ]
            if found:
                line[f"power_{c}"] = f"{np.mean([h / n for h, n in found]):.4f}"
                line[f"any_{c}"] = (
                    f"{np.mean([one_of_few(h, n) for h, n in found]):.4f}"
                )
        others = [*(f"found_{c}" for c in FOUND), "region"]
        right = np.array([sum(int(row[name] or 0) for name in others) for row in rows])
        false = np.array([int(row["false"]) for row in rows])
        near = np.array([int(row["near"]) for row in rows])
        if "power_all" in line:
            line["lost"] = f"{np.mean([is_lost(row) for row in rows]):.4f}"
        line["empty"] = f"{(right + false + near == 0).mean():.4f}"
        line["with_false"] = f"{(false > 0).mean():.4f}"
        share = false / np.maximum(false + right, 1)
        line["false_share"] = f"{share.mean():.4f}"
        line["kept"] = kept(line["rule"], false, share)
        line["false_hits"] = f"{false.mean():.2f}"
        promised = {"posterior": f"{1 - POSTERIOR:.2f}", "bayes_factor": ""}
        line["level"] = promised.get(line["rule"], f"{LEVEL:.2f}")
        for name in ("axes_explain", "excess", "median_depth", "tested"):
            values = [float(row[name]) for row in rows if row[name] != ""]
            line[name] = f"{np.median(values):g}" if values else ""
        line["no_test"] = sum(row["note"] != "" for row in rows)
        summary.append(line)
    return summary


def summarise_stated(stated: list[dict[str, str]]) -> list[dict]:
    """Mean stated posterior and shares of limited and of all linked tags, over the seeds."""
    keys = [*KEY, "min_depth", "low", "high"]
    names = ["markers", "sum_posterior", "limited", "linked", "near"]
    bins: dict[tuple, np.ndarray] = defaultdict(lambda: np.zeros(len(names)))
    for row in stated:
        values = np.array([row[name] for name in names], float)
        bins[tuple(row[name] for name in keys)] += values
    table = []
    for key, (n, total, limited, linked, near) in bins.items():
        line = {**dict(zip(keys, key)), "markers": int(n), "near": int(near)}
        if n:
            line["stated"] = f"{total / n:.4f}"
            line["limited"] = f"{limited / n:.4f}"
            line["linked"] = f"{linked / n:.4f}"
        table.append(line)
    return table


SUMMARY = [*KEY, "command", "min_depth", "rule", "runs"]
SUMMARY += [f"{what}_{name}" for what in ("power", "any") for name in FOUND]
SUMMARY += [
    "lost",
    "empty",
    "with_false",
    "false_share",
    "false_hits",
    "level",
    "kept",
    "tested",
    "no_test",
]
SUMMARY += ["axes_explain", "excess", "median_depth"]
RELIABILITY = [
    *KEY,
    "min_depth",
    "low",
    "high",
    "markers",
    "stated",
    "limited",
    "linked",
    "near",
]


def parts_of(folder: Path, name: str, tasks: int | None = None) -> list[dict[str, str]]:
    """The rows of all parts, which have to be the complete set of one job array.

    `tasks` is the size of that array, when parts of others may be in the folder.
    """
    size = "*" if tasks is None else f"{tasks:04d}"
    paths = sorted(folder.glob(f"{name}.*-of-{size}.csv"))
    sets = {int(path.stem.rsplit("-of-", 1)[1]) for path in paths}
    if len(sets) == 1:
        count = sets.pop()
        expected = [folder / f"{name}.{i:04d}-of-{count:04d}.csv" for i in range(count)]
        if count and paths == expected:
            return [row for path in paths for row in read_csv(path)]
    sys.exit(f"{folder} has an incomplete or mixed set of {len(paths)} parts of {name}")


def check_tables(rows: list[dict], seeds: int, *, bins: bool = False) -> None:
    """Require one row for each planned comparison at each seed and depth."""
    if seeds < 1:
        raise ValueError("a simulation needs at least one seed")
    labels = ("low", "high") if bins else ("command", "rule")
    comparisons = list(zip(BINS[:-1], BINS[1:])) if bins else RULES
    expected = {
        (
            *[str(getattr(design, field)) for field in KEY],
            str(seed),
            str(depth),
            str(first),
            str(last),
        )
        for design in designs()
        for seed in range(1, seeds + 1)
        for depth in MIN_DEPTHS
        for first, last in comparisons
    }
    for row in rows:
        key = tuple(row[k] for k in (*KEY, "seed", "min_depth", *labels))
        if key not in expected:
            raise ValueError(f"unexpected or duplicate comparison {key}")
        expected.remove(key)
    if expected:
        raise ValueError(
            f"{len(expected)} missing comparisons, including {min(expected)}"
        )


def write_summary(
    program: str, parts: Path, results: Path, tasks: int | None = None, seeds: int = 20
) -> None:
    order = {tuple(str(getattr(d, k)) for k in KEY): i for i, d in enumerate(designs())}

    def rank(row: dict[str, str]) -> tuple:
        place = order[tuple(row[name] for name in KEY)]
        return place, int(row["seed"]), int(row["min_depth"])

    # The sort is stable, so the rules of one table stay in the order of the commands
    runs = parts_of(parts, "runs", tasks)
    stated = parts_of(parts, "stated", tasks)
    check_tables(runs, seeds)
    check_tables(stated, seeds, bins=True)
    runs.sort(key=rank)
    stated.sort(key=rank)
    write_csv(results / "ground_truth_runs.csv", runs, [*RUN, *COUNTS, *EXTRA])
    write_csv(results / "ground_truth_summary.csv", summarise(runs), SUMMARY)
    table = summarise_stated(stated)
    write_csv(results / "ground_truth_reliability.csv", table, RELIABILITY)
    write_csv(results / "ground_truth_limits.csv", limits(program), LIMITS)
    print(f"{len(runs)} rows summarised in {results}")


# --- Command line -------------------------------------------------------------------------


def run_part(args: argparse.Namespace, task: int, tasks: int) -> None:
    """The tables whose number leaves the rest `task` after division by `tasks`."""
    every = [
        (design, seed) for seed in range(1, args.seeds + 1) for design in designs()
    ]
    runs, stated = [], []
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [
            pool.submit(score, design, seed, args.rsx, args.threads)
            for design, seed in every[task::tasks]
        ]
        for (design, seed), job in zip(every[task::tasks], jobs):
            rows, bins = job.result()
            runs += rows
            stated += bins
            print(
                design.scenario,
                design.library,
                design.fish,
                design.depth,
                seed,
                flush=True,
            )
    name = f"{task:04d}-of-{tasks:04d}.csv"
    write_csv(args.parts / f"runs.{name}", runs, [*RUN, *COUNTS, *EXTRA])
    write_csv(args.parts / f"stated.{name}", stated, STATED)


def write_one(args: argparse.Namespace) -> None:
    """One table with its truth, for a look at the data or for the test of another model."""
    design = {**SCENARIOS, **SIZES}.get(args.scenario, Design())
    design = replace(
        design,
        scenario=args.scenario,
        fish=args.fish,
        depth=args.depth,
        library=args.library or design.library,
        scale=args.scale,
    )
    if args.private is not None:
        design = replace(design, private=args.private)
    args.outdir.mkdir(parents=True, exist_ok=True)
    sim = simulate(design, args.seed)
    write_table(sim, args.outdir)
    write_truth(sim, args.outdir)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("all", "run", "summary"):
        sub = commands.add_parser(name)
        sub.add_argument("--rsx", default="rsx", help="the program to test")
        sub.add_argument("--parts", type=Path, default=HERE / "ground-truth-parts")
        sub.add_argument("--results", type=Path, default=RESULTS)
        sub.add_argument("--seeds", type=int, default=20, help="tables of each design")
        if name != "summary":
            cores = os.cpu_count() or 2
            sub.add_argument(
                "--threads", type=int, default=2, help="threads of each rsx"
            )
            sub.add_argument("--workers", type=int, default=max(1, cores // 2))
        if name == "run":
            sub.add_argument("--task", type=int, required=True)
            sub.add_argument("--tasks", type=int, required=True)
    sub = commands.add_parser("table")
    sub.add_argument("--outdir", type=Path, required=True)
    names = ["grid", *SCENARIOS, *SIZES]
    sub.add_argument("--scenario", choices=names, default="grid")
    sub.add_argument("--fish", type=int, default=30, help="individuals of each sex")
    sub.add_argument("--depth", type=float, default=20.0, help="reads of two copies")
    sub.add_argument(
        "--library", choices=list(LIBRARIES), help="design of the libraries"
    )
    sub.add_argument("--scale", type=float, default=1.0, help="share of a full table")
    sub.add_argument(
        "--private", type=int, help="tags of a full table that a single fish carries"
    )
    sub.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    if args.command == "table":
        write_one(args)
    if args.command == "all":
        run_part(args, 0, 1)
        write_summary(args.rsx, args.parts, args.results, 1, args.seeds)
    if args.command == "run":
        run_part(args, args.task, args.tasks)
    if args.command == "summary":
        write_summary(args.rsx, args.parts, args.results, seeds=args.seeds)


if __name__ == "__main__":
    main()
