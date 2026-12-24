# GPL-3.0-or-later
# Copyright 2024--present rsx-rs developers
"""Reference values for the copy model behind `rsx classify`, with 30 digits.

The tests of `rsxcore/src/copy_model.rs` compare with the numbers printed here.
The script shares no code with the crate. It writes the model down directly:

- a chromosome carries the tag (T), another version (O) or nothing (N),
- the homogametic sex draws two alleles from X, the other one from X and one from Y,
- reads at the place are negative binomial, the share of the tag is beta-binomial,
- every hypothesis is summed over the complete lattice of depth and bias and over
  every pair of frequencies.

Run:

    uv run --with mpmath python scripts/copy_model_reference.py
"""

import math

from mpmath import mp, mpf

mp.dps = 30

# Read model `copies_v1`.
SHAPE = mpf("3")
SPREAD = mpf("0.01")
BIAS_SD = mpf("0.14")
BACKGROUND = mpf("0.0035")
ERRORS_TO_TAG = mpf("0.0003")
ERRORS_FROM_TAG = mpf("0.0065")
# Nine places in ten have a small bias, one in ten a large one.
BIAS_PARTS = [(mpf("0.9"), BIAS_SD / 4), (mpf("0.1"), 3 * BIAS_SD)]

# Priors, with fewer numbers of further copies than the default.
LINKED = mpf("0.01")
PLACES = [(0, mpf(2) / 3), (2, mpf(1) / 6), (8, mpf(1) / 6)]

FREQUENCY_NODES = 5
SILENT_NODES = 3
FLOOR = mpf(10) ** -60

SIZES = ["0.6", "1.1", "0.9", "1.4", "0.8", "1.0", "0.7", "1.3", "1.6", "0.5", "1.2", "0.9"]
HETEROGAMETIC = [0, 1, 2, 5, 6, 7, 8]
STRATA = [range(0, 5), range(5, 12)]
MARKERS = {
    "Y version": (
        [9, 14, 11, 0, 0, 12, 8, 15, 21, 0, 0, 0],
        [10, 15, 8, 30, 17, 9, 9, 14, 18, 12, 25, 20],
    ),
    "shared with X": (
        [7, 12, 20, 13, 0, 11, 9, 12, 16, 0, 11, 0],
        [8, 13, 0, 15, 18, 12, 6, 17, 20, 9, 12, 19],
    ),
    "no other version": (
        [6, 12, 9, 0, 0, 10, 7, 14, 15, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    ),
    "further copies": (
        [5, 9, 8, 0, 0, 10, 6, 12, 14, 0, 0, 0],
        [50, 88, 70, 130, 75, 90, 60, 120, 150, 45, 110, 85],
    ),
    "not linked": (
        [8, 0, 10, 14, 7, 0, 6, 13, 15, 5, 0, 9],
        [7, 20, 0, 13, 9, 19, 7, 0, 16, 0, 22, 10],
    ),
}

GENOTYPES = ["TT", "TO", "TN", "OO", "ON", "NN"]
PATTERNS = [
    ("none", "all"),
    ("none", "some"),
    ("all", "none"),
    ("some", "none"),
    ("some", "all"),
    ("all", "some"),
    ("some", "some"),
]
KINDS = ["YW-only", "YW-version", "YW-repeat", "XZ-shared", "XZ-linked", "unlinked"]


def beta_nodes(n):
    return [mp.sin((2 * k - 1) * mp.pi / (4 * n)) ** 2 for k in range(1, n + 1)]


def point_sets():
    """Frequencies (T, O, N) of a chromosome for every assumption, with a name for each."""
    some, silent = beta_nodes(FREQUENCY_NODES), beta_nodes(SILENT_NODES)
    sets = {}
    for carried, tags in (("none", [mpf(0)]), ("some", some)):
        for rest, shares in (("other", [mpf(0)]), ("nothing", [mpf(1)]), ("both", silent)):
            sets[carried, rest] = [(q, (1 - q) * (1 - u), (1 - q) * u) for q in tags for u in shares]
    sets["all", "other"] = [(mpf(1), mpf(0), mpf(0))]
    return sets


def log_negative_binomial(n, mean):
    return (
        mp.loggamma(n + SHAPE)
        - mp.loggamma(SHAPE)
        - mp.loggamma(n + 1)
        + SHAPE * mp.log(SHAPE / (SHAPE + mean))
        + n * mp.log(mean / (SHAPE + mean))
    )


def log_beta_binomial(k, n, p):
    a = p * (1 - SPREAD) / SPREAD
    b = (1 - p) * (1 - SPREAD) / SPREAD
    return mp.log(mp.binomial(n, k)) + mp.log(mp.beta(k + a, n - k + b)) - mp.log(mp.beta(a, b))


def bias_lattice(resolution):
    """Biases with their spacing: narrow steps in the middle, wide ones outside."""
    narrow, wide = (mpf("1.5") / mp.sqrt(sd**-2 + resolution**-2) for _, sd in BIAS_PARTS)
    end = mpf("3.5") * BIAS_PARTS[1][1]
    half = [(mpf(0), narrow)]
    while half[-1][0] < end:
        k = len(half)
        spacing = narrow + (wide - narrow) * k**2 / mpf(k**2 + 64)
        half.append((wide * k - 8 * (wide - narrow) * mp.atan(mpf(k) / 8), spacing))
    return [(-bias, spacing) for bias, spacing in half[:0:-1]] + half


def lattice(tag, other, sizes, further):
    """Depths of the complete lattice, and its biases with their spacing."""
    total = [t + o for t, o in zip(tag, other)]
    rates = sorted(n / s for n, s in zip(total, sizes) if n > 0)
    covered = len(rates)
    low, high = (rates[math.floor((covered - 1) * p + 0.5)] for p in (0.1, 0.9))
    mean_rate = sum(rates) / covered
    mean_reads = mpf(sum(total)) / covered
    low, high = min(low, mean_rate), max(high, mean_rate)
    both = max(1, sum(t >= 2 and o >= 2 for t, o in zip(tag, other)))
    step_depth = mpf("1.5") * mp.sqrt((1 / SHAPE + 1 / max(mean_reads, 1)) / covered)
    resolution = mp.sqrt((4 / max(mean_reads, 1) + 4 * SPREAD) / both)
    first = mp.log(low) - mp.log(further + 2) - 1
    last = mp.log(high) - mp.log(max(1, further)) + 1
    depths = [first + i * step_depth for i in range(int(mp.ceil((last - first) / step_depth)) + 1)]
    return depths, bias_lattice(max(resolution, mpf("0.0125")))


def bias_density(bias):
    return sum(share * mp.npdf(bias, 0, sd) for share, sd in BIAS_PARTS)


def genotype_likelihoods(t, o, size, further, depth, bias):
    values = []
    for genotype in GENOTYPES:
        tag = genotype.count("T") + BACKGROUND
        rest = genotype.count("O") + further + BACKGROUND
        seen_tag = (tag + ERRORS_TO_TAG * rest) * mp.exp(bias / 2)
        seen_rest = (rest + ERRORS_FROM_TAG * tag) * mp.exp(-bias / 2)
        mean = mp.exp(depth) * size * (seen_tag + seen_rest)
        values.append(
            log_negative_binomial(t + o, mean)
            + log_beta_binomial(t, t + o, seen_tag / (seen_tag + seen_rest))
        )
    return values


def quantile(weights, p):
    """Quantile of a frequency whose nodes stand for equal parts of asin(sqrt(frequency))."""
    total, below = sum(weights), mpf(0)
    for k, weight in enumerate(weights):
        here = weight / total
        if below + here >= p or k + 1 == len(weights):
            return mp.sin((k + (p - below) / here) * mp.pi / (2 * len(weights))) ** 2
        below += here


def evaluate(tag, other):
    sizes = [mpf(s) for s in SIZES]
    male = [mpf("0.95") if i in HETEROGAMETIC else mpf("0.05") for i in range(len(sizes))]
    sets = point_sets()
    points = [(name, k, point) for name, members in sets.items() for k, point in enumerate(members)]
    free = [i for i, (name, _, _) in enumerate(points) if name == ("some", "both")]
    kinds = dict.fromkeys(KINDS, mpf(0))
    places, on_x, on_y = {}, {}, {}
    for further, p_place in PLACES:
        places[further] = mpf(0)
        joint = {}
        depths, biases = lattice(tag, other, sizes, further)
        for depth in depths:
            for bias, spacing in biases:
                base, relative = mp.log(bias_density(bias) * spacing), []
                for t, o, size in zip(tag, other, sizes):
                    values = genotype_likelihoods(t, o, size, further, depth, bias)
                    best = max(values)
                    base += best
                    relative.append([mp.exp(v - best) for v in values])
                # Probability of the reads of a stratum for every pair of frequencies.
                table = {}
                for ix, (_, _, x) in enumerate(points):
                    rows = []
                    for (tt, to, tn, oo, on, nn), p in zip(relative, male):
                        given_x = [
                            x[0] * tt + x[1] * to + x[2] * tn,
                            x[0] * to + x[1] * oo + x[2] * on,
                            x[0] * tn + x[1] * on + x[2] * nn,
                        ]
                        homogametic = sum(a * b for a, b in zip(x, given_x))
                        rows.append(([p * v for v in given_x], (1 - p) * homogametic + FLOOR))
                    for iy, (_, _, y) in enumerate(points):
                        for number, members in enumerate(STRATA):
                            product = mpf(1)
                            for i in members:
                                given_y, rest = rows[i]
                                product *= sum(a * b for a, b in zip(y, given_y)) + rest
                            table[number, ix, iy] = product
                weight = mp.exp(base)
                for ix in free:
                    for iy in free:
                        product = mpf(1)
                        for number in range(len(STRATA)):
                            product *= table[number, ix, iy]
                        joint[ix, iy] = joint.get((ix, iy), 0) + weight * product
                members_of = {}
                for i, (name, _, _) in enumerate(points):
                    members_of.setdefault(name, []).append(i)
                for on_x_carried, on_y_carried in PATTERNS:
                    x_sets = [name for name in sets if name[0] == on_x_carried]
                    y_sets = [name for name in sets if name[0] == on_y_carried]
                    for x_set in x_sets:
                        for y_set in y_sets:
                            evidence = weight * p_place * LINKED / (len(PATTERNS) * len(x_sets) * len(y_sets))
                            for number in range(len(STRATA)):
                                cells = [
                                    table[number, a, b] for a in members_of[x_set] for b in members_of[y_set]
                                ]
                                evidence *= sum(cells) / len(cells)
                            if on_y_carried == "none" or on_x_carried == "all":
                                kind = "XZ-linked"
                            elif on_x_carried == "some":
                                kind = "XZ-shared"
                            elif further:
                                kind = "YW-repeat"
                            else:
                                kind = "YW-only" if x_set[1] == "nothing" else "YW-version"
                            kinds[kind] += evidence
                            places[further] += evidence
                shared = [name for name in sets if name[0] == "some"]
                for name in shared:
                    evidence = weight * p_place * (1 - LINKED) / len(shared)
                    for number in range(len(STRATA)):
                        cells = [table[number, a, a] for a in members_of[name]]
                        evidence *= sum(cells) / len(cells)
                    kinds["unlinked"] += evidence
                    places[further] += evidence
        total = sum(joint.values())
        on_x[further] = {ix: sum(joint[ix, iy] for iy in free) / total for ix in free}
        on_y[further] = {iy: sum(joint[ix, iy] for ix in free) / total for iy in free}
    total = sum(kinds.values())
    for further in places:
        places[further] /= total
    x_weights, y_weights = (
        [sum(places[m] * side[m][i] for m in places) for i in free] for side in (on_x, on_y)
    )

    def by_frequency(weights):
        return [sum(weights[k * SILENT_NODES : (k + 1) * SILENT_NODES]) for k in range(FREQUENCY_NODES)]

    def frequency(weights, allele):
        return sum(w * points[i][2][allele] for w, i in zip(weights, free))

    return {
        "posterior": [kinds[kind] / total for kind in KINDS],
        "further_copies": max(places, key=places.get),
        "p_further_copies": sum(p for m, p in places.items() if m),
        "xz_frequency": frequency(x_weights, 0),
        "xz_upper95": quantile(by_frequency(x_weights), mpf("0.95")),
        "xz_silent": frequency(x_weights, 2),
        "yw_frequency": frequency(y_weights, 0),
        "yw_lower95": quantile(by_frequency(y_weights), mpf("0.05")),
    }


def main():
    for name, (tag, other) in MARKERS.items():
        print(f"# {name}")
        for key, value in evaluate(tag, other).items():
            values = value if isinstance(value, list) else [value]
            print(key, *(v if isinstance(v, int) else float(v) for v in values))


if __name__ == "__main__":
    main()
