# GPL-3.0-or-later
# Copyright 2024--present rsx-rs developers
"""Reference values for the copy model behind `rsx classify`, with 30 digits.

The tests of `rsxcore/src/copy_model.rs` compare with the numbers printed here.
The script shares no code with the crate. It writes the model down directly:

- a chromosome carries the tag (T), another version (O) or nothing (N),
- the homogametic sex draws two alleles from X, the other one from X and one from Y,
- reads at the place are negative binomial, the share of the tag is beta-binomial,
- the frequencies of a stratum have a beta distribution around common ones,
- every hypothesis is summed over the complete lattice of depth and bias, over
  every pair of common frequencies and over every pair of those in a stratum,
- the shares of chromosomes with the tag come from each stratum by itself.

Run:

    uv run --with mpmath python scripts/copy_model_reference.py
"""

import math
from multiprocessing import Pool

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
STRATA_FST = mpf("0.25")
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


def scatter(centres):
    """Weights of the frequencies 0, all centres and 1 in a stratum, around each centre."""
    grid = [mpf(0), *centres, mpf(1)]
    # The variance that the interpolation between the nodes adds comes off first.
    widening = mp.pi**2 / (6 * len(centres) ** 2)
    fst = (STRATA_FST - widening) / (1 - widening)
    weights = []
    for k, centre in enumerate(centres):
        row = [mpf(0)] * len(grid)
        if fst < mpf("0.001"):
            row[k + 1] = mpf(1)
        else:
            a, b = centre * (1 - fst) / fst, (1 - centre) * (1 - fst) / fst
            for j, (left, right) in enumerate(zip(grid, grid[1:])):
                mass = mp.betainc(a, b, left, right, regularized=True)
                moment = centre * mp.betainc(a + 1, b, left, right, regularized=True)
                row[j] += (right * mass - moment) / (right - left)
                row[j + 1] += (moment - left * mass) / (right - left)
        weights.append(row)
    return weights


def frequencies():
    """Frequencies (T, O, N) in a stratum, and the common ones as weights on them.

    A common frequency belongs to one of seven sets: which of the chromosomes carry
    the tag, and what the others carry.
    """
    tags, silent = beta_nodes(FREQUENCY_NODES), beta_nodes(SILENT_NODES)
    points = [(q, u) for q in [mpf(0), *tags] for u in [mpf(0), *silent, mpf(1)]]
    number = {point: i for i, point in enumerate(points)}
    everyone = len(points)
    of_tag, of_silent = scatter(tags), scatter(silent)
    q_grid, u_grid = [mpf(0), *tags, mpf(1)], [mpf(0), *silent, mpf(1)]

    def spread(tag_weights, silent_weights):
        """Independent weights of the two frequencies, on the points."""
        weights = {}
        for q, on_tag in zip(q_grid, tag_weights):
            for u, on_silent in zip(u_grid, silent_weights):
                point = everyone if q == 1 else number[q, u]
                weights[point] = weights.get(point, 0) + on_tag * on_silent
        return {point: weight for point, weight in weights.items() if weight}

    first = [mpf(1)] + [mpf(0)] * (len(q_grid) - 1)
    only_other = [mpf(1)] + [mpf(0)] * (len(u_grid) - 1)
    sets = {}
    for carried, tag_rows in (("none", [first]), ("some", of_tag)):
        for rest, silent_rows in (
            ("other", [only_other]),
            ("nothing", [only_other[::-1]]),
            ("both", of_silent),
        ):
            sets[carried, rest] = [spread(row, other) for row in tag_rows for other in silent_rows]
    sets["all", "other"] = [{everyone: mpf(1)}]
    shares = [(q, (1 - q) * (1 - u), (1 - q) * u) for q, u in points] + [(mpf(1), mpf(0), mpf(0))]
    inner = [number[q, u] for q in tags for u in silent]
    return shares, sets, inner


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


def quantile(mean, square, p):
    """Quantile of the beta distribution with this mean and mean square."""
    total = mean * (1 - mean) / (square - mean**2) - 1
    low, high = mpf(0), mpf(1)
    for _ in range(80):
        middle = (low + high) / 2
        if mp.betainc(mean * total, (1 - mean) * total, 0, middle, regularized=True) < p:
            low = middle
        else:
            high = middle
    return low


def kind_of(x_set, y_carried, further):
    if y_carried == "none" or x_set[0] == "all":
        return "XZ-linked"
    if x_set[0] == "some":
        return "XZ-shared"
    if further:
        return "YW-repeat"
    return "YW-only" if x_set[1] == "nothing" else "YW-version"


def evaluate(marker):
    tag, other = marker
    sizes = [mpf(s) for s in SIZES]
    male = [mpf("0.95") if i in HETEROGAMETIC else mpf("0.05") for i in range(len(sizes))]
    points, sets, inner = frequencies()
    common = [(name, weights) for name, members in sets.items() for weights in members]
    of_set = {name: [i for i, (own, _) in enumerate(common) if own == name] for name in sets}
    # Parts of the strata in all X and in all Y chromosomes.
    y_of = [sum(male[i] for i in members) for members in STRATA]
    x_of = [2 * len(members) - y for members, y in zip(STRATA, y_of)]
    x_of, y_of = ([part / sum(parts) for part in parts] for parts in (x_of, y_of))

    kinds = dict.fromkeys(KINDS, mpf(0))
    places = {}
    # Weighted sums of: tag on X, its square, nothing on X, tag on Y, its square.
    shares = [mpf(0)] * 5
    for further, p_place in PLACES:
        places[further] = mpf(0)
        depths, biases = lattice(tag, other, sizes, further)
        for depth in depths:
            for bias, spacing in biases:
                base, relative = mp.log(bias_density(bias) * spacing), []
                for t, o, size in zip(tag, other, sizes):
                    values = genotype_likelihoods(t, o, size, further, depth, bias)
                    best = max(values)
                    base += best
                    relative.append([mp.exp(v - best) for v in values])
                linked = [[mpf(1)] * len(common) for _ in common]
                same = [mpf(1)] * len(common)
                means = [mpf(0)] * 5
                variance_x = variance_y = mpf(0)
                for number, members in enumerate(STRATA):
                    # Probability of the reads for every pair of frequencies.
                    table = []
                    for x in points:
                        rows = []
                        for i in members:
                            (tt, to, tn, oo, on, nn), p = relative[i], male[i]
                            given_x = [
                                x[0] * tt + x[1] * to + x[2] * tn,
                                x[0] * to + x[1] * oo + x[2] * on,
                                x[0] * tn + x[1] * on + x[2] * nn,
                            ]
                            homogametic = sum(a * b for a, b in zip(x, given_x))
                            rows.append(([p * v for v in given_x], (1 - p) * homogametic + FLOOR))
                        table.append(
                            [
                                mp.fprod(sum(a * b for a, b in zip(y, given)) + rest for given, rest in rows)
                                for y in points
                            ]
                        )
                    # Average over the frequencies of the stratum, first those of X.
                    over_x = [
                        [sum(w * table[ix][iy] for ix, w in weights.items()) for iy in range(len(points))]
                        for _, weights in common
                    ]
                    for cx in range(len(common)):
                        for cy, (_, weights) in enumerate(common):
                            linked[cx][cy] *= sum(w * over_x[cx][iy] for iy, w in weights.items())
                    for c, (_, weights) in enumerate(common):
                        same[c] *= sum(w * table[i][i] for i, w in weights.items())
                    # Shares in this stratum, with nothing excluded.
                    cells = [(points[ix], points[iy], table[ix][iy]) for ix in inner for iy in inner]
                    total = sum(value for _, _, value in cells)
                    tag_x = sum(x[0] * value for x, _, value in cells) / total
                    square_x = sum(x[0] ** 2 * value for x, _, value in cells) / total
                    silent_x = sum(x[2] * value for x, _, value in cells) / total
                    tag_y = sum(y[0] * value for _, y, value in cells) / total
                    square_y = sum(y[0] ** 2 * value for _, y, value in cells) / total
                    means[0] += x_of[number] * tag_x
                    means[2] += x_of[number] * silent_x
                    means[3] += y_of[number] * tag_y
                    variance_x += x_of[number] ** 2 * (square_x - tag_x**2)
                    variance_y += y_of[number] ** 2 * (square_y - tag_y**2)
                means[1] = variance_x + means[0] ** 2
                means[4] = variance_y + means[3] ** 2

                here = dict.fromkeys(KINDS, mpf(0))
                weight = mp.exp(base) * p_place
                for x_carried, y_carried in PATTERNS:
                    x_sets = [name for name in sets if name[0] == x_carried]
                    y_sets = [name for name in sets if name[0] == y_carried]
                    prior = LINKED / (len(PATTERNS) * len(x_sets) * len(y_sets))
                    for x_set in x_sets:
                        for y_set in y_sets:
                            cells = [linked[a][b] for a in of_set[x_set] for b in of_set[y_set]]
                            kind = kind_of(x_set, y_carried, further)
                            here[kind] += weight * prior * sum(cells) / len(cells)
                shared = [name for name in sets if name[0] == "some"]
                for name in shared:
                    cells = [same[a] for a in of_set[name]]
                    here["unlinked"] += weight * (1 - LINKED) / len(shared) * sum(cells) / len(cells)
                for kind, evidence in here.items():
                    kinds[kind] += evidence
                    places[further] += evidence
                for i, mean in enumerate(means):
                    shares[i] += sum(here.values()) * mean
    total = sum(kinds.values())
    tag_x, square_x, silent_x, tag_y, square_y = (share / total for share in shares)
    return {
        "posterior": [kinds[kind] / total for kind in KINDS],
        "further_copies": max(places, key=places.get),
        "p_further_copies": sum(p for m, p in places.items() if m) / total,
        "xz_frequency": tag_x,
        "xz_upper95": quantile(tag_x, square_x, mpf("0.95")),
        "xz_silent": silent_x,
        "yw_frequency": tag_y,
        "yw_lower95": quantile(tag_y, square_y, mpf("0.05")),
    }


def main():
    with Pool(len(MARKERS)) as pool:
        results = pool.map(evaluate, MARKERS.values())
    for name, result in zip(MARKERS, results):
        print(f"# {name}")
        for key, value in result.items():
            values = value if isinstance(value, list) else [value]
            print(key, *(v if isinstance(v, int) else float(v) for v in values))


if __name__ == "__main__":
    main()
