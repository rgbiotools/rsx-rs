#!/usr/bin/env python3
"""Reference values and coefficients for rsxcore/src/special.rs.

    python special_functions.py coefficients
    python special_functions.py table > rsxcore/tests/data/special_functions.tsv
    python special_functions.py random 20000 > random.tsv

None of the values uses a method of the Rust code. The incomplete gamma and beta functions
come from their convergent series (DLMF 8.7.1 and 8.17.8) and are compared with mpmath where
mpmath can calculate them. The other values come from the definitions, with enough digits for
the terms that cancel: every value has 80 correct digits or more before it is written with 20.
Whether one 2x2 table is more likely than another is decided in whole numbers. Needs mpmath,
and gmpy2 for a reasonable time.
"""

import math
import random
import sys
from fractions import Fraction

import mpmath as mp
from mpmath import mpf

mp.mp.dps = 80
# Values below are left out: the tests of 2x2 tables and means end at 1e-16
LEAST = {
    "gamma_q": mpf(10) ** -300,
    "student_t": mpf(10) ** -16,
    "student_tail": mpf(10) ** -300,
    "fisher": mpf(10) ** -16,
    "fisher_tie": mpf(10) ** -16,
}


def gamma_q(a, x):
    """Q(a, x) = 1 - P(a, x), with P from its series of positive terms in whole numbers."""
    if x > a + 60 * math.sqrt(a) + 800:
        return mpf(0)
    lost = (x - a - a * math.log(x / a)) / math.log(10) if x > a else 0
    with mp.workdps(int(100 + lost)):
        bits = mp.mp.prec + 40
        a_part, x_part = Fraction(a), Fraction(x)
        up = x_part.numerator * a_part.denominator
        down, step = a_part.numerator * x_part.denominator, a_part.denominator * x_part.denominator
        term = total = 1 << bits
        while term:
            down += step
            term = term * up // down
            total += term
        a, x = mpf(a), mpf(x)
        p = mp.exp(a * mp.log(x) - x - mp.loggamma(a + 1)) * mp.ldexp(mpf(total), -bits)
        return 1 - p


def student_t(t, df):
    """P(|T| >= |t|), the complement of I_y(1/2, df/2) with y = t^2 / (df + t^2)."""
    # The tail is below (1 + t^2/df)^(-df/2). Nothing below 1e-300 is written, and the
    # complement of the series loses as many digits as the tail has zeros.
    below = mpf(df) * mp.log1p(mpf(t) ** 2 / mpf(df)) / 2
    if below > 750:
        return mpf(0)
    lost = int(below / mp.log(10))
    with mp.workdps(140 + lost):
        t, df = mpf(t), mpf(df)
        half = mpf(1) / 2
        x, y = df / (df + t * t), t * t / (df + t * t)
        p, q, z = (half, df / 2, y) if y < half else (df / 2, half, x)
        term = total = mpf(1)
        n = 0
        while True:
            ratio = (p + q + n) / (p + 1 + n) * z
            term *= ratio
            total += term
            n += 1
            if ratio < 0.9 and term < total * mpf(10) ** -(130 + lost):
                break
        part = mp.exp(p * mp.log(z) + q * mp.log1p(-z) - log_beta(p, q)) / p * total
        return 1 - part if y < half else part


def log_beta(a, b):
    """ln B(a, b). The digits are enough to hold a + b, and the three terms after they cancel."""
    digits = abs(mp.log10(mpf(a))) + abs(mp.log10(mpf(b)))
    with mp.workdps(int(mp.mp.dps + 40 + 2 * digits)):
        a, b = mpf(a), mpf(b)
        return mp.loggamma(a) + mp.loggamma(b) - mp.loggamma(a + b)


def beta_binomial(k, n, alpha, beta):
    """ln B(k + alpha, n - k + beta) - ln B(alpha, beta)."""
    digits = abs(mp.log10(mpf(alpha))) + abs(mp.log10(mpf(beta))) + mp.log10(n + 1)
    with mp.workdps(int(120 + 2 * digits)):
        alpha, beta = mpf(alpha), mpf(beta)
        return log_beta(k + alpha, n - k + beta) - log_beta(alpha, beta)


def bayes_factor(n1, n2, t1, t2, alpha, beta):
    """Bayes factor of two prevalences against one, with the prior Beta(alpha, beta) for each."""
    with mp.workdps(100):
        separate = beta_binomial(n1, t1, alpha, beta) + beta_binomial(n2, t2, alpha, beta)
        return mp.exp(separate - beta_binomial(n1 + n2, t1 + t2, alpha, beta))


def product(first, last):
    """Product of the whole numbers from first to last, by halves so that the factors stay
    of one length."""
    if last - first < 8:
        return math.prod(range(first, last + 1), start=mp.libmp.MPZ(1))
    middle = (first + last) // 2
    return product(first, middle) * product(middle + 1, last)


def fisher(a, c, t1, t2):
    """Two-sided Fisher test: the share of the tables that are at most as likely as the
    observed one.

    The weight of a table relative to the observed one is a ratio of two products of whole
    numbers. Where 100 digits cannot tell it from 1, the two products are compared."""
    b, d = t1 - a, t2 - c
    with mp.workdps(100):
        least = mpf(10) ** -85
        near = mpf(10) ** -70
        kept = total = mpf(1)
        for grow, shrink in (((a, d), (b, c)), ((b, c), (a, d))):
            weight, (g, h), (s, r) = mpf(1), grow, shrink
            steps = 0
            while s and r:
                step = mpf(s * r) / ((g + 1) * (h + 1))
                weight *= step
                g, h, s, r = g + 1, h + 1, s - 1, r - 1
                steps += 1
                total += weight
                if abs(weight - 1) < near:
                    above = product(s + 1, s + steps) * product(r + 1, r + steps)
                    below = product(g - steps + 1, g) * product(h - steps + 1, h)
                    if above <= below:
                        kept += weight
                elif weight < 1:
                    kept += weight
                if step < 1 and weight < least * (1 - step):
                    break
        return kept / total


FUNCTIONS = {
    "gamma_q": gamma_q,
    "student_t": student_t,
    "student_tail": student_t,
    "log_beta": log_beta,
    "beta_binomial": beta_binomial,
    "beta_binomial_large": beta_binomial,
    "bayes_factor": bayes_factor,
    "fisher": fisher,
    "fisher_tie": fisher,
}


def around(value):
    """A border between two methods, and the numbers next to it."""
    return [value * (1 - 1e-9), math.nextafter(value, 0), value, math.nextafter(value, 1e308)]


def grid():
    shapes = [0.5, 1, 1.5, 2, 2.5, 3.5, 5, 7.5, 9.5, 10, 11.5, 12, 12.5, 15, 20, 37.5, 50, 100, 300]
    shapes += [1000, 2500, 5000, 1e4, 5e4, 1e5, 1e6, 1e8, 2147483647.5]
    for a in shapes:
        xs = [a * ratio for ratio in (1e-3, 0.1, 0.3, 0.7, 0.9, 1.1, 1.5, 3, 5, 10, 40)]
        xs += [a + z * math.sqrt(a) for z in (-6, -3, -1, -0.1, 0, 0.1, 0.5, 1, 2, 4, 8, 16, 30)]
        xs += around(a + 1.0) + around(0.5 * a) + around(2.0 * a) + [a + 0.5, a + 1.5]
        for x in sorted(set(xs)):
            if x > 0:
                yield "gamma_q", a, x

    dfs = [0.5, 1, 1.7, 2, 3, 4.6, 5, 10, 19.3, 30, 39, 41, 53.7, 60, 80, 105, 300, 1000, 12345.6]
    dfs += around(40.0) + [1e5, 1e6, 1e8, 1e10, 1e12, 1e15, 1e19, *around(1e20), 1e22, 1e300]
    for df in dfs:
        ts = [1e-9, 1e-3, 0.1, 0.5, 1, 1.5, 1.7, 1.74, 1.8, 2, 2.5, 3, 4, 5, 6, 7, 8, 8.2, 9, 12]
        ts += [16, 20, 50, 1e3, 1e8, *around(math.sqrt(df))]
        ts += [math.sqrt(1.5 / (df / 2 + 1) * df) * near for near in (1 - 1e-9, 1 + 1e-9)]
        for t in sorted(set(ts)):
            yield "student_t", t, df

    sizes = [1e-300, 1e-20, 1e-8, 1e-3, 0.1, 0.5, 1, 1.5, 2, 3.5, 7, *around(10.0), 12, 50]
    sizes += [100.5, 1e3, 1e5, 1e6, 1e7, 1e8, 1e10, 1e12, 1e16, 1e20, 1e100, 1e300]
    for i, a in enumerate(sizes):
        for b in sizes[i:]:
            yield "log_beta", a, b

    priors = [1e-8, 0.5, 1, 3, 9.5, 10, 80, 1e4, 1e8, 1e12, 1e16, 1e20]
    for k, n in ((0, 1), (1, 1), (9, 30), (30, 30), (150, 200), (3, 5000), (4 * 10**9, 8 * 10**9)):
        for alpha in priors:
            for beta in priors[:: 1 if n == 30 else 3]:
                yield "beta_binomial", k, n, alpha, beta

    yield from (("fisher", *table) for table in (
        (0, 0, 5, 5), (3, 0, 3, 3), (1, 9, 10, 10), (20, 0, 20, 20), (9, 5, 20, 11),
        (0, 7, 20, 20), (12, 12, 24, 24), (30, 11, 40, 38), (10, 0, 100, 100),
        (60, 40, 100, 100), (519, 450, 1000, 940), (500, 500, 1000, 1000), (3, 40, 2000, 9000),
        (504, 453, 10000, 9168), (5166, 3141, 100000, 66158), (501362, 498637, 10**6, 10**6),
        (499000, 501000, 10**6, 10**6), (1, 0, 10**9, 10**9), (1, 0, 1, 4 * 10**9),
        (0, 25, 4 * 10**9, 4 * 10**9), (2 * 10**9, 2 * 10**9 + 90000, 4 * 10**9, 4 * 10**9),
        (10**9, 10**9 + 90000, 4 * 10**9, 4 * 10**9 - 1), (4 * 10**9, 5, 4 * 10**9, 10),
    ))  # fmt: skip

    yield from far_grid()


def far_grid():
    """Arguments at the ends of binary64 and of the group sizes, after the rows of `grid`."""
    # The square of t leaves the range of binary64 above 1.34e154, and x = df / (df + t^2)
    # leaves it below
    far = [1e19, 1e77, 1e100, 1.3e154, 1.4e154, 1e155, 1e160, 1.87149613706298e169, 1e200]
    far += [2.1769147749388544e285, 1e300, 1.7e308]
    low = [1e-300, 1e-100, 1e-20, 1e-6, 1e-3, 0.01, 0.05, 0.1, 0.3]
    for df in low + [0.5, 0.562942715696088, 0.6109248875660883, 1, 1.5, 1.9, 3, 10, 35]:
        for t in far:
            yield "student_t", t, df
            yield "student_tail", t, df
    for df in low:
        for t in (1e-200, 1e-9, 1e-3, 0.1, 0.5, 1, 1.5, 2, 3, 5, 8, 12, 20, 50, 1e3, 1e8):
            yield "student_t", t, df
    # Tails that the p-value of a test cuts off at 1e-16
    for df in (0.5, 1, 2, 3, 5, 10, 30, 39, 41, 105, 1000, 1e5, 1e10, 1e15, 1e18, 1e19, 1e22):
        for t in (9, 12, 16, 20, 26, 30, 34, 37, 50, 100, 1e3, 1e5, 1e8, 1e12):
            yield "student_tail", t, df

    # ln B itself is in range where the logarithm of one gamma function is not
    huge = [1e150, 9.542686930158714e236, 9.551533811169913e236, 1e250, 1e300]
    huge += [2.5e305, 2.6e305, 1e306, 1e307, 1e308]
    for i, b in enumerate(huge):
        for a in [1e-300, 1e-8, 0.5, 1, 7, 9.999, 10, 12, 1e3, 1e16, 1e100, *huge[: i + 1]]:
            yield "log_beta", a, b

    # Counts of the size of the largest groups, and priors up to the end of binary64
    wide = [1e-8, 0.2, 1, 9.9, 100, 1e6, 1e9, 1e15, 1e16, 1e20, 1e100, 1e300, 1.7e308]
    giga = 10**9
    counts = ((4 * giga, 4 * giga), (8 * giga, 8 * giga), (0, 8 * giga), (1, 4 * giga))
    counts += ((3 * giga, 8 * giga), (2**32 - 1, 2**33 - 2), (3, 7))
    for k, n in counts:
        for alpha in wide:
            for beta in wide:
                yield "beta_binomial_large", k, n, alpha, beta

    yield from (("bayes_factor", *case) for case in (
        (4 * giga, 4 * giga, 4 * giga, 4 * giga, 9.9, 0.2),
        (4 * giga, 4 * giga, 4 * giga, 4 * giga, 1e15, 100.0),
        (4 * giga, 4 * giga, 4 * giga, 4 * giga, 1e9, 1.0),
        (4 * giga, 4 * giga, 4 * giga, 4 * giga, 1e16, 1.0),
        (2 * giga, 2 * giga + 50000, 4 * giga, 4 * giga, 1.0, 1.0),
        (3 * giga, 3 * giga - 70000, 4 * giga, 4 * giga, 0.5, 0.5),
        (2**32 - 1, 2**32 - 1, 2**32 - 1, 2**32 - 1, 1e20, 1e9),
        (18, 3, 20, 25, 1.0, 1.0), (18, 3, 20, 25, 1e18, 1e18), (9, 1, 10, 10, 8.0, 2.0),
    ))  # fmt: skip

    yield "fisher", 0, 0, 0, 0
    # Tables that are as likely as the observed one, or more likely by less than 1e-9. The
    # first two differ from a tie by one part in 4e18.
    yield from (("fisher_tie", *table) for table in (
        (2 * giga, 2 * giga, 4 * giga, 4 * giga - 2),
        (2 * giga - 1, 2 * giga - 1, 4 * giga, 4 * giga - 2),
        (50001, 50000, 99999, 100001), (6020000, 6000000, 12019998, 12020000),
        (4010000, 4000000, 8009998, 8010000), (2003000, 2000000, 4002998, 4003000),
        (2 * giga + 1, 2 * giga - 1, 4 * giga, 4 * giga),
        (2**31 + 1, 2**31 - 1, 2**32 - 1, 2**32 - 1),
        (2025900090, 2027970689, 4051710167, 4055851271), (30, 20, 50, 50), (10, 30, 30, 50),
        (3, 1, 6, 6), (7, 2, 9, 12), (2 * giga + 90000, 2 * giga, 4 * giga, 4 * giga),
    ))  # fmt: skip


def drawn(count):
    rng = random.Random(20261225)
    for _ in range(count):
        a = 10 ** rng.uniform(0, 6)
        near = a + rng.uniform(-8, 30) * math.sqrt(a)
        yield (
            "gamma_q",
            a,
            near if rng.random() < 0.7 and near > 0 else a * 10 ** rng.uniform(-1, 1),
        )
        df = 10 ** rng.uniform(-0.3, 12 if rng.random() < 0.5 else 2.5)
        yield (
            "student_t",
            rng.uniform(0, 12) if rng.random() < 0.8 else 10 ** rng.uniform(-3, 3),
            df,
        )
        low, high = rng.choice(((-3, 1), (0.5, 2), (1, 12), (-3, 12)))
        yield "log_beta", 10 ** rng.uniform(low, high), 10 ** rng.uniform(low, high)
        n = int(10 ** rng.uniform(0, 4))
        prior = 10 ** rng.uniform(-2, 4), 10 ** rng.uniform(-2, 4)
        yield "beta_binomial", rng.randint(0, n), n, *prior
        t1, t2 = (int(10 ** rng.uniform(0.5, 4.5)) for _ in range(2))
        rate = 10 ** rng.uniform(-3, -0.3)
        shift = rng.uniform(-5, 5) * math.sqrt(rate / min(t1, t2))
        cells = (round(t * min(1, max(0, rate + s))) for t, s in ((t1, shift), (t2, -shift)))
        yield "fisher", *cells, t1, t2

    # The ends of binary64 and of the group sizes, from numbers of their own so that the rows
    # above stay the same
    far = random.Random(20261226)
    for _ in range(count):
        yield "student_tail", 10 ** far.uniform(0, 308), 10 ** far.uniform(-6, 1.6)
        yield "student_t", 10 ** far.uniform(-3, 308), 10 ** far.uniform(-6, 0)
        low, high = far.choice(((1, 307.9), (200, 307.9), (-300, 307.9)))
        yield "log_beta", 10 ** far.uniform(low, high), 10 ** far.uniform(low, high)
        n = int(10 ** far.uniform(3, 9.93))
        low, high = far.choice(((-8, 2), (-2, 20), (6, 20), (-8, 300)))
        prior = 10 ** far.uniform(low, high), 10 ** far.uniform(low, high)
        yield "beta_binomial_large", far.randint(0, n), n, *prior
        # Two groups of nearly one size, and a table next to the image of another in them
        t1 = int(10 ** far.uniform(1, 8.5))
        t2 = t1 + far.randint(-3, 3)
        a = min(t1, max(0, t1 // 2 + round(far.uniform(-4, 4) * math.sqrt(t1) / 2)))
        yield "fisher_tie", a, min(t2, max(0, t1 - a + far.randint(-2, 2))), t1, t2


def fisher_of_all_tables(a, c, t1, t2):
    """The two-sided Fisher test from the binomial coefficients of every table."""
    marked = a + c
    cells = range(max(0, marked - t2), min(t1, marked) + 1)
    weights = [math.comb(t1, cell) * math.comb(t2, marked - cell) for cell in cells]
    observed = math.comb(t1, a) * math.comb(t2, c)
    return mpf(sum(weight for weight in weights if weight <= observed)) / sum(weights)


def beta_binomial_of_whole_numbers(k, n, alpha, beta):
    """ln of alpha (alpha + 1) ... (alpha + k - 1) times the same for beta and n - k, over
    the same for alpha + beta and n."""

    def rising(start, count):
        return math.prod(range(start, start + count))

    parts = rising(alpha, k) * rising(beta, n - k)
    return mp.log(mpf(parts) / rising(alpha + beta, n))


def write(rows):
    print("# Generated by scripts/mpmath/special_functions.py, do not edit.")
    print("# function, arguments, value")
    for name, *args in rows:
        value = FUNCTIONS[name](*args)
        if value is None or value < LEAST.get(name, -mp.inf):
            continue
        # mpmath sums other series, so a mistake in one of them shows. Whole numbers show
        # one in the walk from table to table and in the gamma functions.
        other = None
        if name == "gamma_q" and args[0] < 2000:
            other = mp.gammainc(mpf(args[0]), mpf(args[1]), mp.inf, regularized=True)
        if name.startswith("student_t") and 1e-6 <= args[1] < 2000:
            t, df = map(mpf, args)
            if t < 50 or t > 1e18:
                other = mp.betainc(df / 2, 0.5, 0, df / (df + t * t), regularized=True)
        if name.startswith("fisher") and args[2] + args[3] <= 3000:
            other = fisher_of_all_tables(*args)
        if name.startswith("beta_binomial") and args[1] <= 5000:
            if all(float(shape).is_integer() and shape <= 1e4 for shape in args[2:]):
                other = beta_binomial_of_whole_numbers(*(int(arg) for arg in args))
        if other is not None:
            # The error of a logarithm below 1 is absolute, as in the tests
            unit = max(1, abs(other)) if "beta" in name else other
            assert abs(value - other) < mpf(10) ** -30 * unit, (args, value, other)
        print(name, *(repr(arg) for arg in args), mp.nstr(value, 20), sep="\t")


def coefficients():
    """Coefficients that `special.rs` holds, as binary64 numbers."""
    # eta^2 / 2 = lambda - 1 - ln(lambda) gives lambda' (lambda - 1) = lambda eta
    count = 26
    lam = [Fraction(0), Fraction(1)]
    for m in range(2, count + 1):
        inner = sum(j * lam[j] * lam[m + 1 - j] for j in range(2, m))
        lam.append((lam[m - 1] - inner) / (m + 1))
    quotient = [Fraction(1)]
    for m in range(1, count):
        quotient.append(-sum(lam[k + 1] * quotient[m - k] for k in range(1, m + 1)))
    print("TEMME, eta / (lambda - 1) in powers of eta:")
    print(*(f"    {float(value)!r}," for value in quotient), sep="\n")

    # (sinh z / z)^(-1/2) in powers of z^2
    root = [Fraction(1)]
    for m in range(1, 9):
        parts = (
            (Fraction(-k, 2) - (m - k)) * root[m - k] / math.factorial(2 * k + 1)
            for k in range(1, m + 1)
        )
        root.append(sum(parts) / m)
    print("SINH_ROOT:")
    print(*(f"    {float(value)!r}," for value in root[1:]), sep="\n")


if __name__ == "__main__":
    match sys.argv[1:]:
        case ["coefficients"]:
            coefficients()
        case ["table"]:
            write(grid())
        case ["random", count]:
            write(drawn(int(count)))
        case _:
            sys.exit(__doc__)
