#!/usr/bin/env python3
"""Reference values and coefficients for rsxcore/src/special.rs.

    python special_functions.py coefficients
    python special_functions.py table > rsxcore/tests/data/special_functions.tsv
    python special_functions.py random 20000 > random.tsv

None of the values uses a method of the Rust code. The incomplete gamma and beta functions
come from their convergent series (DLMF 8.7.1 and 8.17.8) and are compared with mpmath where
mpmath can calculate them. The other values come from the definitions, with enough digits for
the terms that cancel. Needs mpmath, and gmpy2 for a reasonable time.
"""

import math
import random
import sys
from fractions import Fraction

import mpmath as mp
from mpmath import mpf

mp.mp.dps = 50
# Values below are left out: the tests of 2x2 tables and means end at 1e-16
LEAST = {"gamma_q": mpf(10) ** -300, "student_t": mpf(10) ** -16, "fisher": mpf(10) ** -16}


def gamma_q(a, x):
    """Q(a, x) = 1 - P(a, x), with P from its series of positive terms in whole numbers."""
    if x > a + 60 * math.sqrt(a) + 800:
        return mpf(0)
    lost = (x - a - a * math.log(x / a)) / math.log(10) if x > a else 0
    with mp.workdps(int(70 + lost)):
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
    if df * math.log1p(t * t / df) > 200:
        return mpf(0)
    with mp.workdps(120):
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
            if ratio < 0.9 and term < total * mpf(10) ** -115:
                break
        part = mp.exp(p * mp.log(z) + q * mp.log1p(-z) - log_beta(p, q)) / p * total
        return 1 - part if y < half else part


def log_beta(a, b):
    a, b = mpf(a), mpf(b)
    digits = abs(mp.log10(a)) + abs(mp.log10(b))
    with mp.workdps(int(mp.mp.dps + 20 + 2 * digits)):
        return mp.loggamma(a) + mp.loggamma(b) - mp.loggamma(a + b)


def beta_binomial(k, n, alpha, beta):
    """ln B(k + alpha, n - k + beta) - ln B(alpha, beta)."""
    alpha, beta = mpf(alpha), mpf(beta)
    digits = abs(mp.log10(alpha)) + abs(mp.log10(beta)) + mp.log10(n + 1)
    with mp.workdps(int(70 + 2 * digits)):
        return log_beta(k + alpha, n - k + beta) - log_beta(alpha, beta)


def fisher(a, c, t1, t2):
    """Two-sided Fisher test, or None if a table is more likely than the observed one by
    less than the 1e-9 that the test allows for rounding."""
    b, d = t1 - a, t2 - c
    with mp.workdps(60):
        least = mpf(10) ** -45
        kept = total = mpf(1)
        for grow, shrink in (((a, d), (b, c)), ((b, c), (a, d))):
            weight, (g, h), (s, r) = mpf(1), grow, shrink
            while s and r:
                step = mpf(s * r) / ((g + 1) * (h + 1))
                weight *= step
                g, h, s, r = g + 1, h + 1, s - 1, r - 1
                total += weight
                if weight <= 1 + least:
                    kept += weight
                elif weight < 1 + mpf(10) ** -8:
                    return None
                if step < 1 and weight < least * (1 - step):
                    break
        return kept / total


FUNCTIONS = {
    "gamma_q": gamma_q,
    "student_t": student_t,
    "log_beta": log_beta,
    "beta_binomial": beta_binomial,
    "fisher": fisher,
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


def write(rows):
    print("# Generated by scripts/mpmath/special_functions.py, do not edit.")
    print("# function, arguments, value")
    for name, *args in rows:
        value = FUNCTIONS[name](*args)
        if value is None or value < LEAST.get(name, -mp.inf):
            continue
        # mpmath sums other series, so a mistake in one of them shows
        if name == "gamma_q" and args[0] < 2000:
            other = mp.gammainc(mpf(args[0]), mpf(args[1]), mp.inf, regularized=True)
            assert abs(value - other) < mpf(10) ** -30 * other, (args, value, other)
        if name == "student_t" and args[1] < 2000 and args[0] < 50:
            t, df = map(mpf, args)
            other = mp.betainc(df / 2, 0.5, 0, df / (df + t * t), regularized=True)
            assert abs(value - other) < mpf(10) ** -30 * other, (args, value, other)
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
