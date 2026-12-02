#!/usr/bin/env python3
"""Certify the ordinary finite heat-trace dimension for two 609-route readings."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

from flint import arb, ctx


SOURCE = "ch39-finite-routed-wilson-trace.py"
SOURCE_DIGEST = "172df6849f70abccbaf823113bfd0e31db5d6df22e68b6914c7eeaf5e3f218d9"
MARKS = 609
N = 21 * MARKS
ANGLE = Fraction("6.899")
TOLERANCE = Fraction("0.001")
ADDITIVE_BOUND = 885_221_000


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def rational(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def enclosed(value, lower, upper):
    return rational(lower) < value < rational(upper)


def correction(w, s, c):
    return (2 * w**2 + 2 * w + 1) * c / s + w * (c / s)**2


def check_small_cases():
    # Independent Gibbs sums for the five states with weights (4,1,1,1,1).
    weights = (4, 1, 1, 1, 1)
    high = (0, 1, 1, 1, 1)
    means = [
        Fraction(sum(level * weight**power for level, weight in zip(high, weights, strict=True)),
                 sum(weight**power for weight in weights))
        for power in (1, 2)
    ]
    require(means == [Fraction(1, 2), Fraction(1, 5)], "five-state Gibbs sums")
    width = rational(means[0] - means[1]) * arb(4).log()
    require(rational(Fraction(2, 5)) < width < rational(Fraction(9, 20)), "five-state width")

    # Test the rational polynomial identity from the cross multiplication.
    # Here s is independent so all comparisons, including equality, are exact.
    signs = set()
    for w in (Fraction(1, 2), Fraction(1), Fraction(2)):
        for s in (3, 4, 6, 100):
            for n in range(1, 120):
                c = n - w * s
                direct = (w + 1) * n * s * (s - 1) - w * (s**2 + n) * (s + n)
                residual = c - w * (w + 1)**2 - correction(w, s, c)
                require(direct == s**2 * residual, "integer multiplicity equivalence")
                signs.add((direct > 0) - (direct < 0))
    require(signs == {-1, 0, 1}, "both sides and equality in integer check")
    print("Independent five-state Gibbs sum and rational integer equivalence passed.", flush=True)


def published_readings():
    path = Path(__file__).resolve().with_name(SOURCE)
    require(sha256(path.read_bytes()).hexdigest() == SOURCE_DIGEST, "bf4922b2 source digest")
    source = run_path(str(path))
    require(source["SENDERS"] * MARKS == N and source["RECEIVERS"] == 29, "routing parameters")
    x = source["tilt"](ANGLE)
    y = x / 2
    rx = source["trace"](MARKS, x)[1]
    ry = source["trace"](MARKS, y)[1]
    w = N * y * (rx - ry - rational(2*TOLERANCE))
    require(enclosed(w, "959.50877613660750130048447249651", "959.50877613660750130048447249653"),
            f"published two-reading width: {w}")
    return x, rx, ry, w


def check_bounds(w, s, a):
    # Rational sufficient bounds for every c in [a+1,a+2].
    w_hi = Fraction("959.5087761367")
    a_hi = w_hi * (w_hi + 1)**2
    require(a < rational(a_hi) and a_hi + 2 < ADDITIVE_BOUND, "strict additive endpoint")
    s_lo = 2**60
    require(w + 1 > 60 and s > s_lo, "elementary exponential lower bound")
    require(correction(w_hi, s_lo, a_hi + 2) < 1, "uniform rational correction bound")
    lower = 1 + w*s
    log_10 = arb(10).log()
    log_lower = lower.log() / log_10
    log_upper = (lower + ADDITIVE_BOUND).log() / log_10
    require(rational("420.12571024713386939370103209469") < log_lower and
            log_upper < rational("420.12571024713386939370103209470"),
            "strict base-10 logarithm enclosure for D_min")
    require(arb(ADDITIVE_BOUND) / lower < rational("6.63e-412"), "relative bound")
    print(f"log10(real lower bound) = {log_lower.str(42)}", flush=True)
    print(f"real lower bound / 10^420 = {(lower / 10**420).str(38)}", flush=True)
    print("0 < D_min - (1+w*exp(w+1)) < 885221000, relative gap < 6.63e-412.", flush=True)


def scaled_residual(w, s, a, n, c):
    """Return s*(F(log(s),n)-w), with leading cancellation removed."""
    return (c - a - correction(w, s, c)) / ((1 + n / s**2) * (1 + n / s))


def check_exact_minimum(w, s, a):
    cutoff = w * s + a
    floor = cutoff.floor().unique_fmpz()
    require(floor is not None, "unambiguous floor of the enclosed exact cutoff")
    fraction = cutoff - arb(floor)
    require(0 < fraction < 1, "cutoff lies strictly between adjacent integers")
    n = arb(floor)
    c = a - fraction
    g = w + 1
    curvature = 1 / (g + 1)**2
    derivative = c / (g * (s + n)) + 1 / (s - 1) + 2 * n / (s**2 + n)
    require(0 < derivative < curvature, "log-width maximum lies in (g,g+1)")
    residual = scaled_residual(w, s, a, n, c)
    require(residual / w + s * derivative**2 / (2 * curvature) < 0,
            "floor fails even at the maximum over gaps")
    require(scaled_residual(w, s, a, n + 1, c + 1) > 0, "next multiplicity fits at g=w+1")
    gap = c + 1
    require(enclosed(gap, "885220833.71076", "885220833.71077"), "exact additive gap")
    print(f"D_min - (1+w*exp(w+1)) = {gap.str(23)}", flush=True)
    print(f"fractional part of w*exp(w+1)+w*(w+1)^2 = {fraction.str(16)}", flush=True)
    print("D_min = 1 + ceil(w*exp(w+1)+w*(w+1)^2) for these two exact readings.", flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true", help="certify the integer threshold at 1664 bits")
    args = parser.parse_args()
    ctx.prec, ctx.threads = (1664 if args.exact else 192), 1
    check_small_cases()
    x, rx, ry, w = published_readings()
    print(f"N={N}, x={x.str(32)}, y=x/2", flush=True)
    print(f"R_orig(x)={rx.str(35)}, R_orig(y)={ry.str(35)}", flush=True)
    print(f"w={w.str(45)}", flush=True)
    s, a = (w + 1).exp(), w * (w + 1)**2
    check_bounds(w, s, a)
    if args.exact:
        check_exact_minimum(w, s, a)


if __name__ == "__main__":
    main()
