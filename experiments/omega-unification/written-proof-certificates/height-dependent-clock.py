#!/usr/bin/env python3
"""Interval certificate for the redraw calibration of the width-one zero clock
(Omega Unification, Appendix G.8.1, height-dependent zero-clock preparations;
the bounds on F(a) and Delta_a also serve Section 15.5, signed redraw bias).

The clock puts mass 2/(Z(1+gamma^2)) on the pair +-gamma of zeta-zero ordinates,
Z = xi'(3/2)/xi(3/2), and F(t) is the mean of cos(t gamma).  The first 10000
positive ordinates are summed in Arb ball arithmetic; the mass that is not listed
is added to every cosine sum as a two-sided error.

Without an argument the ordinates are computed by Arb (about a minute).  With the
path of the table https://www-users.cse.umn.edu/~odlyzko/zeta_tables/zeros1 as the
argument, the table is read with radius 3e-9 per ordinate, as in the book.

Run from the repository root with python-flint 0.9.0:
    python3 experiments/omega-unification/written-proof-certificates/height-dependent-clock.py [zeros1]
"""
import hashlib
import sys
from pathlib import Path

from flint import acb, arb, arb_series, ctx

COUNT = 10000
DIGEST = "3436c916a7878261ac183fd7b9448c9a4736b8bbccf1356874a6ce1788541632"
CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


def table_ordinates(path):
    data = Path(path).read_bytes()
    check("the table has the recorded SHA-256 digest", hashlib.sha256(data).hexdigest() == DIGEST)
    return [arb(row.strip().decode(), "0.000000003") for row in data.splitlines()[:COUNT]]


def computed_ordinates():
    zeros = acb.zeta_zeros(1, COUNT)
    check("Arb places the first 10000 zeros on the critical line",
          all(z.real == arb(1) / 2 for z in zeros))
    return [z.imag for z in zeros]


def total_mass():
    """Z = xi'/xi(3/2) with xi(s) = s(s-1) pi^(-s/2) Gamma(s/2) zeta(s)/2."""
    s = arb(3) / 2
    zeta = arb_series([s, 1], 2).zeta()
    return 1 / s + 1 / (s - 1) - arb.pi().log() / 2 + (s / 2).digamma() / 2 + zeta[1] / zeta[0]


def main(arguments):
    ctx.prec = 128
    heights = table_ordinates(arguments[0]) if arguments else computed_ordinates()
    check("10000 increasing positive ordinates",
          len(heights) == COUNT and heights[0] > 0
          and all(a < b for a, b in zip(heights, heights[1:])))
    mass = total_mass()
    weights = [2 / ((1 + g * g) * mass) for g in heights]
    listed = sum(weights, arb(0))
    omitted = 1 - listed
    check("listed mass > 0.99416", listed > arb("0.99416"))
    check("0 < omitted mass < 0.00584", 0 < omitted and omitted < arb("0.00584"))
    error = arb(0, omitted.upper())

    def clock(t):
        return sum((w * (g * t).cos() for g, w in zip(heights, weights)), arb(0)) + error

    a = arb(2).log() / 3
    first, second = clock(a), clock(2 * a)
    delta = 1 + second - 2 * first * first
    for name, value in (("F(a)", first), ("F(2a)", second), ("Delta_a", delta)):
        print(f"     {float(value.lower()):.6f} < {name} < {float(value.upper()):.6f}")
    check("|F(a)| < 0.144", abs(first) < arb("0.144"))
    check("Delta_a = 1 + F(2a) - 2 F(a)^2 > 1.0940 at a = log(2)/3", delta > arb("1.0940"))
    check("4/(10 gamma_1)^2 < 0.000201", 4 / (10 * heights[0]) ** 2 < arb("0.000201"))

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        return 1
    print(f"PASS {CHECKS} checks")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
