#!/usr/bin/env python3
"""Rational certificate for the six-prime cube and its two clock preparations
(Omega Unification, Appendix D, Prime-power weights at critical spectral bandwidth).

With b_p = log(p)/sqrt(p) for p = 2, 3, 5, 7, 11, 13 the program encloses the 64
sums of +-b_p in rational intervals, orders them and bounds their least spacing.
It also encloses e_2, e_4, e_6 at every sign vector and the three coefficients of
the discrimination probability.  All arithmetic is exact (fractions.Fraction).

Run from the repository root with the Python standard library only:
    python3 experiments/omega-unification/written-proof-certificates/six-prime-clocks.py
"""
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, prod

PRIMES = (2, 3, 5, 7, 11, 13)
TERMS = 140
SCALE = 10**40
CHECKS = 0
FAILURES = 0


def check(name, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    if not ok:
        FAILURES += 1
    print(("ok   " if ok else "FAIL ") + name)


def log_bounds(p):
    """log p = 2 artanh(y), y = (p-1)/(p+1): partial sum and geometric tail."""
    y = F(p - 1, p + 1)
    low = 2 * sum(y ** (2 * k + 1) / (2 * k + 1) for k in range(TERMS))
    tail = 2 * y ** (2 * TERMS + 1) / ((2 * TERMS + 1) * (1 - y * y))
    return low, low + tail


def weight(p):
    low, high = log_bounds(p)
    root = isqrt(p * SCALE * SCALE)          # root/SCALE <= sqrt(p) < (root+1)/SCALE
    return low * SCALE / (root + 1), high * SCALE / root


def signed(bounds, sign):
    low, high = bounds
    return (low, high) if sign > 0 else (-high, -low)


def add(terms):
    terms = list(terms)
    return sum(t[0] for t in terms), sum(t[1] for t in terms)


def inside(bounds, low, high):
    return F(low) < bounds[0] <= bounds[1] < F(high)


def main():
    b = [weight(p) for p in PRIMES]

    # Addresses: which ratios of two subset products are prime powers.
    addresses = [prod(p for p, bit in zip(PRIMES, bits) if bit)
                 for bits in product((0, 1), repeat=6)]
    ratios, edges, powers = set(), 0, 0
    for i, m in enumerate(addresses):
        for n in addresses[:i]:
            ratio = F(max(m, n), min(m, n))
            ratios.add(ratio)
            edges += ratio in PRIMES
            if ratio.denominator == 1:
                support = [p for p in PRIMES if ratio.numerator % p == 0]
                powers += len(support) == 1
    check("192 pairs of addresses differ by one prime", edges == 192)
    check("no other pair has a prime-power ratio", powers == edges)
    check("the 2016 pairs have 364 distinct ratios", len(ratios) == 364)

    # The 64 limiting eigenvalues.
    signs = list(product((-1, 1), repeat=6))
    modes = sorted(add(signed(w, s) for w, s in zip(b, eps)) for eps in signs)
    gaps = [(q[0] - p[1], q[1] - p[0]) for p, q in zip(modes, modes[1:])]
    check("the 64 eigenvalue intervals are disjoint", all(g[0] > 0 for g in gaps))
    least = min(g[0] for g in gaps), min(g[1] for g in gaps)
    check("0.0064602246089990 < least spacing < 0.0064602246089991",
          inside(least, "0.0064602246089990", "0.0064602246089991"))

    # Elementary symmetric sums at the 64 sign vectors.
    def elementary(k, x):
        return add(signed((prod(b[i][0] for i in s), prod(b[i][1] for i in s)),
                          prod(x[i] for i in s)) for s in combinations(range(6), k))

    smallest, coefficient = None, {2: [], 4: [], 6: []}
    decided = True
    for x in signs:
        e2 = elementary(2, x)
        decided &= e2[0] > 0 or e2[1] < 0
        sign = 1 if e2[0] > 0 else -1
        size = signed(e2, sign)[0]
        smallest = size if smallest is None else min(smallest, size)
        for k in coefficient:
            coefficient[k].append(signed(elementary(k, x), sign))
    check("e_2 has a certain sign at all 64 records", decided)
    check("min |e_2| > 0.0674954", smallest > F("0.0674954"))
    expected = {2: ("0.3166583167852744", "0.3166583167852745"),
                4: ("-0.0529809744523630", "-0.0529809744523629"),
                6: ("-0.0052902754098362", "-0.0052902754098361")}
    for k, (low, high) in expected.items():
        total = add(coefficient[k])
        check(f"{low} < C_{k} < {high}", inside((total[0] / 256, total[1] / 256), low, high))

    if FAILURES:
        print(f"FAIL {FAILURES} of {CHECKS} checks")
        return 1
    print(f"PASS {CHECKS} checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
