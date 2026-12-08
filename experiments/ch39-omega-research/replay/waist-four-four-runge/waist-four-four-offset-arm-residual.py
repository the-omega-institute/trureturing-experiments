#!/usr/bin/env python3
"""Check the separate-arm offset certificates and the local norm comparison."""

from argparse import ArgumentParser
from ast import literal_eval
from collections import Counter
from itertools import product
from math import gcd, lcm
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
PREFIX = "waist-four-four-offset-"
ROW = re.compile(r"^(\d+) .* crossing contact (\d+) infinite contacts \(0, 0\)$")
SUPPORTS = re.compile(
    r"retained factors (\[.*?\]) (\[.*?\]) disjoint residual supports at least (\d+)$"
)
MIXED_JET = re.compile(
    r"mixed Gaussian multiplicity (\d+) individual ruling contacts \((\d+), (\d+)\) jet powers "
)


def read_results(name, pattern, census):
    results = {}
    row = None
    for line in (ROOT / (PREFIX + name + ".log")).read_text().splitlines():
        if match := ROW.fullmatch(line):
            assert row is None, (name, row)
            row = int(match[1])
            assert 1 <= row <= len(census) and row not in results, (name, row)
            assert line == census[row - 1]
        else:
            match = pattern.search(line)
            assert match is not None and row is not None and row not in results, line
            results[row] = match.groups()
            row = None
    assert row is None, (name, row)
    return results


def verify_rows(mixed):
    census = (ROOT / (PREFIX + "exceptional-fibres-full.log")).read_text().splitlines()
    degrees = (ROOT / (PREFIX + "degree-exact.log")).read_text().splitlines()
    assert len(census) == len(degrees) == 32
    supports = read_results("exceptional-fibres-irreducible", SUPPORTS, census)
    assert supports.keys() == set(range(1, 33))

    counts = Counter()
    bases = {}
    for row, (ruling, degree_row) in enumerate(zip(census, degrees), 1):
        match = ROW.fullmatch(ruling)
        assert match is not None and int(match[1]) == row
        signature, _, _ = ruling.partition(" base contacts (0, 0) ")
        assert degree_row.startswith(signature + " ")
        width, base = map(int, degree_row.rsplit(" ", 5)[1:3])
        assert int(match[2]) == 48 - 2 * base > 0
        bases[row] = base
        first, second, total = supports[row]
        # The replay takes s=i first, so its first list belongs to s.
        s_supports, t_supports = len(literal_eval(first)), len(literal_eval(second))
        assert int(total) == 1 + t_supports + s_supports
        # Each pure contact is at least M, hence M <= 24-base.
        counts[2 * width - 52, t_supports, s_supports] += 1
    assert sum(count for (_, kt, ks), count in counts.items() if kt == ks == 8) == 24
    assert sum(count for (_, kt, ks), count in counts.items() if kt == ks == 9) == 8
    print("32 exact rows (minimum pole degree, t supports, s supports):", sorted(counts.items()))

    if mixed:
        samples = read_results("mixed-gaussian-exact-samples", MIXED_JET, census)
        remaining = read_results("mixed-gaussian-exact-remaining", MIXED_JET, census)
        assert not samples.keys() & remaining.keys()
        jets = {**samples, **remaining}
        assert jets.keys() == bases.keys()
        for row, (multiplicity, first, second) in jets.items():
            assert int(multiplicity) == 24 - bases[row] == int(first) == int(second)
        print("32 exact mixed Gaussian jets attain the stated pole degrees")


def verify_valuations():
    powers = [5**exponent for exponent in range(25)]
    checks = 0
    for x, y, w in product(range(13), repeat=3):
        u = min(x, y)
        m_t, m_s, n_tau, common = (powers[exponent] for exponent in (x, y, w, u))
        r_t = m_t // lcm(common, gcd(m_t, n_tau))
        r_s = m_s // lcm(common, gcd(m_s, n_tau))
        arm_product = r_t * r_s
        assert gcd(r_t, r_s) == 1
        assert arm_product == powers[max(0, abs(x - y) - max(0, w - u))]
        for k in range(u + 1):
            m_c = m_t * m_s // powers[2 * (u - k)]
            r = m_c // lcm(powers[2 * k], gcd(m_c, n_tau))
            assert r == powers[max(0, abs(x - y) - max(0, w - 2 * k))]
            overlap = gcd(r, arm_product)
            exceptional_factor = gcd(common, n_tau)
            assert exceptional_factor % (r // overlap) == 0
            assert exceptional_factor % (arm_product // overlap) == 0
            checks += 1
    print(checks, "integer prime-valuation cases passed")


def verify_orientations():
    controls = [(a, b) for a in range(-12, 13) for b in range(13) if gcd(a, b) == 1]
    for (a, b), (x, y) in product(controls, repeat=2):
        common = gcd(a*a + b*b, x*x + y*y)
        minus = gcd(x*b - a*y, b*y + a*x)
        plus = gcd(x*b + a*y, b*y - a*x)
        parity = gcd(2, common)
        assert minus * plus == parity * common
        assert gcd(minus, plus) == parity
    print(len(controls)**2, "signed primitive control pairs passed")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mixed", action="store_true", help="also check the exact mixed jets")
    args = parser.parse_args()
    verify_valuations()
    verify_orientations()
    verify_rows(args.mixed)
