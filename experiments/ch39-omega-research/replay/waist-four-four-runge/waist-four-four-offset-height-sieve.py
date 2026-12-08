#!/usr/bin/env python3
"""Sieve bounded first offsets with the exact offset projection, then eliminate."""

from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path
import sys

from flint import nmod_poly


def possible_residue(coefficients, base, degree, residue, prime, fibre):
    polynomial = fibre(coefficients, prime, residue, base)
    return polynomial.degree() < degree or bool(polynomial.roots())


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    offset = run_path(str(root / "waist-four-four-offset-residues.py"))
    degrees = run_path(str(root / "waist-four-four-offset-degree-bound.py"))
    monodromy = run_path(str(root / "waist-four-four-offset-monodromy.py"))
    exact = run_path(str(root / "waist-four-four-fixed-first-offset.py"))
    geometry, finiteness = exact["GEOMETRY"], exact["FINITENESS"]
    height = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    assert 5 <= height < 59
    candidates = {Fraction(a, b) for b in range(5, height + 1) for a in range(1-b, b)
                  if gcd(a, b) == 1}
    candidates |= {-1 / value for value in candidates}
    print("chart offsets", len(candidates), "new height", height, flush=True)
    census = [tuple(map(int, row.rsplit(" ", 5)[1:3]))
              for row in (root / "waist-four-four-offset-degree-exact.log").read_text().splitlines()]
    assert len(census) == 32
    checked, exact_count, root_count = 0, 0, 0
    survivors = []
    primes = (59, 67, 71, 79, 83, 103, 107, 127, 131, 139, 151, 163)
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for _, reset, signs, index, phase, excluded in finiteness["phase_systems"](geometry, order, mounting):
            d, m = census[checked]
            f, h = [offset["integral_data"](equation) for equation in (reset, phase)]
            remaining = set(candidates)
            progression = []
            for prime in primes:
                projection = degrees["control_image"](f, h, d, prime)
                if projection is None:
                    continue
                coefficients = monodromy["control_coefficients"](projection, d, prime)
                base = nmod_poly([1, 0, 1], prime)**m
                classes = {value: value.numerator * pow(value.denominator, -1, prime) % prime
                           for value in remaining}
                allowed = {residue for residue in set(classes.values())
                           if possible_residue(coefficients, base, 2*(d-m), residue, prime,
                                               monodromy["offset_fibre"])}
                remaining = {value for value in remaining if classes[value] in allowed}
                progression.append((prime, len(remaining)))
                if not remaining:
                    break
            print(order, mounting, signs, index, progression, "exact", len(remaining), flush=True)
            for value in sorted(remaining):
                _, roots, matches = exact["control_slice"](reset, phase, value, excluded)
                exact_count += 1
                root_count += roots
                survivors.extend((order, mounting, signs, index, value, match) for match in matches)
            checked += 1
    assert checked == 32
    print("exact slices", exact_count, "rational first-control roots", root_count, flush=True)
    print("surviving triples", survivors, flush=True)
