#!/usr/bin/env python3
"""Bound the two base multiplicities of the directed first-control offset."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path
from runpy import run_path
import sys

from flint import nmod_mpoly_ctx


def control_image(reset, phase, degree, prime):
    ring = nmod_mpoly_ctx.get(("t", "s", "tau"), prime, "lex")
    f, h = [ring.from_dict({powers: coefficient % prime for powers, coefficient in terms.items()})
            for _, terms in (reset, phase)]
    if f.degrees() != reset[0] or h.degrees() != phase[0]:
        return None
    resultant = f.resultant(h, "tau")
    if not resultant:
        return None
    images = [factor for factor, _ in resultant.factor()[1]
              if factor.degrees() == (degree, degree, 0)]
    assert len(images) <= 1
    return images[0] if images else None


def gaussian_multiplicity(polynomial, prime=None):
    terms = [(a, b, int(coefficient) if prime else coefficient)
             for (a, b, tau), coefficient in polynomial.to_dict().items() if tau == 0]
    for order in range(sum(polynomial.degrees()[:2]) + 1):
        for i in range(order + 1):
            j = order - i
            parts = [0, 0]
            for a, b, coefficient in terms:
                if a < i or b < j:
                    continue
                power = (a + b - order) % 4
                sign = -1 if power >= 2 else 1
                parts[power % 2] += sign * coefficient * comb(a, i) * comb(b, j)
            re, im = (value % prime for value in parts) if prime else parts
            if re or im:
                return order, (i, j), (re, im)
    raise AssertionError("nonzero projected polynomial has no nonzero Gaussian jet")


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    geometry = run_path(str(root / "waist-four-four-equal-first-elimination.py"))
    finiteness = run_path(str(root / "waist-four-four-global-finiteness.py"))
    integral = run_path(str(root / "waist-four-four-offset-residues.py"))["integral_data"]
    distribution = Counter()
    prime = 59
    exact_rows = set(map(int, sys.argv[1:]))
    assert all(1 <= row <= 32 for row in exact_rows)
    row = 0
    for order, mounting in product((Fraction(3, 14), Fraction(1, 3)), (-1, 1)):
        for ring, reset, signs, index, phase, _ in finiteness["phase_systems"](geometry, order, mounting):
            row += 1
            if exact_rows and row not in exact_rows:
                continue
            smaller = ((signs[2:] == (1, 1, -1) and index == 1)
                       or (signs[2:] == (-1, 1, 1) and index == int(mounting < 0)))
            degree = 50 if smaller else 52
            if exact_rows:
                resultant = reset.resultant(phase, "tau")
                projection, = (factor for factor, _ in finiteness["factor_checked"](resultant, ring)
                               if factor.degrees() == (degree, degree, 0))
                multiplicity, derivative, _ = gaussian_multiplicity(projection)
                print(row, order, mounting, signs, index, degree, multiplicity,
                      derivative, 2 * (degree - multiplicity), flush=True)
                continue
            f, h = integral(reset), integral(phase)
            projection = control_image(f, h, degree, prime)
            assert projection is not None, (order, mounting, signs, index, degree)
            multiplicity, derivative, witness = gaussian_multiplicity(projection, prime)
            bound = 2 * (degree - multiplicity)
            distribution[degree, multiplicity, bound] += 1
            print(order, mounting, signs, index, prime, degree, multiplicity,
                  derivative, witness, bound, flush=True)
    if not exact_rows:
        assert distribution == {(50, 8, 84): 4, (50, 16, 68): 4, (52, 8, 88): 12, (52, 16, 72): 12}
        print(sorted(distribution.items()), flush=True)
