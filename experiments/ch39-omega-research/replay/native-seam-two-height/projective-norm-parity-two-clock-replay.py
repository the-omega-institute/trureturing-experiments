"""Replay the native Hopf embedding and small bounded-height phase catalogues."""

from fractions import Fraction as F
from itertools import pairwise
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path


ROOT = Path(__file__).resolve().parent


def norm(p, q):
    return p * p + q * q


def distinct_classes(first, second):
    product = norm(*first) * norm(*second)
    return isqrt(product) ** 2 != product


def verify_hopf_embedding():
    native = run_path(str(ROOT / "seam-literal-turn-fibres.py"))
    multiply, conjugate = native["multiply"], native["conjugate"]
    identity, axis = native["UNIT"], native["AXIS"]
    half_unit = (1, 1, 1, 1)
    assert (half_unit, half_unit) in native["LETTERS"]
    assert multiply(multiply(half_unit, axis), conjugate(half_unit)) == (0, 0, 4, 0)

    def hopf(point):
        numerator = multiply(multiply(point, axis), conjugate(point))
        denominator = sum(coordinate**2 for coordinate in point)
        return tuple(F(value, denominator) for value in numerator)

    def lift(direction):
        return tuple(x - y for x, y in zip(identity, multiply(direction, axis)))

    reference_x = (0, F(3, 5), F(4, 5), 0)
    reference_y = (0, 0, F(4, 5), -F(3, 5))
    assert hopf(lift(reference_x)) == reference_x
    assert hopf(lift(reference_y)) == reference_y

    for p in range(-8, 9):
        for q in range(-8, 9):
            if gcd(p, q) != 1:
                continue
            after = multiply(multiply(half_unit, (q, p, 0, 0)), conjugate(half_unit))
            N = norm(p, q)
            X, Y = F(q*q - p*p, N), F(2*p*q, N)
            assert hopf(after) == (0, X, 0, -Y)
            for n, coordinate in ((reference_x, X), (reference_y, Y)):
                reading = (1 + sum(a*b for a, b in zip(n, hopf(after)))) / 2
                assert reading == (1 + F(3, 5)*coordinate) / 2
                assert F(1, 5) <= reading <= F(4, 5)


def verify_finite_bounds(B):
    wedge = sorted(((p, q) for q in range(1, B + 1) for p in range(q + 1)
                    if gcd(p, q) == 1), key=lambda pair: F(*pair))
    adjacent = list(pairwise(wedge))
    assert all(q*r - p*s == 1 for (p, q), (r, s) in adjacent)
    assert all(distinct_classes(left, right) for left, right in adjacent)
    expected_product = 2 if B == 1 else 10 if B == 2 else norm(B, B-1)*norm(B-1, B-2)
    # The squared Cayley chord of any two adjacent rays is 4/(N N').
    assert max(norm(*left)*norm(*right) for left, right in adjacent) == expected_product

    # Sorted finite log overlap gaps are ordered by the positive overlap ratios.
    all_slopes = wedge + [(q, p) for p, q in wedge if 0 < p < q]
    rays = sorted(all_slopes, key=lambda pair: F(*pair))
    ratios = [F(norm(r, s)*q*q, norm(p, q)*s*s) for (p, q), (r, s) in pairwise(rays)]
    expected_ratio = F(B*B+1, B*B) if B <= 3 else F(
        B*B*norm(1, B-1), (B-1)**2*norm(1, B))
    assert min(ratios) == expected_ratio
    for left, right in adjacent:
        p, q = left
        r, s = right
        if F(norm(r, s)*q*q, norm(p, q)*s*s) == expected_ratio:
            assert distinct_classes(left, right)


if __name__ == "__main__":
    verify_hopf_embedding()
    for bound in range(1, 51):
        verify_finite_bounds(bound)
    print("Native bilateral conjugation and both rational reference lifts verified exactly.")
    print("Both minimum-gap formulas checked exactly for every integer height bound 1 through 50.")
