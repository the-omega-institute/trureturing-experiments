"""Exact Haar moments for a triangle of unit spinors and its three-click parity."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod


def sphere_monomial(powers):
    if any(k % 2 for k in powers):
        return Fraction(0)
    dimension = len(powers)
    degree = sum(powers)
    numerator = prod(prod(range(1, k, 2)) for k in powers)
    return Fraction(numerator, prod(range(dimension, dimension + degree, 2)))


@cache
def gram_moment(dimension, r, s, t):
    # Fix the first vector at e_1. The other two vectors remain independent Haar.
    value = Fraction(0)
    for indices in product(range(dimension), repeat=s):
        counts = Counter(indices)
        x = tuple(counts[i] + r * (i == 0) for i in range(dimension))
        y = tuple(counts[i] + t * (i == 0) for i in range(dimension))
        value += sphere_monomial(x) * sphere_monomial(y)
    return value


def moments(d):
    f = {(1, 1, 1): Fraction(1), (2, 0, 0): Fraction(-1, d),
         (0, 2, 0): Fraction(-1, d), (0, 0, 2): Fraction(-1, d),
         (0, 0, 0): Fraction(2, d**2)}
    mean = sum(k * gram_moment(d, *a) for a, k in f.items())
    second = sum(k * l * gram_moment(d, *(x + y for x, y in zip(a, b, strict=True)))
                 for a, k in f.items() for b, l in f.items())
    cross = sum(k * gram_moment(d, *(x + 1 for x in a)) for a, k in f.items())
    if d == 4:
        adjacent = sum(k * gram_moment(d, r + 2, s + 2, t) for (r, s, t), k in f.items())
        assert gram_moment(d, 2, 2, 0) == Fraction(1, 16)
        assert adjacent == Fraction(1, 384)
    assert mean == 0 and cross == second
    assert second == Fraction((d - 1) * (d - 2) * (d + 4), d**4 * (d + 2)**2)
    return gram_moment(d, 1, 1, 1), second


if __name__ == "__main__":
    for dimension in range(2, 6):
        print("dimension, uniform triangle moment and centered second moment",
              dimension, *moments(dimension))
    moment, variance = moments(4)
    assert (moment, variance) == (Fraction(1, 16), Fraction(1, 192))
    outcomes = [(1 + moment + t * variance) / 2
                for t in (Fraction(-8, 3), Fraction(16, 3))]
    assert outcomes == [Fraction(151, 288), Fraction(157, 288)]
    print("positive parity probabilities", *outcomes, "gap", outcomes[1] - outcomes[0])
