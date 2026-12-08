#!/usr/bin/env python3
"""Exact material Gram and fixed-harmonic lattice checks."""

from fractions import Fraction
from itertools import product


def center(values):
    mean = sum(values) / len(values)
    return tuple(value - mean for value in values)


def average_product(left, right):
    return sum(a * b for a, b in zip(left, right)) / len(left)


def check_mixed_gram():
    roots = (Fraction(1), Fraction(3, 2), Fraction(2))
    theta = center(roots)
    chi = center(tuple(-1 / root for root in roots))
    determinant = average_product(theta, theta) * average_product(chi, chi)
    determinant -= average_product(theta, chi) ** 2
    assert determinant == Fraction(1, 3888)

    inverse_squares = (Fraction(0), Fraction(1, 8), Fraction(1, 2), Fraction(1))
    for epsilon, other_epsilon in product(inverse_squares, repeat=2):
        left = tuple(x + epsilon * y for x, y in zip(theta, chi))
        right = tuple(x + other_epsilon * y for x, y in zip(theta, chi))
        cross = average_product(left, right)
        assert cross > 0
        mixed_determinant = average_product(left, left) * average_product(right, right) - cross**2
        assert mixed_determinant == determinant * (epsilon - other_epsilon) ** 2


def check_lattice_edges():
    # Both endpoints are within radius 3L. Their sum is (1,0,0).
    for length in (2, 4, 8, 16, 32):
        edges = set()
        sum_of_weights = Fraction(0)
        for n, q, z in product(range(length, 2 * length), range(length), range(length)):
            first, second = (n, q, z), (1 - n, -q, -z)
            square, other_square = (sum(value**2 for value in k) for k in (first, second))
            assert max(square, other_square) < (3 * length) ** 2
            edge = (second, first)
            assert edge not in edges
            edges.add(edge)
            horizontal_square = n**2 + q**2
            other_horizontal_square = (1 - n) ** 2 + q**2
            weight = Fraction(
                horizontal_square * other_horizontal_square * (2 * n - 1) ** 4,
                square**2 * other_square**2,
            )
            assert Fraction(1, 4 * 6**4) <= weight <= 25
            sum_of_weights += weight
        assert len(edges) == length**3
        assert len({mode for edge in edges for mode in edge}) == 2 * len(edges)
        assert sum_of_weights >= Fraction(length**3, 4 * 6**4)


if __name__ == '__main__':
    check_mixed_gram()
    check_lattice_edges()
    print('exact mixed Gram determinant and L^3 distinct strain edges verified')
