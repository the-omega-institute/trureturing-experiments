#!/usr/bin/env python3
"""Exact integer-charge and rational matrix controls for marked recoil."""

from fractions import Fraction
from itertools import product


ZERO = (0, 0, 0)
MOMENTA = ((0, 0, 0), (1, 0, 0), (-2, 1, 0), (1, 0, 0), (0, 0, 1))
MATRIX = (
    (2, Fraction(1, 3), 0, 0, 0),
    (Fraction(1, 3), 1, Fraction(2, 7), Fraction(1, 5), 0),
    (0, Fraction(2, 7), 3, 0, Fraction(1, 4)),
    (0, Fraction(1, 5), 0, 2, Fraction(5, 6)),
    (0, 0, Fraction(1, 4), Fraction(5, 6), 4),
)


def add(left, right):
    return tuple(a + b for a, b in zip(left, right))


def minus(value):
    return tuple(-entry for entry in value)


def total_charge(label):
    reference, field = label
    return add(reference, MOMENTA[field])


def physical_label(field):
    return minus(MOMENTA[field]), field


def compress(matrix, dressed):
    entries = {}
    for source, target in product(range(len(MOMENTA)), repeat=2):
        coefficient = matrix[target][source]
        reference, _ = physical_label(source)
        target_shift = add(MOMENTA[source], minus(MOMENTA[target])) if dressed else ZERO
        output = (add(reference, target_shift), target)
        entries[target, source] = coefficient if total_charge(output) == ZERO else 0
    return tuple(tuple(entries[target, source] for source in range(len(MOMENTA)))
                 for target in range(len(MOMENTA)))


def check_haar_projection():
    finite_reference_labels = tuple(product(range(-2, 3), repeat=3))
    expected = tuple(physical_label(field) for field in range(len(MOMENTA)))
    invariants = tuple((reference, field) for field in range(len(MOMENTA))
                       for reference in finite_reference_labels if total_charge((reference, field)) == ZERO)
    assert invariants == expected
    assert tuple(field for reference, field in invariants if reference == ZERO) == (0,)


def check_dressed_matrix():
    for source, target in product(range(len(MOMENTA)), repeat=2):
        reference = (1, -1, 2)
        momentum_transfer = add(MOMENTA[target], minus(MOMENTA[source]))
        output = (add(reference, minus(momentum_transfer)), target)
        assert total_charge(output) == total_charge((reference, source))
    assert compress(MATRIX, dressed=True) == MATRIX
    bare = compress(MATRIX, dressed=False)
    assert bare[1][0] == bare[2][1] == bare[4][3] == 0
    assert bare[1][3] == bare[3][1] == Fraction(1, 5)
    assert tuple(bare[i][i] for i in range(len(MOMENTA))) == (2, 1, 3, 2, 4)


if __name__ == '__main__':
    check_haar_projection()
    check_dressed_matrix()
    print('Haar projection, recoil charges, and the dressed physical matrix verified')
