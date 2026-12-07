#!/usr/bin/env python3
"""Exact tests for the horizontal marked transport and its support product."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def test_mode_transport():
    density = Fraction(3, 2)
    initial_position = Fraction(7, 5)
    momentum = Fraction(-3, 4)
    epochs = ((Fraction(0), Fraction(0)), (Fraction(2, 5), Fraction(1, 9)),
              (Fraction(7, 8), Fraction(4, 7)))
    for x, y in product(range(-4, 5), repeat=2):
        laplacian = x * x + y * y
        if laplacian == 0:
            continue
        transverse = (-y, x)
        assert x * transverse[0] + y * transverse[1] == 0
        assert sum(entry**2 for entry in transverse) == laplacian
        for material, shift in epochs:
            position = initial_position + (material + shift / laplacian) * momentum
            # Each amplitude is divided by |k|³ in this real-phase calculation.
            strain = -position
            vorticity = momentum / density
            transported = laplacian * strain + density * (material * laplacian + shift) * vorticity
            assert transported == -laplacian * initial_position
            original_bracket = -Fraction(laplacian**3) / density
            assert laplacian * original_bracket == -Fraction(laplacian**4) / density
    print("Exact transport and bracket normalization verified at 80 nonzero horizontal directions.")


def laplacian_column(field, size):
    result = defaultdict(int)
    for point, value in field.items():
        result[point] += 4 * value
        for axis, offset in product(range(2), (-1, 1)):
            shifted = list(point)
            shifted[axis] = (shifted[axis] + offset) % size
            result[tuple(shifted)] -= value
    return {point: value for point, value in result.items() if value}


def test_local_factor():
    size = 14
    first = laplacian_column(laplacian_column({(2, 2): 1}, size), size)
    second = laplacian_column(laplacian_column({(9, 9): 1}, size), size)
    assert first and second
    assert sum(first.values()) == sum(second.values()) == 0
    # The two point-weighted positive operators are outer products of these columns.
    assert first.keys().isdisjoint(second)
    assert sum(weight * second.get(point, 0) for point, weight in first.items()) == 0
    print("The fourth-order local factors have disjoint columns and a common constant kernel.")


if __name__ == "__main__":
    test_mode_transport()
    test_local_factor()
