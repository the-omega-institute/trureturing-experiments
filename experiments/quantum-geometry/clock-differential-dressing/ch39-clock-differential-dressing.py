#!/usr/bin/env python3
"""Replay the differential clock correction and support products with rationals."""

from fractions import Fraction


def check_transport():
    density = Fraction(3, 2)
    windows = [(Fraction(0), Fraction(0)), (Fraction(2, 3), Fraction(7, 5)),
               (Fraction(-3, 4), Fraction(-2, 7))]
    for mode in (1, 2, 5, 16):
        laplacian = mode**2
        reference_strain = Fraction(4, 7)
        vorticity = Fraction(-5, 8)
        original_bracket = -Fraction(laplacian) / density
        for flow, shift in windows:
            strain = reference_strain - density * (flow + shift / laplacian) * vorticity
            transported = laplacian * strain + density * (flow * laplacian + shift) * vorticity
            assert transported == laplacian * reference_strain
            assert laplacian * original_bracket == -Fraction(mode**4) / density

    # The calibrated constant term can cancel the undifferentiated bracket shear.
    # The remaining n^(-2) coefficient varies between distinct nonzero modes.
    first, second = 1, 2
    shift = windows[1][1]
    assert density * shift / first**2 != density * shift / second**2
    print("All calibrated windows transport to the same differentiated strain.")


def multiply(first, second):
    columns = tuple(zip(*second))
    return [[sum(a * b for a, b in zip(row, column)) for column in columns]
            for row in first]


def weighted_differential(laplacian, weight):
    weighted = [[factor * value for value in row] for factor, row in zip(weight, laplacian)]
    return multiply(laplacian, weighted)


def check_support_products():
    size = 12
    laplacian = [[0] * size for _ in range(size)]
    for index, row in enumerate(laplacian):
        row[index] = 2
        row[(index - 1) % size] = row[(index + 1) % size] = -1
    first = weighted_differential(laplacian, [1, 2] + [0] * 10)
    second = weighted_differential(laplacian, [0] * 6 + [3, 4] + [0] * 4)
    zero = [[0] * size for _ in range(size)]
    assert first != zero and second != zero
    assert multiply(first, second) == multiply(second, first) == zero
    assert all(sum(row) == 0 for row in first + second)
    print("Fourth-order positive lattice matrices have zero cross products and a common constant kernel.")


if __name__ == "__main__":
    check_transport()
    check_support_products()
