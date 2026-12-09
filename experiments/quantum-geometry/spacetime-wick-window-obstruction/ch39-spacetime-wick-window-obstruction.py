#!/usr/bin/env python3
"""Verify the two-quadratic covariance gap and the axial growth."""

from fractions import Fraction


def determinant(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def polarized_determinant(first, second):
    return (first[0][0] * second[1][1] + first[1][1] * second[0][0]
            - 2 * first[0][1] * second[0][1])


def test_sharp_minimum():
    first = ((Fraction(1), 0), (0, Fraction(1)))
    second = ((Fraction(4), 0), (0, Fraction(1, 4)))
    g1 = determinant(first)
    g2 = determinant(second)
    d = polarized_determinant(first, second)
    assert g1 == g2 == 1 and d == Fraction(17, 4)
    a = g1 + second[0][0]**2
    b = g1 + second[1][1]**2
    x, y, z = Fraction(1, 2), Fraction(2), Fraction(0)
    centered_cost = (a * x**2 + b * y**2 + 2 * (g1 + g2) * z**2) / 2 - g1 - g2
    assert x * y - z**2 == 1
    assert centered_cost == Fraction(9, 4) == d - g1 - g2
    for x, y, z in ((1, 1, 0), (2, 1, 1), (3, 1, 0)):
        assert x * y - z**2 >= 1
        assert (a * x**2 + b * y**2 + 2 * (g1 + g2) * z**2) / 2 - g1 - g2 > centered_cost
    print("The exact centered pure covariance attains the sharp invariant bound.")


def window_matrix(times):
    average = sum(times) / len(times)
    second = sum(value**2 for value in times) / len(times)
    return ((1, average), (average, 1 + second))


def test_windows_and_growth():
    first = window_matrix((Fraction(1, 5), Fraction(2, 5)))
    second = window_matrix((Fraction(3, 5), Fraction(4, 5)))
    g1, g2 = determinant(first), determinant(second)
    d = polarized_determinant(first, second)
    assert g1 == g2 > 0 and d - g1 - g2 == Fraction(4, 25)
    for cutoff in (8, 32, 128):
        scaled = Fraction(sum(n**12 for n in range(1, cutoff + 1)), cutoff**13)
        assert abs(scaled - Fraction(1, 13)) < Fraction(1, cutoff)
    print("Separated positive clock fixtures give a nonzero bound and N^13 axial growth.")


if __name__ == "__main__":
    test_sharp_minimum()
    test_windows_and_growth()
