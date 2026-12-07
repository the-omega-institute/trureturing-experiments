#!/usr/bin/env python3
"""Exact Fourier-symbol and support checks for the three-dimensional density."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def test_fourier_symbols():
    inverse_metric = (Fraction(3, 2), Fraction(3, 2), Fraction(2, 5))
    time_derivative = (Fraction(-7, 3), Fraction(-7, 3), Fraction(1, 4))
    density = Fraction(4, 3)
    for covector in product(range(-2, 3), repeat=3):
        x, y, z = covector
        label_direction = (-y, x, 0)
        time_gauge = sum(direction * rate * k for direction, rate, k
                         in zip(label_direction, time_derivative, covector))
        assert time_gauge == 0

        bracket = Fraction(0)
        for i, j in product(range(3), repeat=2):
            induced_strain = -(inverse_metric[i] * covector[i] * label_direction[j]
                               + inverse_metric[j] * covector[j] * label_direction[i]) / density
            bracket += label_direction[i] * covector[j] * induced_strain

        expected = (x**2 + y**2) * sum(metric * k**2 for metric, k
                                       in zip(inverse_metric, (x, y, z))) / density
        squared_factor = sum(inverse_metric[j] * (covector[i] * covector[j])**2 / density
                             for i, j in product(range(2), range(3)))
        assert bracket == -expected and squared_factor == expected
        assert (expected > 0) == (x != 0 or y != 0)
    print("All 125 lattice covectors check the time-gauge cancellation, bracket and factorization.")


def derivative(field, axis, size):
    result = defaultdict(int)
    for point, value in field.items():
        for offset, sign in ((-1, 1), (1, -1)):
            shifted = list(point)
            shifted[axis] = (shifted[axis] + offset) % size
            result[tuple(shifted)] += sign * value
    return {point: value for point, value in result.items() if value}


def differential_column(point, size):
    result = {}
    for i, j in product(range(2), range(3)):
        component = derivative(derivative({point: 1}, j, size), i, size)
        for position, value in component.items():
            result[(i, j, position)] = value
    return result


def test_support_product():
    first = differential_column((2, 2, 2), 12)
    second = differential_column((8, 8, 8), 12)
    assert sum(value**2 for value in first.values()) > 0
    assert sum(value**2 for value in second.values()) > 0
    assert sum(value * second.get(point, 0) for point, value in first.items()) == 0
    # The local operators for point weights are the outer products of these columns.
    assert first.keys().isdisjoint(second)
    print("Nonzero six-component flux columns on the periodic grid have zero cross product.")


if __name__ == "__main__":
    test_fourier_symbols()
    test_support_product()
