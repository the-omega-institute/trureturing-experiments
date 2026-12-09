#!/usr/bin/env python3
"""Replay volume-clock normalization and the vector bracket on the torus."""

from fractions import Fraction
from itertools import product


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def cross(first, second):
    return tuple(first[i] * second[j] - first[j] * second[i]
                 for i, j in ((1, 2), (2, 0), (0, 1)))


def test_volume_clock():
    inverse_metric = (Fraction(2, 3), Fraction(3, 2), Fraction(5, 4))
    metric_rate = (Fraction(-4, 7), Fraction(-5, 3), Fraction(-9, 8))
    expansion = -sum(rate / entry for rate, entry in zip(metric_rate, inverse_metric)) / 2
    assert expansion > 0 and len(set(metric_rate)) == 3

    time_shift = Fraction(7, 11)
    gauge_strain = tuple(rate * time_shift for rate in metric_rate)
    trace = sum(value / entry for value, entry in zip(gauge_strain, inverse_metric))
    corrected = tuple(value + rate * trace / (2 * expansion)
                      for value, rate in zip(gauge_strain, metric_rate))
    assert trace == -2 * expansion * time_shift and corrected == (0, 0, 0)
    return inverse_metric


def charge_action(covector, vector, inverse_metric, density):
    curl_vector = cross(covector, vector)
    metric_covector = tuple(entry * k for entry, k in zip(inverse_metric, covector))
    strain = tuple(
        tuple((metric_covector[j] * curl_vector[i]
               + metric_covector[i] * curl_vector[j]) / density for j in range(3))
        for i in range(3)
    )
    assert sum(strain[i][i] / inverse_metric[i] for i in range(3)) == 0
    divergence = tuple(dot(row, covector) for row in strain)
    return cross(covector, divergence)


def test_bracket_and_factor(inverse_metric):
    density = Fraction(4, 3)
    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    for k in product(range(-2, 3), repeat=3):
        norm = dot(k, k)
        metric_norm = sum(entry * component**2 for entry, component in zip(inverse_metric, k))
        weight = metric_norm / density
        columns = []
        for j, vector in enumerate(basis):
            column = tuple(-weight * (norm * int(i == j) - k[i] * k[j]) for i in range(3))
            assert charge_action(k, vector, inverse_metric, density) == column
            columns.append(column)
            for i, test in enumerate(basis):
                factor_product = sum(entry * component**2 * dot(cross(k, vector), cross(k, test))
                                     for entry, component in zip(inverse_metric, k)) / density
                assert factor_product == -column[i]

        assert all(dot(column, k) == 0 for column in columns)
        trace = -sum(columns[i][i] for i in range(3))
        assert trace == 2 * weight * norm
        if norm:
            assert any(cross(first, second) != (0, 0, 0)
                       for first, second in product(columns, repeat=2))
        else:
            assert columns == [(0, 0, 0)] * 3
    print("Gauge cancellation and the rank-two bracket/factorization passed on 125 lattice vectors.")


if __name__ == "__main__":
    test_bracket_and_factor(test_volume_clock())
