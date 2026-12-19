#!/usr/bin/env python3
"""Check the crossed stress identity, Breit rank and null-frequency scaling."""

from fractions import Fraction
from itertools import combinations, product


SIGN = (-1, 1, 1, 1)


def inner(left, right):
    return sum(sign * a * b for sign, a, b in zip(SIGN, left, right))


def quadratic(matrix, vector):
    return sum(matrix[i][j] * vector[i] * vector[j] for i, j in product(range(4), repeat=2))


def stress_contraction(matrix, outgoing, incoming):
    crossed = [-component for component in incoming]
    total = [a + b for a, b in zip(outgoing, crossed)]
    momentum_sq = inner(total, total)
    trace = sum(SIGN[i] * matrix[i][i] for i in range(4))
    derivative = -sum(matrix[i][j] * outgoing[i] * crossed[j]
                      for i, j in product(range(4), repeat=2))
    return (derivative + trace * inner(outgoing, crossed) / 2
            + (quadratic(matrix, total) - trace * momentum_sq) / 6)


def rank(rows):
    rows = [list(row) for row in rows]
    pivot_row = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(pivot_row, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        for i in range(pivot_row + 1, len(rows)):
            scale = rows[i][col] / rows[pivot_row][col]
            rows[i] = [a - scale * b for a, b in zip(rows[i], rows[pivot_row])]
        pivot_row += 1
    return pivot_row


def breit_row(s, radius, cosine, sine):
    return (s**2 + radius**2 / 2, 2 * s * radius * cosine, 2 * s * radius * sine,
            radius**2 * (cosine**2 - sine**2), 2 * radius**2 * cosine * sine, Fraction(1))


def check_crossing():
    mass = Fraction(4)
    transverse = [[Fraction(7), Fraction(3), Fraction(-2)], [Fraction(3), Fraction(2), Fraction(5, 7)], [Fraction(-2), Fraction(5, 7), Fraction(5)]]
    metric = [row + [Fraction(index - 2, 3)] for index, row in enumerate(transverse)]
    metric.append([row[-1] for row in metric] + [Fraction(11, 3)])
    scalar = Fraction(13, 5)
    azimuths = [(Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)), (Fraction(-1), Fraction(0)), (Fraction(0), Fraction(-1)), (Fraction(3, 5), Fraction(4, 5))]
    first_ring = [breit_row(Fraction(5, 4), Fraction(3, 4), a, b) for a, b in azimuths]
    second_ring = breit_row(Fraction(5, 3), Fraction(4, 3), Fraction(1), Fraction(0))
    assert rank(first_ring) == 5
    assert rank([row[:-1] for row in first_ring]) == 5
    assert rank(first_ring + [second_ring]) == 6
    trace_free_components = (Fraction(7), Fraction(3), Fraction(-2), Fraction(-3, 2), Fraction(5, 7))
    amplitude_coefficients = tuple(mass**2 * value / 4 for value in trace_free_components) + (-scalar,)
    directions = [(Fraction(5, 4), Fraction(3, 4), a, b) for a, b in azimuths]
    directions.append((Fraction(5, 3), Fraction(4, 3), Fraction(1), Fraction(0)))
    for s, radius, cosine, sine in directions:
        outgoing = (mass * s / 2, mass * radius * cosine / 2, mass * radius * sine / 2, mass / 2)
        incoming = (*outgoing[:3], -mass / 2)
        assert inner(outgoing, outgoing) == inner(incoming, incoming) == 0
        row = breit_row(s, radius, cosine, sine)
        expected = sum(weight * value for weight, value in zip(row, amplitude_coefficients))
        assert stress_contraction(metric, outgoing, incoming) - scalar == expected
    print("Crossed stress agrees with the Breit harmonics at six rational samples.")
    print("One Breit radius has rank five. Adding another radius gives rank six.")


def check_bivector_boost():
    gamma, gamma_velocity = Fraction(5, 3), Fraction(4, 3)
    boost = ((gamma, 0, 0, gamma_velocity), (0, 1, 0, 0),
             (0, 0, 1, 0), (gamma_velocity, 0, 0, gamma))
    bivectors = list(combinations(range(4), 2))
    induced = [[boost[i][k] * boost[j][l] - boost[i][l] * boost[j][k]
                for k, l in bivectors] for i, j in bivectors]
    eigenvectors = (
        ((1, 0, 0, 0, -1, 0), gamma + gamma_velocity),
        ((0, 1, 0, 0, 0, -1), gamma + gamma_velocity),
        ((0, 0, 1, 0, 0, 0), Fraction(1)),
        ((0, 0, 0, 1, 0, 0), Fraction(1)),
        ((1, 0, 0, 0, 1, 0), gamma - gamma_velocity),
        ((0, 1, 0, 0, 0, 1), gamma - gamma_velocity),
    )
    assert rank([list(map(Fraction, vector)) for vector, _ in eigenvectors]) == 6
    for vector, eigenvalue in eigenvectors:
        assert [sum(a * b for a, b in zip(row, vector)) for row in induced] == [
            eigenvalue * value for value in vector
        ]
    print("The rational boost on bivectors has the six predicted eigenvalues.")


def check_null_scaling():
    for frequency in map(Fraction, (10, 100, 1000)):
        for shift, transverse_ratio in ((Fraction(1), Fraction(1)), (Fraction(-1), Fraction(9, 16))):
            temporal = frequency + shift
            invariant = frequency**2 - temporal**2
            metric_mode = 1 / frequency**2
            transverse_velocity_sq = abs(invariant) * transverse_ratio
            amplitude = transverse_velocity_sq * metric_mode / 4
            weyl_0101 = (temporal**2 / 2 + invariant / 4) * metric_mode
            assert abs(frequency * amplitude - transverse_ratio / 2) == transverse_ratio / (4 * frequency)
            assert abs(weyl_0101 - Fraction(1, 2)) <= 1 / frequency
            weight = abs(invariant) / (frequency**2 + temporal**2)
            assert 1 / (2 * frequency) <= weight <= 2 / frequency
            assert weight * weyl_0101 <= 5 * amplitude
    print("On both sides of a null translate, the readout scales as N^-1 while Weyl stays nonzero.")


if __name__ == "__main__":
    check_crossing()
    check_bivector_boost()
    check_null_scaling()
