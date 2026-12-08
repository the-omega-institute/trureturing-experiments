#!/usr/bin/env python3
"""Exact spectral and coordinate cutoff controls for positive quadratic forms."""

from fractions import Fraction


J = ((0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0))
GROUND = tuple(tuple(Fraction(int(i == j), 2) for j in range(4)) for i in range(4))


def diagonal(*weights):
    return tuple(tuple(weight if i == j else 0 for j in range(4))
                 for i, weight in enumerate(weights))


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    columns = transpose(right)
    return tuple(tuple(sum(a * b for a, b in zip(row, column)) for column in columns)
                 for row in left)


def congruence(matrix, transform):
    return multiply(transpose(transform), multiply(matrix, transform))


def vacuum_variance(matrix, covariance):
    weighted = multiply(matrix, covariance)
    symplectic = multiply(matrix, J)
    classical_terms = sum(weighted[i][j] * weighted[j][i] for i in range(4) for j in range(4))
    ordering_terms = sum(symplectic[i][j] * symplectic[j][i] for i in range(4) for j in range(4))
    return 2 * classical_terms + Fraction(ordering_terms, 2)


def check_maps(normal, transform, inverse):
    assert multiply(transform, inverse) == diagonal(1, 1, 1, 1)
    assert congruence(J, transform) == J
    physical = congruence(normal, inverse)
    assert congruence(physical, transform) == normal
    assert multiply(J, multiply(physical, transform)) == multiply(transform, multiply(J, normal))
    covariance = congruence(GROUND, transpose(transform))
    assert vacuum_variance(physical, covariance) == 0
    return physical, covariance


def check_spectral_cutoff(shear, low, high):
    transform = ((1, 0, 0, shear), (0, 1, shear, 0), (0, 0, 1, 0), (0, 0, 0, 1))
    inverse = ((1, 0, 0, -shear), (0, 1, -shear, 0), (0, 0, 1, 0), (0, 0, 0, 1))
    physical, covariance = check_maps(diagonal(low, high, low, high), transform, inverse)
    spectral_cutoff = congruence(diagonal(low, 0, low, 0), inverse)
    physical_cutoff = congruence(physical, diagonal(1, 0, 1, 0))
    assert vacuum_variance(spectral_cutoff, covariance) == 0
    assert vacuum_variance(physical_cutoff, covariance) > 0


def check_split_squeezed_pair(frequency):
    u, v = Fraction(5, 4), Fraction(3, 4)
    transform = ((u, v, 0, 0), (v, u, 0, 0), (0, 0, u, -v), (0, 0, -v, u))
    inverse = ((u, -v, 0, 0), (-v, u, 0, 0), (0, 0, u, v), (0, 0, v, u))
    physical, covariance = check_maps(diagonal(frequency, frequency, frequency, frequency), transform, inverse)
    split_cutoff = congruence(physical, diagonal(1, 0, 1, 0))
    coefficient = 2 * frequency * (u**2 + v**2) * u * v
    assert vacuum_variance(split_cutoff, covariance) == coefficient**2


if __name__ == '__main__':
    for number in (1, 2, 3, 4):
        check_spectral_cutoff(Fraction(number, number + 1), number, number + 3)
        check_split_squeezed_pair(number**4)
    print('symplectic spectral controls and growing split-cutoff variance verified')
