#!/usr/bin/env python3
"""Check critical clock Fourier covariance and finite dilation overlaps."""

from fractions import Fraction
from math import expm1, log, sqrt


def fourier_covariance(first, second, cutoff):
    """Compute the normalized Hilbert–Schmidt inner product at cutoff N."""
    overlap = Fraction()
    for lag, (real, imaginary) in first.items():
        other_real, other_imaginary = second.get(lag, (0, 0))
        scalar = real * other_real + imaginary * other_imaginary
        weight = 0
        for n in range(-cutoff, cutoff + 1):
            m = n - lag
            if n and 0 < abs(m) <= cutoff:
                weight += n**2 * m**2
        overlap += scalar * weight
    return overlap / cutoff**5


def test_fourier_covariance():
    half = Fraction(1, 2)
    first = {0: (1, 0), 1: (half, 0), -1: (half, 0)}
    second = {0: (1, 0), 2: (0, -half), -2: (0, half)}
    tests = [(first, first, Fraction(3, 5)), (first, second, Fraction(2, 5)),
             (second, second, Fraction(3, 5))]
    for cutoff in (16, 64, 256):
        covariances = []
        for left, right, limit in tests:
            value = fourier_covariance(left, right, cutoff)
            assert abs(value - limit) < Fraction(5, cutoff)
            covariances.append(float(value))
        print(f"N={cutoff:3d}, normalized Fourier traces {covariances}")


def multiply(first, second):
    return tuple(tuple(sum(a * b for a, b in zip(row, col))
                       for col in zip(*second)) for row in first)


def determinant(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def rank_one_exponential(vector, scale):
    size = sum(value**2 for value in vector)
    factor = expm1(scale * size) / size
    return tuple(tuple(int(i == j) + factor * left * right
                       for j, right in enumerate(vector)) for i, left in enumerate(vector))


def block_log_overlap(vectors, coefficients, blocks, order):
    matrix = ((1.0, 0.0), (0.0, 1.0))
    for index in order:
        elementary = rank_one_exponential(vectors[index], 2 * coefficients[index] / sqrt(blocks))
        matrix = multiply(matrix, elementary)
    gram = multiply(tuple(zip(*matrix)), matrix)
    shifted = tuple(tuple(value + int(i == j) for j, value in enumerate(row))
                    for i, row in enumerate(gram))
    return blocks * (log(determinant(matrix)) / 2 + log(2) - log(determinant(shifted)) / 2)


def test_dilation_products():
    vectors = ((1, 0), (1, 1), (0, 1))
    coefficients = (0.2, -0.3, 0.4)
    combined = tuple(tuple(sum(c * vector[i] * vector[j]
                              for c, vector in zip(coefficients, vectors))
                           for j in range(2)) for i in range(2))
    limit = -sum(value**2 for row in combined for value in row)
    for blocks in (64, 256, 1024):
        first = block_log_overlap(vectors, coefficients, blocks, (0, 1, 2))
        second = block_log_overlap(vectors, coefficients, blocks, (0, 2, 1))
        assert abs(first - limit) < 2 / blocks
        assert abs(second - limit) < 2 / blocks
        print(f"Blocks={blocks:4d}, two ordered logarithmic overlaps {first:.9f}, {second:.9f}")


if __name__ == "__main__":
    test_fourier_covariance()
    test_dilation_products()
