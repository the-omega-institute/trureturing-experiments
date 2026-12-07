#!/usr/bin/env python3
"""Verify the metric curl square and covariance under a material torus shear."""

from fractions import Fraction
from itertools import product


def dot(first, second):
    return sum(a * b for a, b in zip(first, second))


def matvec(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def matmul(first, second):
    return tuple(tuple(dot(row, col) for col in zip(*second)) for row in first)


def cross(first, second):
    return tuple(first[i] * second[j] - first[j] * second[i]
                 for i, j in ((1, 2), (2, 0), (0, 1)))


def real_curl_symbol(inverse_metric, covector, one_form):
    """Drop the Fourier i, with metric volume density one in both charts."""
    return cross(matvec(inverse_metric, covector), matvec(inverse_metric, one_form))


def coexact_projection(inverse_metric, covector, one_form):
    metric_covector = matvec(inverse_metric, covector)
    laplacian = dot(covector, metric_covector)
    gradient_part = dot(one_form, metric_covector) / laplacian
    return tuple(value - gradient_part * k for value, k in zip(one_form, covector))


def main():
    inverse_metric = ((Fraction(4), 0, 0), (0, Fraction(1, 4), 0), (0, 0, Fraction(1)))
    shear = ((1, 1, 0), (0, 1, 0), (0, 0, 1))
    inverse_transpose = ((1, 0, 0), (-1, 1, 0), (0, 0, 1))
    next_metric = matmul(matmul(shear, inverse_metric), tuple(zip(*shear)))
    for k in product(range(-2, 3), repeat=3):
        if k == (0, 0, 0):
            continue
        next_k = matvec(inverse_transpose, k)
        laplacian = dot(k, matvec(inverse_metric, k))
        assert laplacian == dot(next_k, matvec(next_metric, next_k))
        for one_form in ((1, 1, 0), (2, -1, 3), (0, 0, 1)):
            next_form = matvec(inverse_transpose, one_form)
            projected = coexact_projection(inverse_metric, k, one_form)
            next_projected = coexact_projection(next_metric, next_k, next_form)
            assert next_projected == matvec(inverse_transpose, projected)
            curl = real_curl_symbol(inverse_metric, k, one_form)
            next_curl = real_curl_symbol(next_metric, next_k, next_form)
            assert next_curl == matvec(inverse_transpose, curl)
            curl_square = tuple(-entry for entry in real_curl_symbol(inverse_metric, k, curl))
            assert curl_square == tuple(laplacian * entry for entry in projected)
    print("Metric curl, coexact projection and positive square agree under the material shear.")


if __name__ == "__main__":
    main()
