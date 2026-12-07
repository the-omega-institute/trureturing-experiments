#!/usr/bin/env python3
"""Exact support and kernel checks for signed flux and Jacobi matrices."""

from fractions import Fraction


def cyclic_flux(weights):
    """Assemble the weighted edge flux on a periodic chain."""
    size = len(weights)
    matrix = [[0] * size for _ in weights]
    for left, weight in enumerate(weights):
        right = (left + 1) % size
        matrix[left][left] += weight
        matrix[right][right] += weight
        matrix[left][right] -= weight
        matrix[right][left] -= weight
    return matrix


def rank(matrix):
    rows = [[Fraction(value) for value in row] for row in matrix]
    pivot_count = 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(pivot_count, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[pivot_count], rows[pivot] = rows[pivot], rows[pivot_count]
        pivot_row = rows[pivot_count]
        for index in range(pivot_count + 1, len(rows)):
            factor = rows[index][column] / pivot_row[column]
            rows[index] = [a - factor * b for a, b in zip(rows[index], pivot_row)]
        pivot_count += 1
    return pivot_count


def multiply(first, second):
    columns = tuple(zip(*second))
    return [[sum(a * b for a, b in zip(row, column)) for column in columns]
            for row in first]


def apply(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector)) for row in matrix]


def test_flux_blocks():
    positive = cyclic_flux((1, 2, 3, 0, 0, 0, 0, 0))
    negative = cyclic_flux((0, 0, 0, 0, -4, -5, -6, 0))
    zero = [[0] * 8 for _ in range(8)]
    assert multiply(positive, negative) == zero
    assert multiply(negative, positive) == zero

    signed = cyclic_flux((1, 2, 3, 0, -4, -5, -6, 0))
    constant = [1] * 8
    mean_zero = [1] * 4 + [-1] * 4
    assert apply(signed, constant) == apply(signed, mean_zero) == [0] * 8
    assert sum(mean_zero) == 0
    assert rank(signed) == 6
    print("Two support blocks, one mean-zero zero mode, and zero cross products.")


def test_cutoff_parity():
    for cutoff in range(1, 17):
        matrix = [[0] * cutoff for _ in range(cutoff)]
        for n in range(1, cutoff):
            matrix[n - 1][n] = matrix[n][n - 1] = n * (n + 1)
        assert 2 * (cutoff - rank(matrix)) == 2 * (cutoff % 2)
    print("The two finite Jacobi blocks have combined nullity 0 for even N and 2 for odd N.")


if __name__ == "__main__":
    test_flux_blocks()
    test_cutoff_parity()
