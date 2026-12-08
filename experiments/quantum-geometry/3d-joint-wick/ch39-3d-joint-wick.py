#!/usr/bin/env python3
"""Replay exact cancellation of two quadratic variances in a joint ground state."""

from fractions import Fraction as F
from itertools import product


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in transpose(right))
                 for row in left)


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def diagonal(entries):
    return tuple(tuple(value if i == j else 0 for j in range(len(entries)))
                 for i, value in enumerate(entries))


def variance(matrix, covariance, commutator):
    gs, gj = multiply(matrix, covariance), multiply(matrix, commutator)
    return 2 * trace(multiply(gs, gs)) + F(1, 2) * trace(multiply(gj, gj))


def main():
    commutator = ((0, 1, 0, 0), (-1, 0, 0, 0), (0, 0, 0, 1), (0, 0, -1, 0))
    choices = (F(-2, 3), F(0), F(4, 5))
    for amplitude, shear_x, shear_y in product((F(1), F(3, 2), F(5)), choices, choices):
        s = ((1, 0, -shear_y, shear_x), (0, 1, 0, 0),
             (0, shear_x, 1, 0), (0, shear_y, 0, 1))
        inverse = ((1, 0, shear_y, -shear_x), (0, 1, 0, 0),
                   (0, -shear_x, 1, 0), (0, -shear_y, 0, 1))
        assert multiply(s, inverse) == diagonal((1, 1, 1, 1))
        assert multiply(multiply(s, commutator), transpose(s)) == commutator

        # In oscillator coordinates the two matrices are positive, and the
        # curvature row is blind to Q. Their sum is already in normal form.
        strain = diagonal((5 * amplitude, amplitude, 2 * amplitude, amplitude))
        curvature = diagonal((0, 4 * amplitude, 2 * amplitude, 3 * amplitude))
        combined = diagonal((5 * amplitude, 5 * amplitude, 4 * amplitude, 4 * amplitude))
        physical = tuple(multiply(multiply(transpose(inverse), a), inverse)
                         for a in (strain, curvature, combined))
        a, f, g = physical
        assert all(a[i][j] + f[i][j] == g[i][j] for i, j in product(range(4), repeat=2))
        assert all(f[0][i] == f[i][0] == 0 for i in range(4))
        covariance = multiply(multiply(s, diagonal((F(1, 2),) * 4)), transpose(s))
        separate = variance(a, covariance, commutator), variance(f, covariance, commutator)
        assert separate == (F(17, 2) * amplitude**2, F(17, 2) * amplitude**2)
        assert variance(g, covariance, commutator) == 0
    print("Verified 27 symplectic controls with positive separate variances and zero combined variance.")


if __name__ == "__main__":
    main()
