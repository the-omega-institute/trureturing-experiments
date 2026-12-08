#!/usr/bin/env python3
"""Replay the covariance lower bounds on finite canonical blocks exactly."""

from fractions import Fraction as F
from itertools import product


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in transpose(right))
                 for row in left)


def trace(matrix):
    return sum(row[i] for i, row in enumerate(matrix))


def quadratic(matrix, row):
    return multiply(multiply((row,), matrix), transpose((row,)))[0][0]


def variance(readout, covariance, bracket):
    classical = multiply(readout, covariance)
    antisymmetric = multiply(readout, bracket)
    return 2 * trace(multiply(classical, classical)) + F(1, 2) * trace(
        multiply(antisymmetric, antisymmetric)
    )


def scaled(matrix, factor):
    return tuple(tuple(factor * value for value in row) for row in matrix)


def check_correlated_modes():
    canonical = ((0, 1, 0, 0), (-1, 0, 0, 0), (0, 0, 0, 1), (0, 0, -1, 0))
    central = ((0, 0, 0), (0, 0, 1), (0, -1, 0))
    curvature = ((F(3), F(1), F(0)), (F(1), F(2), F(1, 3)), (F(0), F(1, 3), F(3, 2)))
    strain = ((F(2), 0, 0, 0), (0, F(1), 0, 0), (0, 0, F(1, 3), 0), (0, 0, 0, F(2, 3)))
    conditional = ((0, 0, 0), (0, F(1, 2), 0), (0, 0, F(1, 2)))
    values = (F(-2, 3), F(0), F(3, 5))
    for c_x, c_y, level in product(values, values, range(1, 9)):
        v = F(1, 2**level)
        ground = ((1 / (4 * v), 0, 0, 0), (0, v, 0, 0),
                  (0, 0, F(1, 2), 0), (0, 0, 0, F(1, 2)))
        # Use the (Q,p),(X,Y) ordering for the canonical displacement.
        shear = ((1, 0, -c_y, c_x), (0, 1, 0, 0), (0, c_x, 1, 0), (0, c_y, 0, 1))
        assert multiply(multiply(shear, canonical), transpose(shear)) == canonical
        covariance = multiply(multiply(shear, ground), transpose(shear))
        reduced = tuple(tuple(row[j] for j in range(1, 4)) for row in covariance[1:])
        z = (F(1), c_x, c_y)
        for i, j in product(range(3), repeat=2):
            assert reduced[i][j] == conditional[i][j] + v * z[i] * z[j]
        response = quadratic(curvature, z)
        # Schur complement of the radiation 2x2 block is 3 - 27/52.
        assert response >= F(129, 52)
        assert variance(curvature, reduced, central) >= 2 * v**2 * response**2

        radius = 2 * level
        integrated_strain = scaled(strain, radius**6)
        coordinate_variance = covariance[0][0]
        assert coordinate_variance * v >= F(1, 4)
        assert variance(integrated_strain, covariance, canonical) >= (
            F(2) * radius**12 * coordinate_variance**2 - F(20, 9) * radius**12
        )
    print("Verified 72 correlated canonical blocks and both variance lower bounds.")


def check_interblock_terms():
    # The chosen readouts are squares of real linear forms. Their cross
    # covariance is twice the square of the corresponding scaled entry.
    row_a, row_b = (F(2), F(-1)), (F(3), F(1, 2))
    readout_a = multiply(transpose((row_a,)), (row_a,))
    readout_b = multiply(transpose((row_b,)), (row_b,))
    for entries in product((F(-1, 7), F(0), F(2, 9)), repeat=4):
        covariance = (entries[:2], entries[2:])
        cross = 2 * trace(multiply(
            multiply(multiply(readout_a, covariance), readout_b), transpose(covariance)
        ))
        scalar = multiply(multiply((row_a,), covariance), transpose((row_b,)))[0][0]
        assert cross == 2 * scalar**2 >= 0
    print("Verified 81 interblock covariance signs.")


if __name__ == "__main__":
    check_correlated_modes()
    check_interblock_terms()
