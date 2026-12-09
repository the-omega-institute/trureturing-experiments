#!/usr/bin/env python3
"""Replay the unmatched first material correction and its sharp finite cost."""

from fractions import Fraction as F
from itertools import product
from math import comb


def det(matrix):
    x, z, y = matrix
    return x * y - z**2


def trace_product(left, right):
    return left[0] * right[0] + 2 * left[1] * right[1] + left[2] * right[2]


def variance(matrix, covariance, normalization_squared=F(1)):
    classical = trace_product(matrix, covariance)**2 - 2 * det(matrix) * det(covariance)
    return 2 * normalization_squared * classical - det(matrix)


def bump_moment(origin, width, degree):
    return width * sum(
        comb(degree, j) * origin**(degree - j) * width**j
        * (F(1, j + 3) - F(2, j + 4) + F(1, j + 5))
        for j in range(degree + 1)
    )


def check_matched_control():
    origins = tuple(F(1 + 3 * j, 20) for j in range(6))
    signs = (1, -5, 10, -10, 5, -1)
    profile_difference = tuple(sum(sign * bump_moment(origin, F(1, 20), degree)
                                   for sign, origin in zip(signs, origins))
                               for degree in range(6))
    # For I_h=1+t, I_z=1+2t and theta=t, the nine leading moment
    # integrands are polynomials of degree at most four.
    assert profile_difference[:5] == (0,) * 5
    assert profile_difference[5] != 0
    # In a horizontal coefficient fixture set κ=(1+t)^-3, R=1+t.
    # Then R²χ=(1+t)²((1+t)³-1)/3, with fifth coefficient 1/3.
    correction_polynomial = tuple(
        F(comb(5, j) - (comb(2, j) if j <= 2 else 0), 3) for j in range(6)
    )
    correction_difference = sum(x * y for x, y in zip(profile_difference, correction_polynomial))
    assert correction_difference == profile_difference[5] / 3 != 0
    print("Verified matched leading moments and a nonzero first shift correction.")


def check_cost():
    for scale in (1, 2, 4, 8, 16, 32, 64):
        epsilon = F(1, scale**2)
        first = (F(1), F(0), F(1))
        second = (F(1), epsilon, 1 + epsilon**2)
        assert det(first) == det(second) == 1
        total = tuple(x + y for x, y in zip(first, second))
        total_det = det(total)
        assert total_det == 4 + epsilon**2
        total_adjugate = (total[2], -total[1], total[0])
        # Covariance = adj(G1+G2)/(2 sqrt(det(G1+G2))).
        normalization_squared = 1 / (4 * total_det)
        assert normalization_squared * det(total_adjugate) == F(1, 4)
        joint = sum(variance(g, total_adjugate, normalization_squared) for g in (first, second))
        assert joint == epsilon**2
        for x, z in product((F(1, 3), F(1), F(2)), (F(-1), F(0), F(3, 7))):
            sigma = (x, z, (F(1, 4) + z**2) / x)
            assert sum(variance(g, sigma) for g in (first, second)) >= joint
        assert scale**12 * joint == scale**8
    print("Verified seven exact K^8 joint costs in a matched one-pair control.")


if __name__ == "__main__":
    check_matched_control()
    check_cost()
