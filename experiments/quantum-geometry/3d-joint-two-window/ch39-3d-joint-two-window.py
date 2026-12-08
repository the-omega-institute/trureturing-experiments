#!/usr/bin/env python3
"""Replay two ordered material Grams and the radial variance power."""

from fractions import Fraction as F
from itertools import product


def det(matrix):
    x, z, y = matrix
    return x * y - z**2


def trace_product(left, right):
    return left[0] * right[0] + 2 * left[1] * right[1] + left[2] * right[2]


def variance(matrix, covariance, normalization_squared=F(1)):
    return 2 * (trace_product(matrix, covariance)**2 - 2 * det(matrix) * det(covariance)) * (
        normalization_squared
    ) - det(matrix)


def weighted_gram(displacements):
    return F(1), sum(displacements) / 2, sum(theta**2 for theta in displacements) / 2


def check_ordered_pairs():
    # Exact two-point time-moment control. A pair of distinct displacement
    # values in each window gives the same Gram mechanism as smooth tests.
    first = weighted_gram((F(-1), F(1)))
    second = weighted_gram((F(2), F(4)))
    assert first == (1, 0, 1) and second == (1, 3, 10)
    assert first[1] / first[0] < second[1] / second[0]
    assert det(first) == det(second) == 1
    ground_first = (F(1, 2), F(0), F(1, 2))
    ground_second = (F(5), F(-3, 2), F(1, 2))
    assert variance(first, ground_first) == variance(second, ground_second) == 0
    assert variance(first, ground_second) > 0 and variance(second, ground_first) > 0

    total = tuple(a + b for a, b in zip(first, second))
    assert det(total) == 13
    # A rational control at the exact optimizer (11,-3,2)/(2 sqrt 13).
    joint_covariance = (F(11), F(-3), F(2))
    assert det(joint_covariance) * F(1, 52) == F(1, 4)
    optimum = sum(variance(form, joint_covariance, F(1, 52)) for form in (first, second))
    assert optimum == 9

    for x, z, gap in product((F(1, 3), F(1), F(2)), (F(-1), F(0), F(5, 8)),
                             (F(0), F(1, 7), F(3, 4))):
        s = (x, z, (F(1, 4) + z**2 + gap) / x)
        assert det(s) >= F(1, 4)
        value = variance(first, s) + variance(second, s)
        assert trace_product(total, s)**2 >= 4 * det(total) * det(s)
        assert value >= 44 * det(s) - 2 >= optimum
    print("Verified 27 physical covariances and the exact positive joint material cost 9.")


def check_radial_power():
    for level in range(8):
        lower = 2**level
        # An oblique integer cube [N,2N)^3 supplies the lower bound;
        # all max-norm shells up to 2N give the same power above.
        cone_total = sum(
            (3 * (m - lower)**2 + 3 * (m - lower) + 1) * m**12
            for m in range(lower, 2 * lower)
        )
        ball_total = sum((24 * m**2 + 2) * m**12 for m in range(1, 2 * lower))
        assert lower**15 <= cone_total <= ball_total <= 26 * (2 * lower)**15
    print("Verified matching fifteenth-power dyadic lower and upper cutoff orders.")


if __name__ == "__main__":
    check_ordered_pairs()
    check_radial_power()
