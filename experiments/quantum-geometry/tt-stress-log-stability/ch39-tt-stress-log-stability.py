#!/usr/bin/env python3
"""Replay moment cancellation and a separated Taylor remainder with rationals."""

from fractions import Fraction
from math import comb


def bump_moment(center, width, power):
    # The profile is x²(1−x)² in the local coordinate x in [0, 1].
    return sum(comb(power, j) * center**(power - j) * width**(j + 1)
               * (Fraction(1, j + 3) - Fraction(2, j + 4) + Fraction(1, j + 5))
               for j in range(power + 1))


def check_moment_cancellation():
    for order in range(1, 9):
        step = Fraction(1, order + 2)
        width = step / 3
        centers = [step * j for j in range(order + 1)]
        weights = [(-1)**j * comb(order, j) for j in range(order + 1)]
        for moment in range(order + 1):
            result = sum(weight * bump_moment(center, width, moment)
                         for weight, center in zip(weights, centers))
            if moment < order:
                assert result == 0
            else:
                assert result != 0
    print("Exact compact bump combinations cancel the prescribed moments at eight orders.")


def check_separated_kernel():
    # Taylor expansion at u=0 with t=2. On |u|≤1/2 the absolute term
    # ratio from index n onward is at most (n+5)/(4(n+1)).
    observation = Fraction(2)
    for order in range(1, 9):
        ratio = Fraction(order + 5, 4 * (order + 1))
        majorant = (Fraction(24) * comb(order + 4, 4) / observation**5
                    * Fraction(1, 4)**order / (1 - ratio))
        for point in (Fraction(-1, 2), Fraction(0), Fraction(1, 4), Fraction(1, 2)):
            polynomial = sum(Fraction(24) * comb(j + 4, 4) * point**j / observation**(j + 5)
                             for j in range(order))
            actual = 24 / (observation - point)**5
            assert abs(actual - polynomial) <= majorant
    print("The transferred homogeneous kernel passes the rational Taylor remainder bound.")


if __name__ == "__main__":
    check_moment_cancellation()
    check_separated_kernel()
