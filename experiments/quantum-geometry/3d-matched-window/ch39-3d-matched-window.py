#!/usr/bin/env python3
"""Replay rationally matched time moments and the eleventh-power shell bound."""

from fractions import Fraction as F
from itertools import product
from math import comb


def multiply(left, right):
    out = [F(0)] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] += x * y
    return out


def power(polynomial, exponent):
    out = [F(1)]
    for _ in range(exponent):
        out = multiply(out, polynomial)
    return out


def bump_moment(origin, width, power_of_t):
    # Integrate t^d times u²(1-u)², t=origin+width*u, u in [0,1].
    return width * sum(
        comb(power_of_t, j) * origin**(power_of_t - j) * width**j
        * (F(1, j + 3) - F(2, j + 4) + F(1, j + 5))
        for j in range(power_of_t + 1)
    )


def check_matched_moments():
    origins = tuple(F(1 + 3 * j, 20) for j in range(6))
    width = F(1, 20)
    alternating = (1, -5, 10, -10, 5, -1)
    first = tuple(1 + F(c, 20) for c in alternating)
    second = tuple(1 - F(c, 20) for c in alternating)
    assert first != second and min(first + second) > 0

    def integrated(polynomial, weights):
        return sum(weight * sum(coef * bump_moment(origin, width, degree)
                                for degree, coef in enumerate(polynomial))
                   for origin, weight in zip(origins, weights))

    ih, iz, theta = (1, 1), (1, 2), (0, 1)
    for a, b in product(range(3), repeat=2):
        polynomial = multiply(multiply(power(ih, a), power(iz, 2 - a)), power(theta, b))
        assert integrated(polynomial, first) == integrated(polynomial, second)

    for horizontal_fraction_squared in (F(0), F(1, 5), F(1, 2), F(3, 4), F(1)):
        r = tuple(horizontal_fraction_squared * x + (1 - horizontal_fraction_squared) * y
                  for x, y in zip(ih, iz))
        moments = tuple(integrated(multiply(power(r, 2), power(theta, b)), first) for b in range(3))
        assert moments == tuple(
            integrated(multiply(power(r, 2), power(theta, b)), second) for b in range(3)
        )
        assert moments[0] * moments[2] > moments[1]**2
    print("Verified all nine exact moments for two distinct positive overlapping profiles.")


def check_shell_order():
    for level in range(9):
        radius = 2**level
        shell_sum = sum((24 * n**2 + 2) * n**8 for n in range(radius, 2 * radius))
        assert shell_sum <= 26 * (2 * radius)**11
    print("Verified eleventh-power upper bounds on the three-dimensional dyadic shells.")


if __name__ == "__main__":
    check_matched_moments()
    check_shell_order()
