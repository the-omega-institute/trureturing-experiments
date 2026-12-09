#!/usr/bin/env python3
"""Replay the canonical displacement, source balancing, and sharp shell count."""

from fractions import Fraction as F
from itertools import product


def poisson(left, right):
    return left[0] * right[1] - left[1] * right[0] + left[2] * right[3] - left[3] * right[2]


def check_canonical_displacement():
    expected = ((0, 1, 0, 0), (-1, 0, 0, 0), (0, 0, 0, 1), (0, 0, -1, 0))
    for u, w in product((F(-3, 5), F(0), F(2, 7)), repeat=2):
        fields = ((1, 0, 0, -u), (0, 1, 0, -w), (w, -u, 1, 0), (0, 0, 0, 1))
        assert tuple(tuple(poisson(a, b) for b in fields) for a in fields) == expected
    print("Verified all canonical brackets for nine real displacements.")


def product_coefficient(left, right, degree):
    return sum(value * right.get(degree - index, F(0)) for index, value in left.items())


def spectral_inner(weight, left, right):
    return sum(value * product_coefficient(weight, right, -index) for index, value in left.items())


def check_source_and_gram():
    weight = {0: F(1), 1: F(-1, 2), -1: F(-1, 2)}
    source = {0: F(1), 1: F(1, 4), -1: F(1, 4), 2: F(1, 6), -2: F(1, 6)}
    # Frozen oscillator control with r=K², no damping, and a slow source
    # with frequencies 0,1,2. The true LRS coefficients are time-dependent.
    for scale in (4, 8, 16, 32, 64, 128):
        radius = scale**2
        for frequency, value in source.items():
            balanced = sum(value * F(frequency**2, radius)**j / radius for j in range(3))
            residual = (radius - frequency**2) * balanced - value
            assert residual == -value * F(frequency**2, radius)**3
        # The two factors of horizontal momentum have already been applied
        # here, using a unit horizontal direction for this coefficient test.
        particular = {
            frequency: value * radius / (radius - frequency**2)
            for frequency, value in source.items()
        }
        positive, negative = {scale: F(1)}, {-scale: F(1)}
        assert spectral_inner(weight, positive, particular) == 0
        assert spectral_inner(weight, negative, particular) == 0
        norm = spectral_inner(weight, particular, particular)
        assert norm >= F(1, 2)
        for displacement in (F(-15, 2), F(0), F(100)):
            shifted = {**particular, scale: displacement / 2, -scale: displacement / 2}
            assert spectral_inner(weight, shifted, shifted) == norm + displacement**2 / 2
    print("Verified six exact balanced-source controls and the residual material Gram bound.")


def check_shell_counts():
    # Use doubled covariance exponents 2s to cover fractional thresholds
    # while keeping every dyadic shell calculation exact.
    for twice_s in (0, 2, 3, 4, 8):
        for level in range(8):
            lower = 2**level
            cube_sum = sum(
                (3 * (m - lower)**2 + 3 * (m - lower) + 1) * F(1, m**twice_s)
                for m in range(lower, 2 * lower)
            )
            dyadic_order = F(lower)**(3 - twice_s)
            assert dyadic_order / 2**twice_s <= cube_sum <= dyadic_order
            if twice_s == 3:
                assert F(1, 8) <= cube_sum <= 1
    print("Verified three-dimensional material shell bounds below, at, and above s=3/2.")


if __name__ == "__main__":
    check_canonical_displacement()
    check_source_and_gram()
    check_shell_counts()
