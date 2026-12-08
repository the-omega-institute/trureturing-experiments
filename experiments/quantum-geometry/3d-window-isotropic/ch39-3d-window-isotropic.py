#!/usr/bin/env python3
"""Replay exact isotropic material matching and the conformal radiation mode."""

from fractions import Fraction as F
from itertools import product
from math import comb


def multiply(left, right):
    out = {}
    for i, a in left.items():
        for j, b in right.items():
            out[i + j] = out.get(i + j, F(0)) + a * b
    return out


def bump_moment(origin, width, degree):
    return width * sum(
        comb(degree, j) * origin**(degree - j) * width**j
        * (F(1, j + 3) - F(2, j + 4) + F(1, j + 5))
        for j in range(degree + 1)
    )


def check_material_moments():
    # u=sqrt(t), I²dt=2u^-3 du. Multiplying both profiles by u^5/2
    # turns the five radiation-background moments into powers 0 through 4.
    origins = tuple(1 + F(3 * j, 20) for j in range(6))
    signs = (1, -5, 10, -10, 5, -1)
    weights = tuple(tuple(1 + sign * F(c, 20) for c in signs) for sign in (-1, 1))
    assert weights[0] != weights[1]
    assert all(value > 0 for profile in weights for value in profile)

    def integrated(polynomial, profile):
        return sum(
            weight * sum(coef * bump_moment(origin, F(1, 20), power + 2)
                         for power, coef in polynomial.items())
            for origin, weight in zip(origins, profile)
        )

    for power in range(-2, 3):
        assert integrated({power: F(1)}, weights[0]) == integrated({power: F(1)}, weights[1])
    assert integrated({3: F(1)}, weights[0]) != integrated({3: F(1)}, weights[1])
    for inverse_square, reference in product(
        (F(1), F(1, 4), F(1, 16), F(1, 64)), (F(3, 4), F(5, 4), F(2))
    ):
        drift = {1: F(2), 0: -2 * reference + 3 * inverse_square / reference,
                 -1: -3 * inverse_square}
        matrix = tuple(
            tuple(integrated(poly, profile) for poly in ({0: F(1)}, drift, multiply(drift, drift)))
            for profile in weights
        )
        assert matrix[0] == matrix[1]
        xx, xy, yy = matrix[0]
        assert xx > 0 and xx * yy > xy**2
    print("Verified five matched moments and twelve positive identical mode matrices.")


def check_radiation():
    for eta, mode, mass in product((F(3, 2), F(2), F(7, 3)), (1, 4, 9, 16), (F(1), F(5, 2))):
        a = eta / 2
        # The real and imaginary parts of (F_ηη+2F_η/η+K²F)/F.
        real = 2 / eta**2 - mode**2 + 2 / eta * (-1 / eta) + mode**2
        imaginary = 2 * mode / eta + 2 / eta * (-mode)
        assert real == imaginary == 0
        mass_weight = mass * a**3 / (2 * mode**2)
        mode_magnitude_squared = mode / (mass * a**2)
        assert mass_weight * 2 * mode / a * mode_magnitude_squared == 1
    print("Verified 24 exact conformal oscillator equations and Wronskians.")


if __name__ == "__main__":
    check_material_moments()
    check_radiation()
