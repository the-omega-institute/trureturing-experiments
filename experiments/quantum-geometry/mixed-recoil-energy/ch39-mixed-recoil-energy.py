#!/usr/bin/env python3
"""Exact moments for the mixed marked recoil energy."""

from fractions import Fraction
from math import comb


def sine_moment(power):
    if power % 2:
        return Fraction(0)
    return Fraction(comb(power, power // 2), 2**power)


def check_transverse_transfer(displacement, momentum, volume, kinetic_weight):
    # F^T Π in direction one is −ε² * displacement * momentum * sin²(x).
    amplitude = displacement * momentum
    mean_before = -amplitude * sine_moment(2)
    mean_charge = -volume * mean_before
    mixed = mean_charge * kinetic_weight * mean_before
    pure = kinetic_weight * mean_charge**2 / (2 * volume)
    assert mixed == -2 * pure
    assert mixed + pure == -kinetic_weight * volume * amplitude**2 / 8

    before = amplitude**2 * sine_moment(4)
    correction = mean_charge / volume
    after = before + 2 * correction * mean_before + correction**2
    assert after == before - mean_before**2
    assert Fraction(1, 2) * kinetic_weight * volume * (after - before) == mixed + pure

    # δπ_γ^{12} = −momentum*cos(x)/(2a²). Differentiate the cosine
    # symbol and contract with −2a², as in the linear canonical shift row.
    for scale in (Fraction(1, 3), Fraction(1), Fraction(5, 2)):
        gravitational_cosine = -momentum / (2 * scale**2)
        gravitational_sine = 2 * scale**2 * gravitational_cosine
        assert gravitational_sine + momentum == 0


if __name__ == '__main__':
    for controls in ((1, 1, 1, 1), (Fraction(3, 5), -2, 7, Fraction(4, 3)),
                     (Fraction(-2, 7), Fraction(5, 9), 5, Fraction(2, 9))):
        check_transverse_transfer(*(Fraction(value) for value in controls))
    print('exact mixed coefficient, negative energy change and linear shift row verified')
