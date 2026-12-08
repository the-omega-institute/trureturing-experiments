#!/usr/bin/env python3
"""Exact radiation fixtures for the positive marked density root."""

from fractions import Fraction
from math import isqrt


RADIATION = Fraction(1, 3)


def rational_sqrt(value):
    root = Fraction(isqrt(value.numerator), isqrt(value.denominator))
    assert root ** 2 == value
    return root


def radiation_speed(energy, momentum):
    factor = 1 + RADIATION
    discriminant = factor ** 2 * energy ** 2 - 4 * RADIATION * momentum ** 2
    return 2 * momentum / (factor * energy + rational_sqrt(discriminant))


def check_fixture(speed, scale, coefficient):
    # scale is m(1-u^2)^(-1/3) per unit metric volume.
    energy = scale * (1 + RADIATION * speed ** 2)
    momentum = (1 + RADIATION) * scale * speed
    assert energy > momentum >= 0
    assert radiation_speed(energy, momentum) == speed

    density_fourth_power = (energy - momentum * speed) ** 3 / (
        coefficient ** 3 * (1 - speed ** 2) ** 2
    )
    assert density_fourth_power == scale ** 3 * (1 - speed ** 2) / coefficient ** 3
    if (speed, scale, coefficient) == (Fraction(1, 2), 1, 1):
        assert (energy, momentum) == (Fraction(13, 12), Fraction(2, 3))
        assert density_fourth_power == Fraction(3, 4)

    # Evaluate the implicit derivatives divided by W. The t derivative
    # uses the smooth form u/p = 1/((1+w)scale), also at momentum zero.
    derivative_e = 1 / ((1 + RADIATION) * (energy - momentum * speed))
    derivative_t = -derivative_e / (2 * (1 + RADIATION) * scale)
    assert derivative_t / 2 == momentum ** 2 * derivative_t ** 2 - derivative_e ** 2 / 4


def check_radiation_boundary():
    momentum = Fraction(1)
    ratios = []
    for denominator in (10, 100, 1000, 10000):
        speed = 1 - Fraction(1, denominator)
        scale = momentum / ((1 + RADIATION) * speed)
        energy = scale * (1 + RADIATION * speed ** 2)
        density_fourth_power = scale ** 3 * (1 - speed ** 2)
        ratio = density_fourth_power / (energy - momentum)
        # The exact gap factors as scale(1-u)(1-wu).
        assert ratio == scale ** 2 * (1 + speed) / (1 - RADIATION * speed)
        ratios.append(ratio)
    limit = 2 * (momentum / (1 + RADIATION)) ** 2 / (1 - RADIATION)
    assert limit == Fraction(27, 16)
    assert all(a > b > limit for a, b in zip(ratios, ratios[1:]))
    assert ratios[-1] - limit < Fraction(1, 1000)


if __name__ == '__main__':
    for u in (Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(7, 9)):
        for y, c in ((Fraction(1), Fraction(1)), (Fraction(4, 7), Fraction(11, 3))):
            check_fixture(u, y, c)
    check_radiation_boundary()
    print('radiation inverse, weight-one bracket identity, and null-edge power verified')
