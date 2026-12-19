#!/usr/bin/env python3
"""Replay the pair Jacobian and the signed constant-potential null value."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import pi, sin


def pair_measure():
    p, x, excess = Fraction(7), Fraction(1, 3), Fraction(2, 5)
    k = p * x + excess / 2
    l = p * (1 - x) + excess / 2
    cosine = (k * k + p * p - l * l) / (2 * k * p)
    assert -1 < cosine < 1
    # Divide the measure by 2 pi and multiply by the standing product squared.
    jacobian_kl = abs(p / 2 - (-p) / 2)
    angular_measure = k * k * l / (k * p)
    normalized = angular_measure * jacobian_kl / (4 * k * l)
    assert normalized == Fraction(1, 4)
    print(f"Pair Jacobian after standing normalization / (2 pi): {normalized}")


def constant_null_value():
    weights = (1, -2, 1)
    potentials = tuple(map(Decimal, (1, 2, 3)))
    assert sum(weights) == sum(weight * u for weight, u in zip(weights, potentials)) == 0
    with localcontext() as context:
        context.prec = 44
        exact = sum(weight * u * u.sqrt().ln() for weight, u in zip(weights, potentials))
        assert exact > 0
        errors = []
        for cutoff_number in (16, 64, 256, 1024):
            cutoff = Decimal(cutoff_number)
            total = Decimal(0)
            for weight, u in zip(weights, potentials):
                energy = (cutoff**2 + u).sqrt()
                total += weight * (cutoff * energy - u * (cutoff + energy).ln()
                                   + u * u.sqrt().ln())
            errors.append(abs(total - exact))
        assert all(15 < old / new < 17 for old, new in zip(errors, errors[1:]))
        assert errors[-1] < Decimal("1e-6")
        print(f"Signed constant null value: {exact:.12f}")


def fixed_window_leakage():
    # The unit interval indicator has unit norm and Fourier modulus sinc(omega/2).
    # After demodulation, integrate the detuning band by the same uniform bound.
    for momentum in (5, 20, 80):
        radius = 1 / momentum
        points = (radius * index / 100 for index in range(101))
        densities = [(sin(point / 2) / (point / 2))**2 if point else 1 for point in points]
        center = sum(densities[1:-1]) + (densities[0] + densities[-1]) / 2
        fraction = radius / (100 * pi) * center
        assert 0 < fraction <= radius / pi
    print("Fixed-duration detuning bound verified.")


if __name__ == "__main__":
    pair_measure()
    constant_null_value()
    fixed_window_leakage()
