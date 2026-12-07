#!/usr/bin/env python3
"""Exact elliptic inverse and changing-factor fixtures for the oblique history."""

from fractions import Fraction
from itertools import product


def test_reconstruction():
    momentum = Fraction(3, 7)
    anchor = (Fraction(5, 11), Fraction(-2, 13))
    for kx, kz in product((-3, -1, 1, 3), (-4, -2, 2, 4)):
        anchor_symbol = kx * (Fraction(2, 3) * kx**2 + Fraction(5, 7) * kz**2)
        final = list(anchor)
        repair = [Fraction(0), Fraction(0)]
        for ratio, duration, tensor in [(Fraction(3, 2), Fraction(1, 5), Fraction(2, 3)),
                                        (Fraction(7, 5), Fraction(2, 3), Fraction(-5, 4))]:
            rho_squared = kx**2 + ratio**2 * kz**2
            material_rate = momentum * (Fraction(3, 2) + Fraction(4, 7) / rho_squared)
            tensor_rate = -2 * tensor * kx * kz / rho_squared
            for index, rate in enumerate((material_rate, tensor_rate)):
                final[index] += duration * rate
                repair[index] -= anchor_symbol * duration * rate
        assert tuple(anchor_symbol * value + correction
                     for value, correction in zip(final, repair)) == tuple(anchor_symbol * x for x in anchor)
    print("The two integrated row contributions reconstruct the anchor exactly.")


def test_distinct_factors():
    ratios = (Fraction(1, 2), Fraction(1), Fraction(4, 3), Fraction(7, 5))
    next_ratio = Fraction(2)
    # Restrict the quadratic factors to kz = 1 and write X = kx².
    coefficients = [Fraction(1)]
    for ratio in ratios:
        updated = [Fraction(0)] * (len(coefficients) + 1)
        for index, coefficient in enumerate(coefficients):
            updated[index] += ratio**2 * coefficient
            updated[index + 1] += coefficient
        coefficients = updated

    def evaluate(x):
        return sum(value * x**index for index, value in enumerate(coefficients))

    assert len(coefficients) - 1 == len(ratios)
    assert all(evaluate(-r**2) == 0 for r in ratios)
    assert evaluate(-next_ratio**2) != 0
    print("A multiplier for four sampled metric ratios fails at a fifth ratio.")


if __name__ == "__main__":
    test_reconstruction()
    test_distinct_factors()
