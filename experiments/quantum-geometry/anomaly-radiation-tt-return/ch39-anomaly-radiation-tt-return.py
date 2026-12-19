#!/usr/bin/env python3
"""Replay the background constraint and radiation-limit coefficients."""

from fractions import Fraction


def check_constraint():
    # Choose rational beta and H² on the lower branch. A²/a⁴ follows by the constraint.
    for beta in (Fraction(1, 8), Fraction(2, 5), Fraction(5, 3)):
        for fraction_of_branch in (Fraction(1, 8), Fraction(1, 4), Fraction(1, 3)):
            hubble_sq = fraction_of_branch / beta
            radiation = hubble_sq * (1 - beta * hubble_sq)
            assert 0 < 4 * beta * radiation < 1
            assert (1 - 2 * beta * hubble_sq)**2 == 1 - 4 * beta * radiation
            hubble_rate = -2 * radiation / (1 - 2 * beta * hubble_sq)
            ricci = 6 * (hubble_rate + 2 * hubble_sq)
            euler = 24 * hubble_sq * (hubble_rate + hubble_sq)
            einstein_times_euler_coefficient = -beta / 2
            assert -ricci == einstein_times_euler_coefficient * euler
    print("The lower-root constraint, its derivative, and the Euler trace agree at nine rational points.")


def check_asymptotic_coefficient():
    # If a' / A = 1 + c y + O(y²), y = beta A²/a⁴, then its squared
    # value x solves x - y x² = 1. The coefficient of y is 2c - 1.
    velocity_coefficient = Fraction(1, 2)
    assert 2 * velocity_coefficient - 1 == 0
    reciprocal_coefficient = -velocity_coefficient
    # Integrating a^-4 gives -a^-3/3. Then solving for a changes its sign.
    conformal_shift = -reciprocal_coefficient / 3
    assert conformal_shift == Fraction(1, 6)
    assert -conformal_shift == Fraction(-1, 6)
    print("The conformal-time radiation-limit coefficient is exactly -beta/(6A).")


if __name__ == "__main__":
    check_constraint()
    check_asymptotic_coefficient()
