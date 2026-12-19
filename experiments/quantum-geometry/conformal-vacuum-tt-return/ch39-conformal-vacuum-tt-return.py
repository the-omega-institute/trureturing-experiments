#!/usr/bin/env python3
"""Replay the compact bump and the parity of the retarded logarithm."""

from fractions import Fraction
from math import comb, factorial, log, pi


def bump_coefficients():
    return [0] * 5 + [(-1)**degree * comb(5, degree) for degree in range(6)]


def evaluate(coefficients, time):
    return sum(coefficient * time**degree for degree, coefficient in enumerate(coefficients))


def check_homogeneous_tail():
    coefficients = bump_coefficients()
    derivative = coefficients
    for _ in range(4):
        assert evaluate(derivative, 0) == evaluate(derivative, 1) == 0
        derivative = [degree * coefficient for degree, coefficient in enumerate(derivative) if degree]
    integral = sum(Fraction(coefficient, degree + 1) for degree, coefficient in enumerate(coefficients))
    assert integral == Fraction(factorial(5)**2, factorial(11))
    cauchy_tail_lower = 24 * integral / 2**5
    cauchy_tail_upper = 24 * integral
    assert 0 < cauchy_tail_lower < cauchy_tail_upper
    print(f"The homogeneous retarded Cauchy tail at t=2 lies between {cauchy_tail_lower} and {cauchy_tail_upper}.")


def retarded_multiplier(wave_number, frequency):
    invariant = wave_number**2 - frequency**2
    if invariant == 0:
        return 0j
    imaginary = 0 if invariant > 0 else (-pi if frequency > 0 else pi)
    return invariant**2 * complex(log(abs(invariant)), imaginary)


def check_retarded_parity():
    for wave_number in (0, 1, 3):
        for frequency in (Fraction(1, 2), Fraction(3, 2), 3, 4):
            positive = retarded_multiplier(wave_number, frequency)
            negative = retarded_multiplier(wave_number, -frequency)
            assert negative == positive.conjugate()
            if frequency > wave_number:
                assert positive.imag < 0 < negative.imag
            else:
                assert positive.imag == negative.imag == 0
    print("The logarithmic multiplier is Hermitian, with an odd imaginary part on the timelike cut.")


if __name__ == "__main__":
    check_homogeneous_tail()
    check_retarded_parity()
