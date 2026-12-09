#!/usr/bin/env python3
"""Exact material moments, a radiation commutator witness, and lattice count."""

from fractions import Fraction
from math import comb, factorial


WIDTH = Fraction(1, 20)
STEP = Fraction(3, 20)
DIFFERENCE = tuple((-1) ** j * comb(5, j) for j in range(6))


def bump_moment(j, degree, center=0):
    """Integral of (x-center)^degree times the jth translated bump."""
    shift = 1 + j * STEP - center
    return WIDTH * sum(
        comb(degree, power)
        * shift ** (degree - power)
        * WIDTH**power
        * Fraction(2, (power + 3) * (power + 4) * (power + 5))
        for power in range(degree + 1)
    )


def signed_moment(degree, center=0):
    return sum(
        coefficient * bump_moment(j, degree, center)
        for j, coefficient in enumerate(DIFFERENCE)
    ) / 10


def check_window_witness():
    assert all(abs(coefficient) < 20 for coefficient in DIFFERENCE)
    assert all(signed_moment(degree) == 0 for degree in range(5))
    number_coefficient = sum(bump_moment(j, 4) for j in range(6))
    assert number_coefficient == Fraction(31059113, 672000000)

    # The phase-adjusted pair difference at K=1 is the integral of
    # x^4 exp(4i(x-1)) against the signed sum of the bumps.
    numerator_approximation = sum(
        (-1) ** (power // 2)
        * Fraction(4**power, factorial(power))
        * sum(comb(4, degree) * signed_moment(power + degree, 1) for degree in range(5))
        for power in range(0, 33, 2)
    )
    mass = WIDTH / 30
    signed_absolute_mass = sum(map(abs, DIFFERENCE)) * mass / 10
    max_x = 1 + 5 * STEP + WIDTH
    weighted_absolute_mass = sum(
        abs(coefficient) * bump_moment(j, 4) for j, coefficient in enumerate(DIFFERENCE)
    ) / 10
    remainder = (4 * (max_x - 1)) ** 33 / factorial(33) * weighted_absolute_mass
    lower = (numerator_approximation - remainder) / number_coefficient
    upper = (numerator_approximation + remainder) / number_coefficient
    assert Fraction(-236655, 10**8) < lower < upper < Fraction(-236654, 10**8)
    assert remainder / number_coefficient < Fraction(3, 10**21)

    # Convolution with a common positive unit-mass mollifier preserves the
    # signed moments. Bound the changes using x<2 and the mean value theorem.
    radius = Fraction(1, 10**5)
    assert max_x + radius < 2
    smoothed_numerator_upper = (
        numerator_approximation + remainder + 96 * radius * signed_absolute_mass
    )
    smoothed_number_error = 32 * radius * 6 * mass
    assert number_coefficient > smoothed_number_error
    assert smoothed_numerator_upper < -(number_coefficient + smoothed_number_error) / 500


def gaussian_product(left, right):
    real, imag = left
    other_real, other_imag = right
    return real * other_real - imag * other_imag, real * other_imag + imag * other_real


def check_pair_commutator():
    # Compress the pair block to vacuum and one pair. Intermediate states
    # outside this compression cannot contribute to its (1,0) commutator entry.
    for number_left, number_right in ((Fraction(7, 3), Fraction(5, 2)), (Fraction(4), Fraction(4))):
        left_pair = (Fraction(1, 7), Fraction(-2, 5))
        right_pair = (Fraction(-2, 3), Fraction(4, 9))
        zero = (0, 0)
        left = ((zero, (left_pair[0], -left_pair[1])), (left_pair, (2 * number_left, 0)))
        right = ((zero, (right_pair[0], -right_pair[1])), (right_pair, (2 * number_right, 0)))
        forward = [gaussian_product(left[1][j], right[j][0]) for j in range(2)]
        reverse = [gaussian_product(right[1][j], left[j][0]) for j in range(2)]
        entry = tuple(
            sum(term[component] for term in forward) - sum(term[component] for term in reverse)
            for component in range(2)
        )
        expected = tuple(2 * (number_left * b - number_right * a) for a, b in zip(left_pair, right_pair))
        assert entry == expected and entry != zero


def check_lattice_samples():
    for length in (1, 2, 4, 8, 16, 32):
        squared_samples = {
            n**2 + q**2
            for n in range(length**2, 2 * length**2)
            for q in range(1, length + 1)
        }
        assert len(squared_samples) == length**3
        assert max(squared_samples) < (2 * length**2) ** 2


if __name__ == '__main__':
    check_window_witness()
    check_pair_commutator()
    check_lattice_samples()
    print('five exact material matches, nonzero smoothed radiation witness, and lattice samples verified')
