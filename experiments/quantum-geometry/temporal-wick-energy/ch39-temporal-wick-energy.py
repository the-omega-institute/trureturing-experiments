#!/usr/bin/env python3
"""Exact relative squeeze, ordering scalar and cubic shell controls."""

from fractions import Fraction
from math import comb


def oscillator(canonical_factor, shear, weight):
    # In the first ground, s1=1 and mu1=0. Set s2=canonical_factor**2.
    second_width = canonical_factor**2
    beta_real = (1 - second_width) / (2 * canonical_factor)
    beta_imag = shear / (2 * canonical_factor)
    alpha_real = (1 + second_width) / (2 * canonical_factor)
    alpha_imag = -beta_imag
    occupation = beta_real**2 + beta_imag**2
    assert alpha_real**2 + alpha_imag**2 - occupation == 1

    frequency = weight * second_width
    vacuum_expectation = Fraction(weight, 2) * (1 + shear**2 + second_width**2)
    scalar = frequency - vacuum_expectation
    assert scalar == -2 * frequency * occupation
    assert scalar < 0
    variance = (2 * frequency) ** 2 * 2 * occupation * (1 + occupation)
    return occupation, -scalar, variance


def check_rates(degree):
    # The controlled real oscillator in shell n has weight n^6, with n^2 copies.
    for radius in (4, 8, 16, 32):
        occupation_total, energy_total, variance_total = Fraction(0), Fraction(0), Fraction(0)
        for n in range(radius, 2 * radius):
            gap = Fraction(1, n ** (2 * degree))
            occupation, energy, variance = oscillator(1 + gap, gap / 3, n**6)
            assert gap**2 / 4 <= occupation <= 3 * gap**2
            occupation_total += n**2 * occupation
            energy_total += n**2 * energy
            variance_total += n**2 * variance

        count_power, energy_power, variance_power = 3 - 4 * degree, 9 - 4 * degree, 15 - 4 * degree
        base = Fraction(radius)
        assert base**count_power / 256 <= occupation_total <= 64 * base**count_power
        assert base**energy_power <= energy_total <= 1536 * base**energy_power
        assert base**variance_power <= variance_total <= 3_200_000 * base**variance_power


def check_squeezed_number_measure():
    # A rational tanh(r)=3/5 gives a rational vacuum probability 1/cosh(r)=4/5.
    tanh_squared = Fraction(9, 25)
    expectation = tanh_squared / (1 - tanh_squared)
    variance = 2 * expectation * (1 + expectation)
    total, first, second = Fraction(0), Fraction(0), Fraction(0)
    for j in range(1 + 48):
        probability = Fraction(4, 5) * Fraction(comb(2 * j, j), 4**j) * tanh_squared**j
        total += probability
        first += 2 * j * probability
        second += (2 * j) ** 2 * probability
    tolerance = Fraction(1, 10**15)
    assert 0 < 1 - total < tolerance
    assert 0 < expectation - first < tolerance
    assert 0 < variance + expectation**2 - second < tolerance


if __name__ == '__main__':
    for mismatch_degree in (0, 1, 2):
        check_rates(mismatch_degree)
    check_squeezed_number_measure()
    print('exact relative squeeze, ground-energy powers and number-law controls verified')
