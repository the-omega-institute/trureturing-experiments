#!/usr/bin/env python3
"""Replay uniform time-lattice shifts and characteristic-function convolution."""

from collections import defaultdict
from fractions import Fraction


def circular_distance(left, right):
    difference = (left - right) % 1
    return min(difference, 1 - difference)


def check_lattices():
    shifts = [Fraction(0), Fraction(1, 3), Fraction(2, 3)]
    gap = Fraction(1, 7)
    for point in range(420):
        root = Fraction(point, 420)
        admissible = [shift for shift in shifts if all(
            circular_distance(shift, sign * root) >= gap for sign in (-1, 1)
        )]
        assert admissible
        for index in range(-3, 4):
            frequency = index + admissible[0]
            assert abs(root**2 - frequency**2)**2 >= gap**4
    print("The three shifted lattices avoid both roots uniformly at 420 rational wave numbers.")


def check_convolution():
    probability = {-1: Fraction(1, 4), 0: Fraction(1, 2), 1: Fraction(1, 4)}
    power = {0: Fraction(1)}
    for count in range(1, 10):
        convolved = defaultdict(Fraction)
        for old, weight in power.items():
            for point, mass in probability.items():
                convolved[old + point] += weight * mass
        power = convolved
        assert set(power) == set(range(-count, count + 1))
        assert sum(power.values()) == 1
        real_part = sum(weight * (1, 0, -1, 0)[point % 4] for point, weight in power.items())
        imaginary_part = sum(weight * (0, 1, 0, -1)[point % 4] for point, weight in power.items())
        assert real_part == Fraction(1, 2)**count
        assert imaginary_part == 0
        assert all(abs(Fraction(point, count)) <= 1 for point in power)
    print("Convolution powers preserve the support of the average and give attenuation 2^-n at the sample phase.")


if __name__ == "__main__":
    check_lattices()
    check_convolution()
