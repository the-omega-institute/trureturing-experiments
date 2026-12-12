#!/usr/bin/env python3
"""Replay the separated-array intensity and interference calculations."""

from collections import Counter
from fractions import Fraction


def ordered_displacements(positions):
    return Counter(left - right for left in positions for right in positions)


def center(positions):
    mean = Fraction(sum(positions), len(positions))
    return [position - mean for position in positions]


def quarter_phase_factor(positions, quarter_phase):
    # All centered positions have denominator dividing three. Exponents of i
    # encode the factor at a phase of quarter_phase * 3π/2 per unit position.
    return sum(1j ** (int(3 * position) * quarter_phase % 4) for position in positions)


def squared_magnitude(value):
    return value.real**2 + value.imag**2


def main():
    first = center((0, 1, 4, 10, 12, 17))
    second = center((0, 1, 8, 11, 13, 17))
    displacements = ordered_displacements(first)
    assert sum(displacements.values()) == 36 and displacements[0] == 6
    assert displacements == ordered_displacements(second)
    cubic_sums = [sum(position**3 for position in array) for array in (first, second)]
    assert cubic_sums == [Fraction(3046, 9), Fraction(-1814, 9)]
    assert abs(cubic_sums[0]) != abs(cubic_sums[1])

    factors = [[quarter_phase_factor(array, phase) for phase in (1, 2)] for array in (first, second)]
    assert factors == [[-2 + 2j, 2], [-2 - 2j, 2]]
    intensities = [[squared_magnitude(value) for value in array] for array in factors]
    assert intensities[0] == intensities[1] == [8, 4]
    recombined = [squared_magnitude(one + 1j * two) for one, two in factors]
    assert recombined == [20, 4]
    print("The two arrays agree on 36 displacements and differ in absolute centered cubic moment.")
    print("At two sample phases the individual intensities agree, while interference gives 20 and 4.")


if __name__ == "__main__":
    main()
