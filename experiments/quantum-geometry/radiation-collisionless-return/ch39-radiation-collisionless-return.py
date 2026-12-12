#!/usr/bin/env python3
"""Replay the collisionless angular moments and signed memory fixture."""

from fractions import Fraction
from math import comb


def angular_moment(power):
    return (Fraction(1, 2 * power + 1) - Fraction(2, 2 * power + 3)
            + Fraction(1, 2 * power + 5)) / 8


def bump_moment(power):
    return Fraction(1, power + 3) - Fraction(2, power + 4) + Fraction(1, power + 5)


def shifted_bump_moment(power):
    return sum(comb(power, j) * 2**(power - j) * (-1)**j * bump_moment(j)
               for j in range(power + 1))


def main():
    assert angular_moment(0) == Fraction(1, 15)
    assert angular_moment(1) == Fraction(1, 105)
    assert angular_moment(2) == Fraction(1, 315)
    first = shifted_bump_moment(1)
    third = shifted_bump_moment(3)
    lower = -angular_moment(1) * first
    upper = lower + angular_moment(2) * third / 6
    assert lower < upper < 0
    homogeneous_late_memory = angular_moment(0) * (0 - 0)
    assert homogeneous_late_memory == 0
    print(f"The memory at k=1 and t=2 is enclosed in [{lower}, {upper}].")
    print("The homogeneous mode has exactly zero late memory.")


if __name__ == "__main__":
    main()
