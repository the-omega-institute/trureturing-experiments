#!/usr/bin/env python3
"""Replay the ordered displacement and quadratic readout identities."""

from collections import Counter
from fractions import Fraction


FIRST = (0, 1, 4, 10, 12, 17)
SECOND = (0, 1, 8, 11, 13, 17)


def displacements(locations):
    return Counter(right - left for left in locations for right in locations)


def kernel(displacement):
    return Fraction(displacement + 3, 1 + displacement**4)


def readout(locations):
    single_center = Fraction(17, 11)
    return len(locations) * single_center + sum(
        kernel(right - left) for left in locations for right in locations
    )


def main():
    positive = (*range(1, 14), 16, 17)
    expected = Counter({0: 6, **{value: 1 for value in (*positive, *(-n for n in positive))}})
    assert displacements(FIRST) == displacements(SECOND) == expected
    assert FIRST != SECOND
    assert tuple(17 - location for location in reversed(FIRST)) != SECOND

    assert readout(FIRST) == readout(SECOND)
    perturbed = (*SECOND[:-2], 14, SECOND[-1])
    assert displacements(perturbed) != expected
    assert readout(perturbed) != readout(SECOND)

    print("36 ordered displacements agree for the noncongruent pair.")
    print("The exact quadratic reading agrees and detects the altered configuration.")


if __name__ == "__main__":
    main()
