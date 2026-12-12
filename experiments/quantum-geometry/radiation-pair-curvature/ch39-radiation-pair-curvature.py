#!/usr/bin/env python3
"""Replay rest-frame curvature, improved stress and pair angular moments."""

from fractions import Fraction
from itertools import product


SIGN = (-1, 1, 1, 1)


def improved_stress(p, k):
    total = [a + b for a, b in zip(p, k)]
    inner = sum(sign * a * b for sign, a, b in zip(SIGN, p, k))
    total_sq = sum(sign * value**2 for sign, value in zip(SIGN, total))
    return [
        [
            -Fraction(p[i] * k[j] + p[j] * k[i], 2)
            + (Fraction(SIGN[i] * inner, 2) if i == j else 0)
            + Fraction(total[i] * total[j] - (SIGN[i] * total_sq if i == j else 0), 6)
            for j in range(4)
        ]
        for i in range(4)
    ]


def electric_weyl(rest_riemann):
    ricci00 = sum(rest_riemann[i][i] for i in range(3))
    scalar = -2 * ricci00
    schouten00 = (ricci00 + scalar / 6) / 2
    return [
        [
            rest_riemann[i][j] + (-rest_riemann[i][j] - (scalar / 6 if i == j else 0)) / 2
            - (schouten00 if i == j else 0)
            for j in range(3)
        ]
        for i in range(3)
    ]


def angular_rule():
    for index in range(3):
        axis = tuple(int(index == coordinate) for coordinate in range(3))
        yield Fraction(2, 15), axis, 1
    for corner in product((-1, 1), repeat=3):
        yield Fraction(3, 40), corner, 3


def main():
    mass = 4
    spatial_metric = [
        [Fraction(7), Fraction(-2), Fraction(2, 3)],
        [Fraction(-2), Fraction(-1), Fraction(5, 2)],
        [Fraction(2, 3), Fraction(5, 2), Fraction(3)],
    ]
    spatial_trace = sum(spatial_metric[i][i] for i in range(3))
    electric = electric_weyl([[mass**2 * value / 2 for value in row] for row in spatial_metric])
    assert electric == [
        [
            mass**2 * (spatial_metric[i][j] - (spatial_trace / 3 if i == j else 0)) / 4
            for j in range(3)
        ]
        for i in range(3)
    ]
    assert sum(electric[i][i] for i in range(3)) == 0

    for direction in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        p = (-mass // 2, *(mass // 2 * n for n in direction))
        k = (-mass // 2, *(-mass // 2 * n for n in direction))
        stress = improved_stress(p, k)
        assert all(row[0] == 0 for row in stress) and all(value == 0 for value in stress[0])
        assert sum(SIGN[i] * stress[i][i] for i in range(4)) == 0
        contracted = sum(stress[i+1][j+1] * spatial_metric[i][j]
                         for i, j in product(range(3), repeat=2))
        assert contracted == sum(direction[i] * direction[j] * electric[i][j]
                                 for i, j in product(range(3), repeat=2))

    rule = list(angular_rule())
    assert sum(weight for weight, _, _ in rule) == 1
    for i, j, k, ell in product(range(3), repeat=4):
        moment = sum(weight * Fraction(n[i] * n[j] * n[k] * n[ell], squared_length**2)
                     for weight, n, squared_length in rule)
        assert moment == Fraction((i == j) * (k == ell) + (i == k) * (j == ell)
                                  + (i == ell) * (j == k), 15)

    monopole = Fraction(-3, 7)
    energy = 0
    for weight, n, squared_length in rule:
        quadrupole = sum(n[i] * n[j] * electric[i][j] / squared_length
                         for i, j in product(range(3), repeat=2))
        energy += weight * (monopole + quadrupole)**2
    frobenius_sq = sum(value**2 for row in electric for value in row)
    assert energy == monopole**2 + Fraction(2, 15) * frobenius_sq
    print("Improved stress and the electric Weyl block give the same quadrupole.")
    print("All 81 fourth moments agree and the monopole is orthogonal to the quadrupole.")


if __name__ == "__main__":
    main()
