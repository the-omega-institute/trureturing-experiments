#!/usr/bin/env python3
"""Replay the polynomial tensor projector and null modulation."""

from fractions import Fraction
from itertools import product


POLARIZATION = ((1, 0, 0), (0, -1, 0), (0, 0, 0))


def tensor_symbol(q):
    length_sq = sum(value**2 for value in q)
    d = [[q[i] * q[j] - ((i == j) * length_sq) for j in range(3)] for i in range(3)]
    contraction = d[0][0] - d[1][1]
    return [[d[i][0] * d[j][0] - d[i][1] * d[j][1] - Fraction(d[i][j] * contraction, 2)
             for j in range(3)] for i in range(3)]


def main():
    for q in product(range(-2, 3), repeat=3):
        symbol = tensor_symbol(q)
        assert sum(symbol[i][i] for i in range(3)) == 0
        assert all(sum(q[i] * symbol[i][j] for i in range(3)) == 0 for j in range(3))
        assert all(symbol[i][j] == symbol[j][i] for i, j in product(range(3), repeat=2))
    assert tensor_symbol((0, 0, 1)) == [list(row) for row in POLARIZATION]
    print("At 125 rational momenta the differential symbol is exactly transverse and trace-free.")

    for frequency in map(Fraction, (10, 100, 1000)):
        temporal = frequency + 1
        spatial = (1, 2, frequency)
        tensor = tensor_symbol(spatial)
        metric = tensor[0][0] / frequency**6
        wave_invariant = sum(value**2 for value in spatial) - temporal**2
        assert abs(frequency**2 * metric - 1) <= 5 / frequency
        assert abs(wave_invariant * metric) <= 3 / frequency
        curvature_scale = temporal**2 * metric / 2
        assert abs(curvature_scale - Fraction(1, 2)) <= 2 / frequency
    print("The shifted carrier has an inverse-frequency wave residual and nonzero limiting curvature scale.")


if __name__ == "__main__":
    main()
