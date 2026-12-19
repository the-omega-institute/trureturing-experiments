#!/usr/bin/env python3
"""Replay the two-window matrix of the half-line weighted Fourier form."""

import cmath
import math


def bump(x):
    if 0 < x < 1:
        return math.exp(4 - 1 / (x * (1 - x)))
    return 0.0


def simpson_grid(upper, intervals):
    step = upper / intervals
    for index in range(intervals + 1):
        weight = 4 if index % 2 else 2
        if index in (0, intervals):
            weight = 1
        yield step * index, step * weight / 3


def matrix(separation, spatial_steps, frequency_limit, frequency_steps):
    grid = [(x, weight * bump(x), math.exp(-6 * x))
            for x, weight in simpson_grid(1, spatial_steps)]
    diagonal = 0.0
    for frequency, weight in simpson_grid(frequency_limit, frequency_steps):
        phases = [(value * cmath.exp(-1j * frequency * x), multiplier)
                  for x, value, multiplier in grid]
        fourier = sum(value for value, _ in phases)
        weighted = sum(value * multiplier for value, multiplier in phases)
        diagonal += weight * frequency**2.5 * (fourier.conjugate() * weighted).imag

    # Disjoint supports permit a direct quadrature of the Abel-regularized
    # off-diagonal kernel, independent of the diagonal Fourier quadrature.
    shift = math.exp(-6 * separation)
    cross_integral = sum(
        left * right * (shift * wy - wx) / (separation + y - x)**3.5
        for x, left, wx in grid for y, right, wy in grid
    )
    cross = math.gamma(3.5) * cmath.exp(-1j * 7 * math.pi / 4) * cross_integral / (2j)
    second_diagonal = shift * diagonal
    determinant = diagonal * second_diagonal - abs(cross)**2
    return diagonal, second_diagonal, cross, determinant


def main():
    separation = 4.0
    coarse = matrix(separation, 128, 96, 384)
    diagonal, second, cross, determinant = matrix(separation, 256, 192, 1536)
    assert abs(diagonal - coarse[0]) < 3e-6
    assert abs(cross - coarse[2]) < 1e-10
    assert determinant < -1e-10
    trace = diagonal + second
    # Evaluate the negative eigenvalue without subtracting nearly equal terms.
    largest = (trace + math.hypot(diagonal - second, 2 * abs(cross))) / 2
    smallest = determinant / largest
    assert smallest < -1e-9 < largest
    print(f"off-diagonal magnitude {abs(cross):.9g}")
    print(f"determinant {determinant:.9g}")
    print(f"eigenvalues {smallest:.9g}, {largest:.9g}")


if __name__ == "__main__":
    main()
