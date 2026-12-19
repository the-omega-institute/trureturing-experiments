#!/usr/bin/env python3
"""Check the correction's signed interference and a separated-window matrix."""

import cmath
from fractions import Fraction
import math


def check_signed_phase_factor():
    weights = (-1, 3, -3, 1)
    step = Fraction(3, 8)
    couplings = [Fraction(1, 11) + index * step for index in range(4)]
    reference = Fraction(2, 5)
    rows = list(zip(weights, couplings))
    for power in range(3):
        assert sum(weight * alpha**power for weight, alpha in rows) == 0
    cubic = sum(weight * alpha**3 for weight, alpha in rows)
    interference = sum(weight * (alpha - reference) * (1 - 2 * alpha)**2
                       for weight, alpha in rows)
    assert interference == 4 * cubic == 24 * step**3
    print(f"signed phase interference {interference}")


def simpson_grid(upper, steps):
    spacing = upper / steps
    for index in range(steps + 1):
        factor = 1 if index in (0, steps) else (4 if index % 2 else 2)
        yield index * spacing, factor * spacing / 3


def bump(x):
    return math.exp(4 - 1 / (x * (1 - x))) if 0 < x < 1 else 0.0


def window_matrix(offset, space_steps, frequency_limit, frequency_steps):
    grid = [(x, measure * bump(x), math.exp(-6 * x))
            for x, measure in simpson_grid(1, space_steps)]
    diagonal = 0.0
    for root, measure in simpson_grid(math.sqrt(frequency_limit), frequency_steps):
        # lambda = root**2 removes the square-root endpoint in the integral.
        plane_wave = [(weight * cmath.exp(-1j * root**2 * x), multiplier)
                      for x, weight, multiplier in grid]
        transform = sum(value for value, _ in plane_wave)
        weighted = sum(value * multiplier for value, multiplier in plane_wave)
        diagonal += measure * 2 * root**2 * (transform.conjugate() * weighted).imag

    shift = math.exp(-6 * offset)
    separated_integral = sum(
        left * right * (shift * wy - wx) / (offset + y - x)**1.5
        for x, left, wx in grid for y, right, wy in grid
    )
    cross = math.gamma(1.5) * cmath.exp(-3j * math.pi / 4) * separated_integral / (2j)
    return diagonal, shift * diagonal, cross


def check_window_signs():
    coarse = window_matrix(4, 128, 128, 768)
    diagonal, translated, cross = window_matrix(4, 256, 256, 3072)
    assert abs(diagonal - coarse[0]) < 1e-6
    assert abs(cross - coarse[2]) < 1e-10
    determinant = diagonal * translated - abs(cross)**2
    assert determinant < -1e-8
    largest = (diagonal + translated + math.hypot(diagonal - translated, 2 * abs(cross))) / 2
    smallest = determinant / largest
    assert smallest < 0 < largest
    print(f"separated-window eigenvalues {smallest:.10g}, {largest:.10g}")


if __name__ == "__main__":
    check_signed_phase_factor()
    check_window_signs()
