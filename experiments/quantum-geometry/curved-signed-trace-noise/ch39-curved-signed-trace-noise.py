#!/usr/bin/env python3
"""Replay the trace form on a compact bump and its translated copy."""

import cmath
import math


def simpson_grid(upper, intervals):
    step = upper / intervals
    for index in range(intervals + 1):
        factor = 1 if index in (0, intervals) else (4 if index % 2 else 2)
        yield step * index, step * factor / 3


def bump(x):
    return math.exp(4 - 1 / (x * (1 - x))) if 0 < x < 1 else 0.0


def trace_matrix(offset, space_steps, frequency_limit, frequency_steps):
    window = [(x, factor * bump(x), math.exp(-2 * x))
              for x, factor in simpson_grid(1, space_steps)]
    diagonal = 0.0
    for frequency, factor in simpson_grid(frequency_limit, frequency_steps):
        phases = [(value * cmath.exp(-1j * frequency * x), w)
                  for x, value, w in window]
        transform = sum(value for value, _ in phases)
        weighted = sum(value * w for value, w in phases)
        diagonal += factor * math.sqrt(frequency) * (
            transform.conjugate() * (-2 * frequency + 3j) * weighted
        ).real

    shift = math.exp(-2 * offset)
    k1 = math.gamma(1.5) * cmath.exp(-3j * math.pi / 4)
    k3 = math.gamma(2.5) * cmath.exp(-5j * math.pi / 4)
    cross = 0j
    for x, left, wx in window:
        for y, right, wy in window:
            gap = offset + y - x
            wy *= shift
            cross += left * right * (
                -(wx + wy) * k3 / gap**2.5 + 1.5j * (wy - wx) * k1 / gap**1.5
            )
    return diagonal, shift * diagonal, cross


def main():
    offset = 8.0
    coarse = trace_matrix(offset, 128, 96, 1536)
    first, second, cross = trace_matrix(offset, 256, 192, 6144)
    determinant = first * second - abs(cross)**2
    assert abs(first - coarse[0]) < 1e-5
    assert abs(cross - coarse[2]) < 1e-9
    assert determinant < -1e-7
    smallest = (first + second - math.hypot(first - second, 2 * abs(cross))) / 2
    largest = determinant / smallest
    print(f"trace matrix determinant {determinant:.10g}")
    print(f"trace form eigenvalues {smallest:.10g}, {largest:.10g}")
    assert smallest < 0 < largest


if __name__ == "__main__":
    main()
