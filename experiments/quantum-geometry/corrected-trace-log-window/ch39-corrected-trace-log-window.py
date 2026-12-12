#!/usr/bin/env python3
"""Replay the window growth estimate for a bounded-frequency phase model."""

from math import exp, log, pi, sin


def band_kernel(lag, radius):
    return sin(radius * lag) / (pi * lag) if lag else radius / pi


def phase_error(time, length, radius):
    # The scalar local frequency shift has derivative tau / time**2.
    true_kernel = band_kernel(length, radius)
    phase_shift = length**2 / (2 * time**2)
    return abs(true_kernel) * abs(2 * sin(phase_shift / 2))


def main():
    radius = 2
    rates = []
    for exponent in (8, 16, 32, 64):
        time = exp(exponent)
        length = log(time) / 2
        kernel_bound = radius / pi * length**2 / (2 * time**2)
        assert phase_error(time, length, radius) <= kernel_bound
        operator_error = length * kernel_bound
        assumed_flat_gap = exp(-2 * length)
        rates.append(operator_error / assumed_flat_gap)
        print(f"log(T)={exponent:2d}, operator bound / model gap = {rates[-1]:.9g}")
    assert all(right < left for left, right in zip(rates, rates[1:]))
    assert rates[-1] < 1e-20


if __name__ == "__main__":
    main()
