#!/usr/bin/env python3
"""Finite checks of the endpoint phase-arc upper and lower bounds."""

import argparse
from cmath import exp
from hashlib import sha256
from itertools import product
from math import cos, exp as real_exp, isclose, pi, sin, sqrt
from pathlib import Path


def phase_bound_checks():
    count = 0
    for arc, weight in product((0.01, 0.2, 0.8, 2.5), (0.2, 0.5, 0.8)):
        overlap = weight + (1 - weight) * exp(1j * arc)
        trace_distance = sqrt(max(0.0, 1 - abs(overlap)**2))
        assert trace_distance <= sin(arc / 2) + 1e-13
        if weight == 0.5:
            assert isclose(trace_distance, sin(arc / 2), abs_tol=1e-13)

        # The traceless difference of the two conditional qubit states
        # has off-diagonal (1 - exp(i*arc)) / 2 times the carrier phase.
        for carrier in (-1.3, 0.0, 8.2):
            off_diagonal = exp(1j * carrier) * (1 - exp(1j * arc)) / 2
            assert isclose(abs(off_diagonal), sin(arc / 2), abs_tol=1e-13)
            count += 1
        count += 1
    return count


def scalar_fringe_checks():
    count = 0
    # A Gaussian envelope provides an integrable model for the
    # periodic-averaging step. The proof in the README uses compact
    # charge support for the actual two-packet witnesses.
    steps = 24000
    width = 14 / steps
    for frequency, phase_offset in product((10.0, 24.0, 70.0), (0.1, 0.8, 1.9)):
        averaged = 0.0
        distance = 0.0
        for index in range(steps):
            y = -7 + (index + 0.5) * width
            density = real_exp(-y*y) / sqrt(pi)
            angle = frequency * y
            distance += density * abs(cos(angle + phase_offset) - cos(angle)) * width / 2
            averaged += density * abs(sin(angle + phase_offset / 2)) * width
        assert isclose(averaged, 2/pi, rel_tol=8e-4)
        assert isclose(distance, averaged * sin(phase_offset / 2), rel_tol=1e-12)
        count += 2
    return count


def square_wave_checks():
    steps = 8192
    previous = 0.0
    count = 0
    for highest in (7, 31, 127):
        odd_modes = range(1, highest + 1, 2)
        coefficients = [(mode, 4 / (pi * mode)) for mode in odd_modes]
        analytic_norm = sqrt(sum(coefficient**2 for _, coefficient in coefficients))
        mean = 0.0
        for index in range(steps):
            angle = 2 * pi * (index + 0.5) / steps
            partial = sum(coefficient * sin(mode * angle) for mode, coefficient in coefficients)
            mean += abs(partial) / (analytic_norm * steps)
        assert previous < mean <= 1 / sqrt(2) + 1e-12
        previous = mean
        count += 1
    assert abs(previous - 1 / sqrt(2)) < 0.004
    return count + 1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-volume-scalar-endpoint-readout" / "README.md"
    expected = "3f2e6e6cfddd1e7953e97c4a107b4aac1e329514efe4bc9c5761cc76a2845d72"
    assert sha256(source.read_bytes()).hexdigest() == expected
    print("Pinned source verified: 1")
    count = phase_bound_checks() + scalar_fringe_checks() + square_wave_checks()
    print(f"{count} numerical fixtures passed")


if __name__ == "__main__":
    main()
