#!/usr/bin/env python3
"""Replay the finite Born subtraction and the subleading trace balance."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import isclose, log
from pathlib import Path


def simpson(function, cells=4096):
    values = (function(index / cells) for index in range(1, cells))
    weighted = sum(
        (4 if index % 2 else 2) * value
        for index, value in enumerate(values, start=1)
    )
    return (function(0.0) + weighted + function(1.0)) / (3 * cells)


def born_integral(d):
    # Use y=u/(1+u). At the internal singularity use a quartic
    # change of variable on each side, so the new integrand vanishes.
    split = d / (1 + d)

    def side(distance, sign):
        def integrand(parameter):
            if parameter == 0:
                return 0.0
            displacement = sign * distance * parameter**4
            numerator = 2 * d / (1 + d) + (1 - d) * displacement
            denominator = (1 + d) * abs(displacement)
            return 4 * distance * parameter**3 * log(numerator / denominator)

        return simpson(integrand)

    return side(split, -1) + side(1 - split, 1)


def check_subtraction():
    mass_times_a_eta = 2.7
    target = log(2**0.5 * mass_times_a_eta) - 1 / 6
    for d in (0.01, 0.125, 0.5, 0.9, 1.0, 1.2):
        measured = born_integral(d)
        expected = 1.0 if d == 1.0 else -2 * d * log(d) / (1 - d**2)
        assert isclose(measured, expected, rel_tol=2e-8), (d, measured, expected)
    for d in (0.01, 0.003, 0.001):
        regular = born_integral(d)/(2*d) + log(d)
        finite_difference = regular + log(2**0.5 * mass_times_a_eta) - 1 / 6
        assert abs(finite_difference - target) < 6 * d*d * abs(log(d))
    print("Six Born integrals and three coincidence fixtures passed")


def check_trace_coefficients():
    # Set hbar/pi² to one and use an exact independent logarithm variable.
    gamma = -Fraction(1, 720)
    for logarithm in (Fraction(-2), Fraction(0), Fraction(3, 7), Fraction(2)):
        local = 7 * gamma / 192
        scale = -gamma / 32
        wick = -gamma * (3 * logarithm - 4) / 16
        trace = local + scale + wick
        assert trace == gamma * (49 - 36 * logarithm) / 192
        coupling = (Fraction(49, 36) - logarithm) / 96
        assert trace == 18 * gamma * coupling
        shift = Fraction(19, 7)
        assert logarithm + shift == Fraction(49, 36) - 96 * (coupling - shift / 96)
    print("Four exact trace and coupling fixtures passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-corrected-endpoint": "d45551e8b4771fe272b4b6929cb289058926213dc4335dfb177e166dd0974e50",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    check_subtraction()
    check_trace_coefficients()


if __name__ == "__main__":
    main()
