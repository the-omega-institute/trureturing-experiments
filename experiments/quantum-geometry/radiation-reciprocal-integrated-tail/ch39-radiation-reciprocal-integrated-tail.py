#!/usr/bin/env python3
"""Replay the compact-distribution moment and stress identities over Q."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial
from pathlib import Path


def derivative_atom_moment(location, order, power):
    """Pair the derivative of a delta mass with a monomial."""
    if power < order:
        return 0
    coefficient = factorial(power) // factorial(power - order)
    return (-1) ** order * coefficient * location ** (power - order)


def moment(atoms, power):
    return sum(
        weight * derivative_atom_moment(location, order, power)
        for location, order, weight in atoms
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("background", type=Path)
    parser.add_argument("vacuum_trace", type=Path)
    parser.add_argument("joint", type=Path)
    inputs = parser.parse_args()
    for path, digest in (
        (inputs.background, "88ba9aa8a06d0501f0456188ce3a2eb782edfc58817ad754180c10dfa8f47d62"),
        (inputs.vacuum_trace, "e349ad67e78af6e31b496d2002f7ac745272ba281497e57e9b0512c1d70d42f9"),
        (inputs.joint, "5e80d7f5fce9db61c730c3bccd93f8ed106bd4617d6382dc915e3b00317b094d"),
    ):
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected source version: {path}")

    gamma = Fraction(2, 5)
    atoms = ((Fraction(3, 2), Fraction(2)), (Fraction(-1, 2), Fraction(-1)))
    cubic = [(location, 3, 8 * gamma * weight) for location, weight in atoms]
    coefficients = [moment(cubic, n) / 2 ** (n + 1) for n in range(12)]
    assert coefficients[:4] == [0, 0, 0, Fraction(-6, 5)]
    for m in range(9):
        fourth_power = sum(
            -48 * gamma * weight * comb(m + 3, 3) * location**m / 2 ** (m + 4)
            for location, weight in atoms
        )
        assert coefficients[m + 3] == fourth_power, (m, fourth_power)

    # The imaginary part of a direct amplitude makes a detectable tail.
    direct = [(Fraction(1), 1, Fraction(3))]
    combined = direct + cubic
    assert [moment(combined, n) / 2 ** (n + 1) for n in range(4)] == [
        0, Fraction(-3, 4), Fraction(-3, 4), Fraction(-141, 80)
    ]

    # Differentiation in t sends the monomial t^-n to -n*t^(-n-1).
    wick = [Fraction(7, 3)] + [
        moment(combined, n) / 2 ** (n + 1) for n in range(12)
    ]
    first = {n + 1: -n * coefficient for n, coefficient in enumerate(wick)}
    second = {n + 1: -n * coefficient for n, coefficient in first.items()}
    for n, coefficient in enumerate(wick):
        energy = (coefficient - first[n + 1]) / 2
        trace = (second[n + 2] - 2 * first[n + 1] + 2 * coefficient) / 2
        assert energy == (n + 1) * coefficient / 2
        assert trace == (n + 1) * (n + 2) * coefficient / 2

    print("Cubic term begins at t^-4 with coefficient -6/5 on the fixture.")
    print("The Cauchy moments, parity sensitivity and stress multipliers agree.")


if __name__ == "__main__":
    main()
