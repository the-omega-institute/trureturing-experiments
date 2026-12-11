#!/usr/bin/env python3
"""Replay the constraint response and the species-dependent variance fractions."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import isclose, pi, sin
from pathlib import Path


def check_conserved_source(power, time, coupling):
    """Use a smooth power-law source and its conserving pressure."""
    source = time**power
    source_pressure = -(1 + Fraction(2 * power, 3)) * source
    hubble = 1 / (2 * time)

    # Integrate from t=1 with u(1)=0. Differentiate the two powers
    # directly to check the energy and spatial equations independently.
    factor = coupling / (3 * (power + 3))
    displacement = factor * (time**(power + 2) - time**-1)
    first = factor * ((power + 2) * time**(power + 1) + time**-2)
    second = factor * ((power + 2) * (power + 1) * time**power - 2 * time**-3)
    radiation_density_change = -12 * hubble**2 * displacement / coupling
    assert 6 * hubble * first == coupling * (radiation_density_change + source)
    assert -2 * second - 6 * hubble * first == coupling * (
        radiation_density_change / 3 + source_pressure
    )
    assert power * time**(power - 1) + 3 * hubble * (source + source_pressure) == 0
    print(f"power {power}, time {time}, constraint response {coupling * source}")


def check_fractions():
    for species_exponent, gap_exponent, expected in (
        (0, 3, .5), (1, 4, .5), (2, 3, 5 / 6 + 3**.5 / (4 * pi)),
        (3, 3, 1), (5, 3, 1),
    ):
        gamma = min(1, (3 + species_exponent) / (2 * gap_exponent))
        counted = 4096
        start = 1 - gamma
        integrated = gamma / counted * sum(
            2 * sin(pi * (start + gamma * (index + .5) / counted))**2
            for index in range(counted)
        )
        assert isclose(integrated, expected, abs_tol=5e-8)
        print(f"species exponent {species_exponent}, gap exponent {gap_exponent}, "
              f"variance fraction {integrated:.8f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-endpoint-window-variance":
            "02ba7ebc3fdb6494a1050853f7d9559fd72365612ee61ecd826a8aecff447c77",
        "radiation-window-sharp-weak-limit":
            "bb5873dd4c199fb42c230486970ae9beba5724d0261af95918e2b661fefabd02",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    for power in (-2, -1, 0, 1, 3):
        for time in (Fraction(1), Fraction(7, 3)):
            check_conserved_source(power, time, Fraction(5, 2))
    check_fractions()
    print("Fifteen conserved-source and species-fraction fixtures passed")


if __name__ == "__main__":
    main()
