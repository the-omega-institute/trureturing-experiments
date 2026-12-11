#!/usr/bin/env python3
"""Replay the affine momentum correction and the coherent stress witness."""

import argparse
from hashlib import sha256
from math import cos, isclose, sin, sqrt
from pathlib import Path


def mode(t, k, endpoint_field, endpoint_momentum):
    # For a=sqrt(t), the conformal mode a*phi is an ordinary plane oscillator.
    eta = 2 * sqrt(t)
    value = endpoint_field * sin(k * eta) / (2 * k) - 2 * endpoint_momentum * cos(k * eta)
    derivative = endpoint_field * cos(k * eta) / 2 + 2 * k * endpoint_momentum * sin(k * eta)
    phi = 2 * value / eta
    momentum = (eta * derivative - value) / 2
    return phi, momentum


def check_transfer():
    for k in (1, 2, 4):
        for t in (2.0**-19, 2.0**-22):
            first = mode(t, k, 1, 0)
            second = mode(t, k, 0, 1)
            assert isclose(first[0] * second[1] - first[1] * second[0], 1, rel_tol=1e-12)
            phi, momentum = mode(t, k, 0.3, -0.4)
            clock = -2 / sqrt(t)
            integrated_clock = -2 * t
            assert abs(phi - (0.3 - 0.4 * clock)) < 10 * k**2 * sqrt(t)
            assert abs(momentum - (-0.4 + integrated_clock * k**2 * 0.4)) < k**4 * t**1.5
    print("Six mode transfer and Wronskian fixtures passed")


def check_coherent_witness():
    for k in (1, 3):
        for t in (2.0**-16, 2.0**-20):
            a = sqrt(t)
            phi, momentum = mode(t, k, 0, 1)
            kinetic = momentum**2 / (4 * a**6)
            spatial = (k * phi / a)**2 / 4
            removed_stiff = 1 / (4 * a**6)
            g = 4 / t**2
            energy = (kinetic + spatial - removed_stiff) / g
            transverse_pressure = (kinetic - spatial - removed_stiff) / g
            assert isclose(energy, k**2 / 2, rel_tol=1e-3)
            assert abs(transverse_pressure) < k**2 / 1000
    print("Four coherent energy and pressure fixtures passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-profile-response": "1d1860cc5380c4be1a6a02d2c560673aae3d22a8f468a6986e9c82d9bd2a0749",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    check_transfer()
    check_coherent_witness()


if __name__ == "__main__":
    main()
