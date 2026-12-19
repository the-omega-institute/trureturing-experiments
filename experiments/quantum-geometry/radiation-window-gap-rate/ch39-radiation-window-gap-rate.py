#!/usr/bin/env python3
"""Check the gap-deficit coefficient using the first Dirichlet profile."""

import argparse
from hashlib import sha256
from math import cos, cosh, isclose, pi, sin
from pathlib import Path


def sine_deficit(length):
    """Return the scaled Rayleigh deficit after logarithmic dilation."""
    # The normalized sine autocorrelation on [0,1] is
    # (1-v)cos(pi*v)+sin(pi*v)/pi for 0<=v<=1, and zero beyond.
    # The convolution integral beyond s=64 is below 1e-14.
    step = 1 / 128
    cells = 64 * 128
    samples = []
    for index in range(cells + 1):
        distance = index * step
        v = distance / length
        correlation = (1 - v) * cos(pi * v) + sin(pi * v) / pi if v < 1 else 0.0
        samples.append(length**2 * (1 - correlation) / (pi * cosh(distance / 2)))
    return step * (
        samples[0] + samples[-1]
        + 4 * sum(samples[1:-1:2]) + 2 * sum(samples[2:-1:2])
    ) / 3


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-separated-window-commutator": "feb1515f0ec3cca8ea27463e8420b6fa3e2eb81ea4b46d617e16797b6ceaa7c9",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    target = pi**4 / 2
    lengths = (16, 32, 64, 128, 256, 512, 1024)
    coefficients = [sine_deficit(length) for length in lengths]
    assert all(0 < first < second < target
               for first, second in zip(coefficients, coefficients[1:]))
    assert isclose(coefficients[-1], target, rel_tol=0.005), (coefficients[-1], target)
    for length, value in zip(lengths, coefficients):
        print(f"log width {length:3d}: scaled deficit {value:.8f}")
    print(f"Seven Dirichlet-profile fixtures passed (limit {target:.8f})")


if __name__ == "__main__":
    main()
