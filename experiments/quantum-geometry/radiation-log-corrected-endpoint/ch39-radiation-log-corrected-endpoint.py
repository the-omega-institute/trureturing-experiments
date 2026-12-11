#!/usr/bin/env python3
"""Check the leading radiation logarithm and its conserved stress coefficients."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path


def curvature_trace(logarithm, gamma):
    """Return t²R and t⁴□R for a=t^(1/2) logarithm^gamma."""
    inverse = 1 / logarithm
    hubble = Fraction(1, 2) - gamma * inverse
    coefficient = 6 * (2 * gamma**2 - gamma)
    curvature = -6 * gamma * inverse + coefficient * inverse**2
    curvature_log_derivative = -6 * gamma * inverse**2 + 2 * coefficient * inverse**3
    curvature_log_second = -12 * gamma * inverse**3 + 6 * coefficient * inverse**4
    first = -2 * curvature + curvature_log_derivative
    second = 6 * curvature - 5 * curvature_log_derivative + curvature_log_second
    return curvature, -second - 3 * hubble * first


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-diagonal-power-law-obstruction": "3cc99f445d55265438b796e02a35328da6fbae4b970fca1d5bcb8d10244d9b4c",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    gamma_star = -Fraction(1, 720)
    for gamma in (Fraction(0), gamma_star, Fraction(1, 12), -Fraction(1, 4)):
        exact_trace = (1 + 720 * gamma) / 3840
        energy = exact_trace / 4
        pressure = 5 * exact_trace / 12
        assert 3 * pressure - energy == exact_trace
        assert -4 * energy + 3 * (energy + pressure) / 2 == 0

        for logarithm in (Fraction(64), Fraction(256), Fraction(1024)):
            curvature, box = curvature_trace(logarithm, gamma)
            assert abs(logarithm * curvature + 6 * gamma) <= 6 / logarithm
            assert abs(logarithm * box - 18 * gamma) <= 6 / logarithm
            measured = Fraction(1, 3840) + logarithm * box / 96
            assert abs(measured - exact_trace) <= 1 / (16 * logarithm)
        print(f"gamma={gamma}: trace={exact_trace}, energy={energy}, pressure={pressure}")
    assert (1 + 720 * gamma_star) / 3840 == 0
    print("Twelve curvature fixtures and four conservation identities passed")


if __name__ == "__main__":
    main()
