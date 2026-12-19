#!/usr/bin/env python3
"""Check the slice Bogoliubov, covariance and variance formulas."""

import argparse
from hashlib import sha256
from math import isclose, sqrt
from pathlib import Path


def fixture(scale, slope, correction):
    w = scale
    w_derivative = slope * w
    adiabatic = w + correction / w
    adiabatic_derivative = w_derivative - correction * w_derivative / w**2
    reference = 1 / sqrt(2 * adiabatic)
    reference_velocity = (-1j * adiabatic - adiabatic_derivative / (2 * adiabatic)) * reference
    instantaneous = 1 / sqrt(2 * w)
    instantaneous_velocity = -1j * w * instantaneous
    determinant = reference * (reference_velocity.conjugate() - reference_velocity)
    beta = (reference * instantaneous_velocity - reference_velocity * instantaneous) / determinant
    expected = sqrt(adiabatic / w) * (
        1 - w / adiabatic - 1j * adiabatic_derivative / (2 * adiabatic**2)
    ) / 2
    assert abs(beta - expected) < 1e-15
    variance = 2 * abs(reference_velocity**2 + w**2 * reference**2)**2
    assert isclose(variance, 8 * w**2 * abs(beta)**2 * (1 + abs(beta)**2), rel_tol=1e-10)
    covariance = (reference * reference_velocity).real
    assert isclose(covariance, -adiabatic_derivative / (4 * adiabatic**2), rel_tol=1e-13)
    assert abs(beta + 1j * slope / (4 * w)) * w**2 <= 1
    assert isclose(variance, slope**2 / 2, rel_tol=0.003)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root / "radiation-charged-anisotropic-stress-cutoff" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "aac249f85fa4878a0e8e953f1d3c0896c15f86a672cf54979e40c8b452977a28"
    )
    for scale in (64, 128, 256):
        for slope, correction in ((0.15, 0.08), (0.6, -0.2), (1.1, 0.3)):
            fixture(scale, slope, correction)
    print("Nine slice fixtures and the pinned cutoff source verified")


if __name__ == "__main__":
    main()
