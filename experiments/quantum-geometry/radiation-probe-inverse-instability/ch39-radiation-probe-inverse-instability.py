"""Check the spectral shifts, determinant margin and data-error scale."""

from cmath import exp as cexp
from hashlib import sha256
from math import cos, exp, isclose, pi, sin, sqrt
from pathlib import Path
import sys


def verify_transform():
    # A translated Gaussian provides an independent analytic transform fixture.
    center = -0.7
    modulation = 3.25
    step = 1 / 1024
    samples = []
    for index in range(-8 * 1024, 8 * 1024 + 1):
        time = center + index * step
        gaussian = exp(-(time - center) ** 2)
        profile = gaussian * (cos(modulation * time) - 2 * (time - center) * sin(modulation * time) / modulation)
        samples.append((time, profile))

    def gaussian_transform(frequency):
        return sqrt(pi) * exp(-frequency**2 / 4) * cexp(-1j * frequency * center)

    for frequency in (0, 0.2, 2.4, modulation, 7.6, -modulation):
        direct = step * sum(profile * cexp(-1j * frequency * time) for time, profile in samples)
        shifted = frequency * (gaussian_transform(frequency - modulation) - gaussian_transform(frequency + modulation)) / (2 * modulation)
        assert abs(direct - shifted) < 6e-13


def verify_positive_spectra():
    # These analytic sidebands are a fixture for the matrix estimates.
    for modulation in (2, 16, 128, 1024, 8192):
        amplitude = 0.01 * exp(-4 * modulation**0.25)
        momenta = [0.0001, 0.05, 1.0, modulation / 2, modulation / 2 + 1, modulation]
        for momentum in momenta:
            vacuum = momentum
            excess = exp(-2 * momentum**0.25) / momentum**2
            frequency = 2 * momentum
            basis = lambda z: exp(-z**2 / 4) * cexp(0.7j * z)
            shift = (basis(frequency - modulation) - basis(frequency + modulation)) * frequency / modulation
            position = amplitude * shift.real
            cross = -amplitude * shift.imag
            assert abs(position) <= min(vacuum, excess) / 2
            assert cross**2 <= vacuum * excess / 8
            determinant_excess = vacuum * excess + position * excess - position**2 - cross**2
            assert determinant_excess >= vacuum * excess / 8
            assert isclose((vacuum + position) + (vacuum + excess - position), 2 * vacuum + excess)


def verify_error_scale():
    for exponent in (0.025, 0.25, 0.75, 1, 2):
        # Compare logarithms to avoid underflow at large modulation.
        log_ratio = lambda n: 4 * (exponent - 1) * n**0.25 + exponent * sqrt(n)
        starting_frequency = ((20 + 16 / exponent) ** 4)
        assert log_ratio(starting_frequency) > 0
        assert log_ratio(16 * starting_frequency) > 2 * log_ratio(starting_frequency)


def main():
    root = Path(__file__).resolve().parent.parent
    slugs = (
        "radiation-single-probe-reconstruction",
        "radiation-covariance-reconstruction",
        "radiation-nonlinear-causal-constraint",
    )
    digests = (
        "cfca6ae56647149db0c5dd7d36f58947a38b2cea64ab391d510112b9766100a0",
        "3a286e7fa5fff2895fd2b242a769631c9426fcf718a4b67772630c96ca9f8d90",
        "88b3e96a10232573a78ce2a4e5a96674acfd00f2f7dec4d2c5330db15d2d1641",
    )
    paths = [Path(arg) for arg in sys.argv[1:]] or [root / slug / "README.md" for slug in slugs]
    for path, digest in zip(paths, digests, strict=True):
        assert sha256(path.read_bytes()).hexdigest() == digest
    verify_transform()
    verify_positive_spectra()
    verify_error_scale()
    print("Shifted transform, determinant margin and inverse error scales passed")


if __name__ == "__main__":
    main()
