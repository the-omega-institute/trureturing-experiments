#!/usr/bin/env python3
"""Finite checks of the charged homogeneous reciprocal spectrum formulas."""

import argparse
from hashlib import sha256
from itertools import product
from math import cosh, exp, isclose, log, pi, sqrt
from pathlib import Path


def gaussian_average(function, hbar, steps=4096):
    radius = 12 * sqrt(hbar)
    spacing = 2 * radius / steps
    total = 0.0
    for index in range(steps + 1):
        z = -radius + index * spacing
        weight = 1 if index in (0, steps) else 4 if index % 2 else 2
        total += weight * exp(-z * z / hbar) * function(z)
    return total * spacing / (3 * sqrt(pi * hbar))


def reciprocal(q, momentum, h, a, radiation, scalar, charge, reference):
    r = reference * exp(q)
    return 1 / (1 + h * (r + (radiation * a**2 * exp(momentum / r) + scalar * charge**2) / r))


def threshold(d, hbar, shift=0):
    mean = gaussian_average(lambda z: 1 / (1 + d * cosh(z + shift)), hbar)
    # Avoid loss of precision in the small-charge deficit.
    deficit = gaussian_average(lambda z: d * cosh(z + shift) / (1 + d * cosh(z + shift)), hbar)
    return deficit / mean


def replay():
    checks = 0
    for scalar, charge, r in product((0.4, 1.5, 3.0), (-2.0, 0.1, 0.7), (0.05, 0.4, 1.0, 2.0)):
        target = sqrt(scalar) * abs(charge)
        assert isclose(r + scalar * charge**2 / r, 2 * target + (r - target)**2 / r)
        checks += 1

    for hbar, d in product((0.02, 0.3, 1.0, 2.0), (0.002, 0.2, 1.0, 8.0)):
        center = threshold(d, hbar)
        assert d < center < d * exp(hbar / 4)
        assert threshold(d, hbar, -1) > center
        assert isclose(threshold(d, hbar, 1), threshold(d, hbar, -1), rel_tol=1e-10)
        assert threshold(d, hbar, 2) > threshold(d, hbar, 1)
        checks += 4

    for hbar in (0.02, 0.3, 1.0, 2.0):
        small, large = 1e-7, 1e7
        assert isclose(threshold(small, hbar) / small, exp(hbar / 4), rel_tol=1e-6)
        expected = 1 / gaussian_average(lambda z: 1 / cosh(z), hbar)
        assert isclose(threshold(large, hbar) / large, expected, rel_tol=1e-6)
        assert isclose(gaussian_average(exp, hbar), exp(hbar / 4), rel_tol=1e-11)
        checks += 3

    for q, h, charge, hbar in product((-1.0, 0.5), (0.4, 1.3), (-0.3, 1.0), (0.2, 0.8)):
        reference, scalar, radiation, a = 1.7, 1.5, 2.0, 0.8
        r = reference * exp(q)
        limit = 1 / (1 + h * (r + scalar * charge**2 / r))
        sequence = [reciprocal(q, -n * r, h, a, radiation, scalar, charge, reference)
                    for n in (1, 5, 20, 80)]
        assert all(left <= right for left, right in zip(sequence, sequence[1:]))
        assert isclose(sequence[-1], limit, rel_tol=1e-12)
        assert limit <= r / (h * scalar * charge**2)
        assert limit <= 1 / (h * r)
        convolution = gaussian_average(
            lambda z: 1 / (1 + h * (r * exp(z) + scalar * charge**2 / (r * exp(z)))), hbar)
        assert convolution <= exp(hbar / 4) * r / (h * scalar * charge**2)
        assert convolution <= exp(hbar / 4) / (h * r)
        checks += 6

    # Inverse-order fixtures B = D^(1/2) T D^(1/2), 0<T<1.
    # D represents the multiplication upper bound after Gaussian averaging.
    for d1, d2, rho, x, y in product((0.15, 2.0), (0.08, 0.8), (0.0, 0.2), (-0.3, 0.7), (-0.9, 1.0)):
        b11, b22 = d1 * 0.6, d2 * 0.4
        b12 = sqrt(d1 * d2) * rho
        determinant = b11 * b22 - b12**2
        assert determinant > 0
        assert (d1 - b11) * (d2 - b22) - b12**2 > 0
        inverse_form = (b22 * x*x - 2*b12*x*y + b11*y*y) / determinant
        assert inverse_form >= x*x/d1 + y*y/d2
        checks += 3

    print(f"{checks} numerical fixtures passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    sources = {
        "radiation-homogeneous-areal-boundary":
            "9c98af8135d967bbb9b22c389ceedcc94b6fead5d0ba99863d69719818c10cf2",
        "radiation-areal-reciprocal-quantization":
            "5d91a6b6c834db633c94de12cfc943df16c82158e49298f9bc27631a6080689a",
    }
    for slug, digest in sources.items():
        assert sha256((args.source_directory / slug / "README.md").read_bytes()).hexdigest() == digest
    print("Pinned sources verified:", len(sources))
    replay()
