#!/usr/bin/env python3
"""Replay covariance cubature and oscillator spectral estimates."""

import argparse
from cmath import exp as complex_exp
from hashlib import sha256
from math import exp, pi, sqrt
from pathlib import Path


def shells(radius):
    """Return multiplicities of squared radii in the integer lattice ball."""
    limit = radius**2
    axes = [(index**2, 2 if index else 1) for index in range(radius + 1)]
    counts = [0] * (limit + 1)
    for x2, x_count in axes:
        for y2, y_count in axes:
            if x2 + y2 > limit:
                break
            for z2, z_count in axes:
                squared = x2 + y2 + z2
                if squared > limit:
                    break
                counts[squared] += x_count * y_count * z_count
    assert counts[0] == 1 and counts[1:4] == [6, 12, 8]
    return [(sqrt(squared), count) for squared, count in enumerate(counts[1:], 1) if count]


def simpson(function, start, end, cells=8192):
    step = (end - start) / cells
    samples = [function(start + step * index) for index in range(cells + 1)]
    return step * (
        samples[0] + samples[-1]
        + 4 * sum(samples[1:-1:2]) + 2 * sum(samples[2:-1:2])
    ) / 3


def check_cubature():
    # A radial Gaussian with a translation phase exercises the real and
    # imaginary parts of the singular three-dimensional cubature.
    def kernel(momentum):
        return complex_exp(-momentum**2 + .7j * momentum)

    continuum = 4 * pi * simpson(kernel, 0, 8)
    continuum_tail = 4 * pi * simpson(kernel, 1.35, 8)
    lattice = shells(128)
    errors = []
    for spacing in (1 / 4, 1 / 8, 1 / 12, 1 / 16):
        terms = [(spacing * radius,
                  spacing * count * kernel(spacing * radius) / radius**2)
                 for radius, count in lattice]
        difference = sum(value for _, value in terms) - continuum
        tail_error = abs(sum(value for radius, value in terms if radius > 1.35)
                         - continuum_tail)
        assert tail_error < 4 * spacing
        assert abs(difference) < 10 * spacing
        errors.append(difference)
        print(f"spacing {spacing:.5f}, error/spacing {difference / spacing:.6f}, "
              f"cutoff error {tail_error:.6f}")
    assert all(abs(later) < abs(earlier) for earlier, later in zip(errors, errors[1:]))
    assert abs(errors[-1].real / errors[-2].real - .75) < .002
    assert abs(errors[-1].imag / errors[-2].imag - .75**2) < .002


def check_spectral_bottom():
    # Repeat one band quadratic across many oscillators with fixed total
    # vacuum variance. The band ground-state probability uses the exact
    # overlap of the squeezed ground state with the reference vacuum.
    modes = 32
    pair = sqrt(1 / (2 * modes))
    previous_bound = float("inf")
    for number_weight in (1, 2, 4, 8, 16):
        frequency = sqrt(number_weight**2 - pair**2)
        bottom_shift = pair**2 / (number_weight + frequency)
        overlap_squared = sqrt(2 * frequency / (number_weight + frequency))
        ground_probability = overlap_squared**modes
        bound = modes * bottom_shift
        assert 0 <= bound <= modes * pair**2 / number_weight < previous_bound
        assert 1 - ground_probability <= bound
        assert 2 * modes * pair**2 == 1.0
        previous_bound = modes * pair**2 / number_weight
        print(f"number weight {number_weight:2d}, band shift {bound:.8f}, "
              f"ground probability {ground_probability:.8f}")
    assert ground_probability > 0.999


def check_modulated_packets():
    # A normalized Gaussian envelope provides a transform with exact
    # variance. The modulation in the proof places its two packets at
    # rescaled frequencies +/- h^-4, transforming z by (z-z_c)/h.
    for spacing in (1 / 2, 1 / 4, 1 / 8):
        carrier = spacing**-4
        width = 7
        positive_packet = simpson(
            lambda offset: (
                exp(-offset**2 / 2) - exp(-(offset + 2 * carrier)**2 / 2)
            )**2,
            -width, width, 1024,
        )
        assert abs(positive_packet - sqrt(pi)) < 1e-12
        assert carrier / 2 > width
        print(f"spacing {spacing:.3f}, rescaled carrier {carrier:.0f}, "
              f"positive packet mass {positive_packet:.10f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-log-endpoint-window-variance":
            "02ba7ebc3fdb6494a1050853f7d9559fd72365612ee61ecd826a8aecff447c77",
        "radiation-window-gap-rate":
            "e937f5375e6a6c453c801efd1a2b3d3081f1f132205326bc3be9689ba218e620",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    check_cubature()
    check_spectral_bottom()
    check_modulated_packets()
    print("Twelve covariance, oscillator and Fourier packet fixtures passed")


if __name__ == "__main__":
    main()
