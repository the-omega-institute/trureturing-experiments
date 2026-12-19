#!/usr/bin/env python3
"""Replay the surviving log-profile fraction and spectral separation."""

import argparse
from hashlib import sha256
from math import exp, isclose, pi, sin
from pathlib import Path


def simpson(function, start, stop, intervals=4096):
    step = (stop - start) / intervals
    values = [function(start + index * step) for index in range(intervals + 1)]
    return step * (
        values[0] + values[-1]
        + 4 * sum(values[1:-1:2]) + 2 * sum(values[2:-1:2])
    ) / 3


def fraction(exponent):
    gamma = min(1, 1.5 / exponent)
    return gamma - sin(2 * pi * gamma) / (2 * pi)


def check_fractions():
    cases = ((1, 1), (1.5, 1), (2, .75 + 1 / (2 * pi)),
             (3, .5), (6, .25 - 1 / (2 * pi)), (float("inf"), 0))
    for exponent, expected in cases:
        gamma = min(1, 1.5 / exponent)
        integrated = simpson(lambda s: 2 * sin(pi * s)**2, 1 - gamma, 1)
        assert isclose(fraction(exponent), expected, abs_tol=1e-13)
        assert isclose(integrated, expected, abs_tol=1e-13)
        print(f"gap exponent {exponent:.1f}, surviving variance {integrated:.9f}")


def triangular_density(scaled_momentum):
    # The unit-norm profile sqrt(3/2) max(1-|x|,0) has
    # Fourier transform sqrt(3/2) sinc(momentum/2)^2.
    if scaled_momentum == 0:
        return 1.5 / pi
    argument = scaled_momentum / 2
    return (1.5 / pi) * (sin(argument) / argument)**4


def check_frequency_separation():
    # A unit-L2 dilation by width w rescales the cutoff to P*w.
    # Two widths on opposite sides of the same logarithmic cutoff
    # give two independent nonnegative Fourier mass integrals.
    for log_width in (24, 48, 72):
        cutoff = exp(.5 * log_width)
        narrow_width = exp(-.6 * log_width)
        broad_width = exp(-.4 * log_width)
        narrow_below = simpson(triangular_density, 0, cutoff * narrow_width, 512)
        broad_below = simpson(triangular_density, 0, cutoff * broad_width, 8192)
        assert 0 < narrow_below < 1.5 * cutoff * narrow_width / pi
        assert 0 < 1 - broad_below < 8 / (pi * (cutoff * broad_width)**3)
        print(f"log width {log_width:2d}, narrow below {narrow_below:.6g}, "
              f"broad above {1 - broad_below:.6g}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-window-gap-rate":
            "e937f5375e6a6c453c801efd1a2b3d3081f1f132205326bc3be9689ba218e620",
        "radiation-window-joint-rate":
            "cc1100e75c64d66314d4064daa2858f45ac6d438fde3ebe5bc1152a4b8458375",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    check_fractions()
    check_frequency_separation()
    print("Twelve variance-fraction and Fourier-cutoff fixtures passed")


if __name__ == "__main__":
    main()
