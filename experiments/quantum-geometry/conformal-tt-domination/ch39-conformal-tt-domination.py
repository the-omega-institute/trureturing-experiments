#!/usr/bin/env python3
"""Replay the conformal chirp coefficient and the radial comparison weight."""

import cmath
from fractions import Fraction
import math


def integrate(function, lower, upper, intervals):
    step = (upper - lower) / intervals
    terms = (function(lower + index * step) * (4 if index % 2 else 2)
             for index in range(1, intervals))
    return step * (function(lower) + math.fsum(terms) + function(upper)) / 3


def envelope(x):
    # x^4 (1-x)^4 and its first two derivatives, with regular endpoint extension.
    z = x * (1 - x)
    dz = 1 - 2 * x
    return z**4, 4 * z**3 * dz, 12 * z**2 * dz**2 - 8 * z**3


def chirp_norm(scale):
    def squared_derivative(r):
        t = scale * r
        f, first, second = envelope(math.log(r))
        # g(t)=2[f(log(t/T)) exp(i t^2)+conjugate], mu=1.
        amplitude = (second - first) / t**2 + 4j * first + (2j - 4 * t**2) * f
        physical_second = 4 * (amplitude * cmath.exp(1j * t**2)).real
        return physical_second**2 / scale**4

    return integrate(squared_derivative, 1, math.e, 256 * scale**2)


def check_hilbert_schmidt_power():
    # u=k/(t+k) changes k^6/(t+k)^8 dk to u^6 du / t.
    primitive = Fraction(1, 7)
    sigma = 16
    at_one = primitive / (2 * sigma - 6)
    at_two = at_one * Fraction(2) ** (6 - 2 * sigma)
    assert primitive == Fraction(1, 7)
    assert at_one == Fraction(1, 182)
    assert at_two / at_one == Fraction(1, 2**26)
    print(f"radial-time kernel integral at T=1: {at_one}; ratio at T=2: {at_two / at_one}")


def main():
    expected = 128 * integrate(lambda x: math.exp(5 * x) * envelope(x)[0]**2, 0, 1, 2048)
    errors = [abs(chirp_norm(scale) / expected - 1) for scale in (4, 8, 16)]
    assert errors[2] < errors[1] < errors[0], errors
    assert errors[2] < 2e-4, errors
    print(f"scaled conformal chirp coefficient {expected:.10g}, relative error {errors[2]:.3g}")
    check_hilbert_schmidt_power()


if __name__ == "__main__":
    main()
