#!/usr/bin/env python3
"""Check the signed cubic moment and a constant-potential ultraviolet coefficient."""

from fractions import Fraction
import math


def make_stencil(midpoint, strength):
    entries = []
    for mass_squared, coefficient in zip((2, 3, 4), (1, -2, 1)):
        gap = strength * coefficient / 8
        entries.extend(((1, mass_squared, midpoint + gap), (-1, mass_squared, midpoint - gap)))
    return entries


def scaled_noise(entries, curvature, carrier):
    # Exact Gaussian carrier transform in the variable frequency=2*sqrt(k^2+U).
    # The radial measure k^2 dk/(4*(k^2+U)) becomes sqrt(1-4*U/frequency^2)/8.
    def density(offset):
        frequency = carrier + offset
        signed_terms = []
        for sign, mass_squared, alpha in entries:
            potential = mass_squared + alpha * curvature
            if frequency**2 > 4 * potential:
                row = mass_squared - alpha * frequency**2 / 2
                signed_terms.append(sign * row**2 * math.sqrt(1 - 4 * potential / frequency**2))
        carriers = math.exp(-offset**2 / 2) + math.exp(-(frequency + carrier)**2 / 2)
        return math.pi / 4 * math.fsum(signed_terms) * carriers**2 / carrier**2

    steps = 1000
    width = 16
    step = width / steps
    values = [density(-8 + step * index) for index in range(steps + 1)]
    return step / 3 * (values[0] + values[-1]
                       + 4 * math.fsum(values[1:-1:2]) + 2 * math.fsum(values[2:-1:2]))


def main():
    midpoint = Fraction(3, 7)
    strength = Fraction(6, 5)
    entries = make_stencil(midpoint, strength)
    for mass_degree, alpha_degree in ((0, 2), (1, 1), (1, 2)):
        assert sum(sign * m2**mass_degree * alpha**alpha_degree
                   for sign, m2, alpha in entries) == 0
    cubic = sum(sign * alpha**3 for sign, _, alpha in entries)
    assert cubic == -3 * strength**3 / 128
    altered = make_stencil(Fraction(-5, 13), strength)
    assert sum(sign * alpha**3 for sign, _, alpha in altered) == cubic

    curvature = -0.25
    expected = -math.pi / 8 * float(cubic) * curvature * math.sqrt(math.pi)
    numerical_entries = [(sign, m2, float(alpha)) for sign, m2, alpha in entries]
    estimates = [scaled_noise(numerical_entries, curvature, carrier) for carrier in (64, 128, 256)]
    errors = [abs(estimate / expected - 1) for estimate in estimates]
    assert all(estimate < 0 for estimate in estimates)
    assert errors[2] < errors[1] < errors[0], errors
    assert errors[2] < 0.005, errors
    print(f"cubic signed moment {cubic}")
    print(f"scaled radial limit {expected:.10g}, measured {estimates[-1]:.10g}")


if __name__ == "__main__":
    main()
