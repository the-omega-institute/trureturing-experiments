#!/usr/bin/env python3
"""Check coherent time smearing of the directional oscillator."""

import argparse
from fractions import Fraction
from hashlib import sha256
from math import exp, isclose, log, pi, sqrt
from pathlib import Path


WINDOW_END = log(2)


def profile(radius, fraction, ell, transverse, s):
    longitudinal = fraction * exp(2 * ell * s)
    transverse_part = (1 - fraction) * exp(2 * transverse * s)
    combined = longitudinal + transverse_part
    q = radius * sqrt(combined)
    rate = (ell * longitudinal + transverse * transverse_part) / combined
    slope = 2 * (
        (ell**2 * longitudinal + transverse**2 * transverse_part) / combined - rate**2
    )
    return q, rate, slope


def oscillator_window(radius, fraction, ell, transverse):
    def frequency(s):
        return profile(radius, fraction, ell, transverse, s)

    lower = WINDOW_END
    upper = max(lower + 1, log(192 / radius) / ell)
    for _ in range(45):
        midpoint = (lower + upper) / 2
        if frequency(midpoint)[0] < 192:
            lower = midpoint
        else:
            upper = midpoint
    s = upper
    q, rate, slope = frequency(s)
    w = q + (-slope / 2 + rate**2 / 4) / (2 * q)
    state = 1 / sqrt(2 * w)
    velocity = (-1j * w - rate / 2) * state
    amplitude = 0j
    pointwise_square = 0.0

    def rhs(point, value, derivative):
        omega = frequency(point)[0]
        acceleration = -omega**2 * value
        if point >= WINDOW_END:
            return acceleration, 0j, 0.0
        sigma = exp(point)
        # Pearson beta window, normalized on [1,2]. Its first three
        # derivatives vanish at the endpoints, sufficient for two integrations.
        weight = 630 * (sigma - 1)**4 * (2 - sigma)**4 * sigma
        pair = derivative**2 + omega**2 * value**2
        return acceleration, -weight * pair, -weight * abs(pair)**2

    while s > 0:
        edge = WINDOW_END if s > WINDOW_END else 0.0
        step = -min(s - edge, 0.015 / max(1, frequency(s)[0]))
        k1, f1, m1 = rhs(s, state, velocity)
        v2 = velocity + step * k1 / 2
        k2, f2, m2 = rhs(s + step / 2, state + step * velocity / 2, v2)
        v3 = velocity + step * k2 / 2
        k3, f3, m3 = rhs(s + step / 2, state + step * v2 / 2, v3)
        v4 = velocity + step * k3
        k4, f4, m4 = rhs(s + step, state + step * v3, v4)
        state += step * (velocity + 2 * v2 + 2 * v3 + v4) / 6
        velocity += step * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        amplitude += step * (f1 + 2 * f2 + 2 * f3 + f4) / 6
        pointwise_square += step * (m1 + 2 * m2 + 2 * m3 + m4) / 6
        s += step
    current = -2 * (state.conjugate() * velocity).imag
    assert isclose(current, 1, rel_tol=3e-6), current
    return amplitude, pointwise_square



def lapse_density(t, exponents, lapse, lapse_derivative):
    curvature = 1 - sum(power**2 for power in exponents)
    time_component = curvature / (lapse**2 * t**2) + lapse_derivative / (lapse**3 * t)
    spatial_components = [
        -power * lapse_derivative / (lapse**3 * t) for power in exponents
    ]
    scalar = -time_component + sum(spatial_components)
    return (
        lapse * t * scalar**2,
        lapse * t * (time_component**2 + sum(value**2 for value in spatial_components)),
    )


def check_lapse_variation():
    step = Fraction(1, 10**6)
    for delta in (Fraction(1, 10), Fraction(1, 5), Fraction(3, 10)):
        powers = (1 - 2*delta, delta, delta)
        c = 4 * delta - 6 * delta**2
        for t in (Fraction(1, 2), Fraction(2)):
            larger = lapse_density(t, powers, 1 + step*t**3, 3*step*t**2)
            smaller = lapse_density(t, powers, 1 - step*t**3, -3*step*t**2)
            # For δN=t³ the local variation density is c(3b−3c).
            # The first-derivative coefficient b also gives the integrated
            # Euler coefficient via −d(b c t⁻²)/dt.
            for first, second, coefficient in zip(larger, smaller, (4, 2)):
                observed = float((first - second) / (2*step))
                assert isclose(observed, float(c * (3*coefficient - 3*c)), rel_tol=3e-9)
            variational_terms = [
                (2*b*c - 3*c**2) / (2 * t**4) for b in (4, 2)
            ]
            assert all(value > 0 for value in variational_terms)
    print("Six lapse-variation fixtures passed")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-charged-sharp-time-hadamard": "397b847f097d57fe4650c1ccd7098a0affd430ba6ec7f2bc48611092cc989cad",
        "radiation-charged-instantaneous-subtraction": "c0589dbaba271524d01511031740cfa46dbb823d568e991eef8e34f80b0c2fd8",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest

    ell, transverse = 0.4, 0.8
    for fraction, growth in ((0.0, transverse), (1.0, ell)):
        amplitude, square = oscillator_window(0.002, fraction, ell, transverse)
        assert isclose(abs(amplitude), growth / pi, rel_tol=0.002)
        assert isclose(abs(amplitude)**2, square, rel_tol=0.001)
    for fraction in (0.0, 0.35, 1.0):
        for radius in (12.0, 24.0, 48.0):
            amplitude, square = oscillator_window(radius, fraction, ell, transverse)
            print(f"fraction={fraction:g}, P={radius:g}: coherent={abs(amplitude):.7g}, mean-square={square:.7g}")
            assert abs(amplitude) * radius**2 < 4
            assert square > 0.02
            assert 30 * abs(amplitude)**2 < square
    print("Eleven time-window fixtures passed")
    check_lapse_variation()


if __name__ == "__main__":
    main()
