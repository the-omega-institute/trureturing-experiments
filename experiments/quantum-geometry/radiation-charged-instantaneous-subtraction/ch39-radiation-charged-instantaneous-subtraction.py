#!/usr/bin/env python3
"""Replay the high-frequency squeezing check and first angular corrections."""

import argparse
from hashlib import sha256
from math import exp, hypot, isclose, log, pi, sqrt
from pathlib import Path


def frequency(alpha, ell, transverse, s):
    x = alpha * exp(2 * ell * s)
    y = (1 - alpha) * exp(2 * transverse * s)
    q = sqrt(x + y)
    rate = (ell * x + transverse * y) / (x + y)
    rate_derivative = 2 * ((ell**2 * x + transverse**2 * y) / (x + y) - rate**2)
    return q, rate, rate_derivative


def compute_pair_amplitude(alpha, ell, transverse, floor):
    lower, upper = 0.0, log(floor) / ell
    for _ in range(52):
        midpoint = (lower + upper) / 2
        if frequency(alpha, ell, transverse, midpoint)[0] < floor:
            lower = midpoint
        else:
            upper = midpoint
    target = (lower + upper) / 2
    s = target + log(3) / transverse
    q, rate, rate_derivative = frequency(alpha, ell, transverse, s)
    w = q + (-rate_derivative / 2 + rate**2 / 4) / (2 * q)
    state = 1 / sqrt(2 * w)
    velocity = (-1j * w - rate / 2) * state

    def acceleration(point, value):
        return -frequency(alpha, ell, transverse, point)[0]**2 * value

    while s > target:
        step = -min(s - target, 0.012 / frequency(alpha, ell, transverse, s)[0])
        k1 = acceleration(s, state)
        v2 = velocity + step * k1 / 2
        k2 = acceleration(s + step / 2, state + step * velocity / 2)
        v3 = velocity + step * k2 / 2
        k3 = acceleration(s + step / 2, state + step * v2 / 2)
        v4 = velocity + step * k3
        k4 = acceleration(s + step, state + step * v3)
        state += step * (velocity + 2 * v2 + 2 * v3 + v4) / 6
        velocity += step * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        s += step
    q, rate, _ = frequency(alpha, ell, transverse, target)
    current = -2 * (state.conjugate() * velocity).imag
    assert isclose(current, 1, rel_tol=1e-7), current
    return abs(velocity**2 + q**2 * state**2)**2, rate**2 / 4


def angular_integrals(epsilon, ell, transverse, cells):
    gap = transverse - ell
    baseline = transverse**2 + 2 * transverse * gap - gap**2 / 3
    mean_integral, variance_integral = 0.0, 0.0
    for index in range(cells):
        x = (index + 0.5) / cells
        a = epsilon * x
        edge = sqrt(1 - x*x)
        z = hypot(edge, a)
        # Integrate the two leading WKB integrands in the transverse radius.
        mean_integral += (
            transverse**2 * z + 2 * transverse * gap * a*a/z
            - gap**2 * a**4/(3 * z**3) - a * baseline
        )
        variance_integral += (
            transverse**2 * edge**2 / 2
            - transverse * gap * a*a * log(1 + (edge/a)**2)
            + gap**2 * a*a * edge**2/(2 * z*z)
        )
    return pi * mean_integral / (2*cells), pi * variance_integral / cells


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    arguments = parser.parse_args()
    source = arguments.source_directory / "radiation-charged-anisotropic-stress-cutoff" / "README.md"
    assert sha256(source.read_bytes()).hexdigest() == (
        "aac249f85fa4878a0e8e953f1d3c0896c15f86a672cf54979e40c8b452977a28"
    )
    ell, transverse = 0.4, 0.8
    for alpha in (0.0, 0.3, 0.8, 1.0):
        for floor in (24, 48):
            observed, leading = compute_pair_amplitude(alpha, ell, transverse, floor)
            assert abs(observed-leading) * floor**2 < 0.5, (alpha, floor, observed, leading)
    print("Eight large-frequency squeezing fixtures passed")

    gap = transverse - ell
    expected_mean = pi/4 * (transverse**2 + 2*transverse*gap - gap**2/3)
    expected_variance = 2*pi*transverse*gap/3
    for epsilon in (0.001, 0.0001):
        mean, variance = angular_integrals(epsilon, ell, transverse, 24000)
        mean_coefficient = (transverse**2*pi*pi/8 - mean) / epsilon
        variance_coefficient = (transverse**2*pi/3 - variance) / (epsilon**2 * log(1/epsilon))
        assert isclose(mean_coefficient, expected_mean, rel_tol=.008), mean_coefficient
        assert isclose(variance_coefficient, expected_variance, rel_tol=.12), variance_coefficient
        print(f"epsilon={epsilon:g}, mean={mean_coefficient:.6f}, variance={variance_coefficient:.6f}")
    print("Pinned source and first angular corrections verified")


if __name__ == "__main__":
    main()
