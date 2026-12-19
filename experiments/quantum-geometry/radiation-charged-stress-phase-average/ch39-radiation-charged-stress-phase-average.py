#!/usr/bin/env python3
"""Numerical diagnostics for averaging the shared endpoint rotation."""

import argparse
from cmath import exp as cexp
from hashlib import sha256
from itertools import product
from math import exp, factorial, isclose, pi, sin, sqrt
from pathlib import Path


def average_phase(frequency, harmonics):
    # Evaluate x^-2 phase in its natural integration variable u.
    # x is uniform on [1, 2], so the measure is du/(2u^(3/2)).
    low, high = 0.25, 1.0
    steps = max(1024, int(abs(harmonics*frequency)*32))
    step = (high-low)/steps
    return step * sum(
        cexp(1j * harmonics * frequency * u) / (2*u**1.5)
        for u in (low+(index+0.5)*step for index in range(steps))
    )


def hermite(order, y):
    previous, value = 0.0, 1.0
    for index in range(order):
        previous, value = value, 2*y*value - 2*index*previous
    return value


def momentum_matrix(order, tau):
    # Test the normalized <2m|exp(-tau*p^2)|0> integral in oscillator units.
    steps = 8192
    step = 16/steps
    normalization = (-1)**(order//2)/sqrt(pi*2**order*factorial(order))
    return step*normalization*sum(
        hermite(order, y)*exp(-(1+tau)*y*y)
        for y in (-8+(index+0.5)*step for index in range(steps))
    )


def replay():
    count = 0
    for charge, shear, coupling in product((0.02, 0.1, 0.5), (0.4, 1.5), (0.7, 2.0)):
        length = sqrt(shear**2+1.5*coupling*charge**2)
        delta = coupling*charge**2/(2*length*(length+shear))
        ratio = 4*delta*length/(pi*charge**2)
        assert isclose(ratio, 2*coupling/(pi*(length+shear)), rel_tol=1e-13)
        count += 1

    for harmonic in (1, 2, 4):
        assert abs(average_phase(256, harmonic)) < 0.025
        assert abs(average_phase(1024, harmonic)) < 0.006
        assert abs(average_phase(1024, -harmonic)-average_phase(1024, harmonic).conjugate()) < 1e-13
        count += 3
    assert isclose(average_phase(1024, 0).real, 1, abs_tol=1e-6)
    count += 1


    # Uniform x on [-1, 1] and the normalized phase A=1.
    # Width c*j^3 gives the Fourier coefficient sinc(2*c*m).
    for c, m in product((0.0, 0.25, 1.2), (1, 2, 4)):
        j = 0.001
        steps = 2048
        total = 0j
        for index in range(steps):
            x = -1 + (index + 0.5) * 2 / steps
            r = c*j*j*x
            # Evaluate J^-2 - j^-2 without subtracting large numbers.
            increment = -c*x*(2+r)/(1+r)**2
            total += cexp(1j*m*increment) / steps
        t = 2*c*m
        expected = sin(t)/t if t else 1.0
        assert abs(total-expected) < 2e-5
        count += 1

    for tau, m in product((0.25, 1.0, 2.0), (0, 1, 2, 3)):
        expected = sqrt(factorial(2*m))/(2**m*factorial(m)*sqrt(1+tau))
        expected *= (tau/(1+tau))**m
        assert isclose(momentum_matrix(2*m, tau), expected, rel_tol=1e-12)
        count += 1
    first, second = momentum_matrix(4, 1), momentum_matrix(2, 1)
    assert isclose(first*second, sqrt(3)/64, rel_tol=1e-12)
    assert abs(cexp(-1j*pi) - (-1j)*cexp(-1j*pi/2)) < 1e-15
    count += 2
    print(f"{count} finite fixtures passed")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    source = root/"radiation-charged-test-field-transfer"/"README.md"
    expected = "42e10a3c3477e013ff4c3f059c92653d5c42d3c3760f91aa7bac5c0beba6d07a"
    assert sha256(source.read_bytes()).hexdigest() == expected
    print("Pinned source verified: 1")
    replay()


if __name__ == "__main__":
    main()
