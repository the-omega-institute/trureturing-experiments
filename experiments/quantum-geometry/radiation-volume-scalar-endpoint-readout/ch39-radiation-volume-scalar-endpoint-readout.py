#!/usr/bin/env python3
"""Finite diagnostics for the volume-clock future limit and endpoint readout."""
import argparse
from cmath import exp as cexp, log as clog
from hashlib import sha256
from itertools import product
from math import cos, exp, hypot, isclose, log, pi, sin, sqrt
from pathlib import Path


def primitive(clock, energy, radiation):
    scale = sqrt(radiation) * exp(clock / 2)
    hamiltonian = hypot(energy, scale)
    return 2 * hamiltonian + 2 * energy * log(scale / (hamiltonian + energy))


def incoming_offset(energy, radiation):
    return 2 * energy * (1 - log(2 * energy / sqrt(radiation)))


def velocity(energy, shear, coupling):
    return energy / sqrt(coupling * (energy**2 - shear**2))


def real_digamma(order):
    argument = 1 - 1j * order
    recurrence = 0j
    for _ in range(24):
        recurrence += 1 / argument
        argument += 1
    series = (clog(argument) - 1 / (2 * argument) - 1 / (12 * argument**2)
              + 1 / (120 * argument**4) - 1 / (252 * argument**6)
              + 1 / (240 * argument**8))
    return (series - recurrence).real


def excess_intercept(energy, hbar, phase):
    order = 2 * energy / hbar
    t = exp(-pi * order)
    return (4 * (real_digamma(order) - log(order))
            + 4 * pi * t * cos(phase) / (1 + 2 * t * sin(phase) + t * t))


def replay():
    checks = 0
    for energy, radiation, clock in product((0.1, 0.6, 2.2), (0.4, 2.1), (-4.0, 0.5, 3.0)):
        step = 1e-5
        scale = sqrt(radiation) * exp(clock / 2)
        derivative = (primitive(clock + step, energy, radiation)
                      - primitive(clock - step, energy, radiation)) / (2 * step)
        assert isclose(derivative, hypot(energy, scale), rel_tol=1e-8)
        remainder = 2 * scale - primitive(clock, energy, radiation)
        assert 0 < remainder < energy**2 / scale
        hbar = 0.7
        actual = cexp(1j * (remainder + incoming_offset(energy, radiation)) / hbar)
        endpoint = cexp(1j * incoming_offset(energy, radiation) / hbar)
        assert abs(actual - endpoint) <= energy**2 / (hbar * scale)
        past = -30.0
        assert isclose(primitive(past, energy, radiation) - past * energy,
                       incoming_offset(energy, radiation), abs_tol=2e-12)
        checks += 4

    for shear, charge, coupling in product((0.0, 0.5, -1.3), (0.14, 0.8), (0.6, 1.9)):
        energy = hypot(shear, sqrt(coupling) * charge)
        v = velocity(energy, shear, coupling)
        derivative_inverse_v = shear**2 * sqrt(coupling) / (energy**2 * sqrt(energy**2 - shear**2))
        step = 1e-6 * charge
        # U maps a test charge amplitude f(J)=exp(-J) to sqrt(v)*exp(-J).
        energy_plus = hypot(shear, sqrt(coupling) * (charge + step))
        energy_minus = hypot(shear, sqrt(coupling) * (charge - step))
        g_plus = sqrt(velocity(energy_plus, shear, coupling)) * exp(-charge-step)
        g_minus = sqrt(velocity(energy_minus, shear, coupling)) * exp(-charge+step)
        g_prime = (g_plus - g_minus) / (energy_plus - energy_minus)
        g = sqrt(v) * exp(-charge)
        actual = g_prime / v + derivative_inverse_v * g / 2
        assert isclose(actual, -g, rel_tol=1e-6)
        checks += 1

    for energy, hbar, phase in product((4.0, 8.0, 16.0), (0.4, 0.9), (-1.5, 0.2, 1.8)):
        correction = excess_intercept(energy, hbar, phase)
        classical_term = hbar**2 / (12 * energy**2)
        assert abs(correction - classical_term) < 0.02 * (hbar / energy)**4
        # Integrate the derivative from E to infinity using the inverse energy.
        steps = 96
        phase_shift = 0.0
        for index in range(steps):
            x = (index + 0.5) / (steps * energy)
            phase_shift += excess_intercept(1 / x, hbar, phase) / (2 * hbar * x*x)
        phase_shift /= steps * energy
        assert isclose(phase_shift, hbar / (24 * energy), rel_tol=0.003)
        checks += 2
    print(f"{checks} finite diagnostics passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source_directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    root = parser.parse_args().source_directory
    sources = {
        "radiation-charged-volume-clock":
            "49cda35ae8b8b2a330b12de9a5edf32c77862e787d6d7774cdf8877f32f7e82c",
        "radiation-scalar-clock-reflection-intercept":
            "57200b6cc4209e85cd79f3da79691acb5c79d81aea8eebe7671a44cef4f21d08",
    }
    for slug, digest in sources.items():
        assert sha256((root / slug / "README.md").read_bytes()).hexdigest() == digest
    print("Pinned sources verified:", len(sources))
    replay()
