#!/usr/bin/env python3
"""Replay the local flat trace Jacobian and a finite concentration bound."""

from fractions import Fraction
import math


def check_flat_jacobian():
    # Positive-energy triple m=3, q=4, E=5.
    mass, momentum, energy = Fraction(3), Fraction(4), Fraction(5)
    alpha = Fraction(2, 7)
    omega = 2 * energy
    covariant_row = (mass**2 - 2 * alpha * energy**2) / (2 * energy)
    dq_domega = energy / (2 * momentum)
    radial = momentum**2 * dq_domega * covariant_row**2
    spectral = (4 * mass**2 - 2 * alpha * omega**2)**2 * (momentum / energy) / 128
    assert radial == spectral
    print(f"flat spectral Jacobian times squared trace row = {radial}")


def simpson(function, upper, steps):
    spacing = upper / steps
    blocks = (function(index * spacing) * (4 if index % 2 else 2)
              for index in range(1, steps))
    return spacing * (function(0) + function(upper) + math.fsum(blocks)) / 3


def check_concentration():
    # For J=[0,1] and B=2, the trace of the band compression is 2/pi.
    # The constant unit sample has spectral density |sinc(omega/2)|^2.
    def spectral_density(omega):
        return (math.sin(omega / 2) / (omega / 2))**2 if omega else 1.0

    trace = 2 / math.pi
    coarse = simpson(spectral_density, 2, 64) / math.pi
    fine = simpson(spectral_density, 2, 128) / math.pi
    assert abs(coarse - fine) < 1e-8
    assert 0.55 < fine < trace < 1
    print(f"band fraction {fine:.9f}, compression trace {trace:.9f}")
    print(f"guaranteed outside-band fraction at least {1 - trace:.9f}")


if __name__ == "__main__":
    check_flat_jacobian()
    check_concentration()
