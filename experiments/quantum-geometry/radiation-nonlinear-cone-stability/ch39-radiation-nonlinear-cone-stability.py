#!/usr/bin/env python3
"""Replay the exact and first Born pair blocks for two free frequencies."""

from cmath import exp
from math import expm1, hypot, sin, sqrt


def exact_entry(omega, potential, duration):
    """Propagate the normalized incoming negative-frequency data."""
    frequency = sqrt(omega**2 - potential)
    sine = sin(frequency * duration)
    return 1j * exp(1j * omega * duration) * potential * sine / (2 * omega * frequency)


def born_entry(omega, potential, duration):
    """Integrate the rotating off-diagonal interaction generator."""
    coefficient = potential / (4 * omega**2)
    return coefficient * expm1_complex(2j * omega * duration)


def expm1_complex(value):
    half_phase = value.imag / 2
    return 2j * exp(1j * half_phase) * sin(half_phase)


def main():
    frequencies = (1.5, 2.25)
    weights = (0.75, -1.125)
    duration = 0.8
    remainders = []
    for amplitude in (0.2, 0.1, 0.05, 0.025):
        potentials = tuple(amplitude * weight for weight in weights)
        m = duration * max(abs(potential) / omega
                           for omega, potential in zip(frequencies, potentials))
        d = hypot(*(potential / (2 * omega**2)
                    for omega, potential in zip(frequencies, potentials)))
        exact = tuple(exact_entry(omega, potential, duration)
                      for omega, potential in zip(frequencies, potentials))
        born = tuple(born_entry(omega, potential, duration)
                     for omega, potential in zip(frequencies, potentials))
        error = hypot(*(abs(x - y) for x, y in zip(exact, born)))
        bound = d * m * (1 + expm1(2 * m)) * (3 + m)
        assert 0 < error < bound
        remainders.append(error)
        print(f"amplitude={amplitude:.3f}  remainder={error:.9g}  bound={bound:.9g}")
    for previous, current in zip(remainders, remainders[1:]):
        assert 3.8 < previous / current < 4.2
    print("Halving the interaction gives the quadratic pair-block remainder.")


if __name__ == "__main__":
    main()
