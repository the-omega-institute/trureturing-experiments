#!/usr/bin/env python3
"""Check the centered trace pair row and the signed moment conditions."""

from fractions import Fraction
from math import sqrt


def exact_trial_row(radius, momentum_squared, projected_momentum, mass_term, alpha,
                    hubble, hubble_prime, potential, potential_prime, potential_second):
    plus_squared = radius**2 + projected_momentum * radius + momentum_squared / 4
    minus_squared = radius**2 - projected_momentum * radius + momentum_squared / 4
    frequencies = [sqrt(squared + potential) for squared in (plus_squared, minus_squared)]
    first = [potential_prime / (2 * frequency) for frequency in frequencies]
    second = [potential_second / (2 * frequency) - potential_prime**2 / (4 * frequency**3)
              for frequency in frequencies]
    standing = 1 / (2 * sqrt(frequencies[0] * frequencies[1]))
    log_first = -sum(derivative / frequency for derivative, frequency
                     in zip(first, frequencies)) / 2
    log_second = -sum(curvature / frequency - (derivative / frequency)**2
                      for curvature, derivative, frequency in zip(second, first, frequencies)) / 2
    standing_first = standing * log_first
    standing_second = standing * (log_second + log_first**2)
    frequency_sum = sum(frequencies)
    real = mass_term * standing + alpha / 2 * (
        standing_second - 2 * hubble * standing_first - 2 * hubble_prime * standing
        + (momentum_squared - frequency_sum**2) * standing
    )
    imag = -alpha / 2 * (2 * frequency_sum * standing_first + sum(first) * standing
                         - 2 * hubble * frequency_sum * standing)
    return complex(real, imag)


def check_expansion():
    mass_term, alpha, hubble, hubble_prime = 1.7, 0.6, 0.21, -0.14
    potential, potential_prime, potential_second = 1.8, 0.4, -0.1
    for momentum_squared, projected in ((1, 0), (4, -1), (9, 2.5)):
        errors = []
        for radius in (32, 64, 128):
            observed = exact_trial_row(radius, momentum_squared, projected, mass_term, alpha,
                                       hubble, hubble_prime, potential, potential_prime,
                                       potential_second)
            expected = complex(
                -alpha * radius + (mass_term - alpha * (hubble_prime + potential)
                                   + alpha * momentum_squared / 4) / (2 * radius),
                alpha * hubble + alpha * (potential_prime / 4 + hubble * projected**2 / 8)
                / radius**2,
            )
            errors.append(abs(observed - expected))
        assert 7 < errors[0] / errors[1] < 9
        assert 7 < errors[1] / errors[2] < 9
        print(f"P squared={momentum_squared}, residual at radius 128: {errors[-1]:.8g}")


def check_moments():
    step, center = Fraction(1, 8), Fraction(5, 7)
    entries = []
    for index, weight in enumerate((-1, 3, -3, 1)):
        entries.append((weight, 2, center + index * step))
        entries.append((-weight, 3, center + index * step))
    for mass_power, coupling_power in ((0, 2), (1, 1), (1, 2), (0, 3)):
        assert sum(weight * mass**mass_power * coupling**coupling_power
                   for weight, mass, coupling in entries) == 0
    print("Four signed moments cancel exactly.")


if __name__ == "__main__":
    check_expansion()
    check_moments()
