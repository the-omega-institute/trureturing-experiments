"""Diagonalize the actual radial transverse matrices for a cosine weight."""

from collections import Counter
from math import fsum, isqrt, log, pi, sqrt

import numpy as np


def ground_and_pair_trace(momentum, position):
    momentum_values, momentum_basis = np.linalg.eigh(momentum)
    momentum_root = (momentum_basis * np.sqrt(momentum_values)) @ momentum_basis.T
    frequencies_squared = np.linalg.eigvalsh(momentum_root @ position @ momentum_root)
    number = (position + momentum) / 2
    pair = (position - momentum) / 2
    values, basis = np.linalg.eigh(number)
    rotated_pair = basis.T @ pair @ basis
    quadratic = np.sum(rotated_pair**2 / (values[:, None] + values))
    energy = (np.sum(np.sqrt(frequencies_squared)) - np.trace(number)) / 2
    return float(energy), float(quadratic)


def transverse_line(radius, perpendicular_squared, epsilon, c_squared, mu_squared):
    maximum = isqrt(radius**2 - perpendicular_squared)
    kx = np.arange(-maximum, maximum + 1)
    if not perpendicular_squared:
        kx = kx[kx != 0]
    magnitude_squared = kx**2 + perpendicular_squared
    frequency = np.sqrt(c_squared * magnitude_squared + mu_squared)
    left = np.flatnonzero(np.diff(kx) == 1)
    right = left + 1
    length_product = np.sqrt(magnitude_squared[left] * magnitude_squared[right])
    dot = kx[left] * kx[right] + perpendicular_squared
    frequency_product = np.sqrt(frequency[left] * frequency[right])
    h = 1
    factor = (epsilon / 2) / (2 * h)

    for polarization, gradient in ((np.ones(len(left)), dot), (dot / length_product, length_product)):
        momentum = np.diag(frequency / (2 * h))
        position = momentum.copy()
        momentum_entries = factor * frequency_product * polarization
        position_entries = factor * (
            c_squared * gradient + mu_squared * polarization
        ) / frequency_product
        momentum[left, right] = momentum[right, left] = momentum_entries
        position[left, right] = position[right, left] = position_entries
        yield ground_and_pair_trace(momentum, position)


def radial_sum(radius, epsilon, c_squared, mu_squared):
    perpendicular_counts = Counter(
        y**2 + z**2
        for y in range(-radius, radius + 1)
        for z in range(-isqrt(radius**2 - y**2), isqrt(radius**2 - y**2) + 1)
    )
    pieces = [
        (count * energy, count * quadratic)
        for perpendicular_squared, count in sorted(perpendicular_counts.items())
        for energy, quadratic in transverse_line(
            radius, perpendicular_squared, epsilon, c_squared, mu_squared
        )
    ]
    return tuple(fsum(column) for column in zip(*pieces))


def main():
    speed, mass_squared, epsilon = 0.8, 1.7, 0.43
    assert abs(radial_sum(5, 0, speed**2, mass_squared)[0]) < 1e-12
    coefficient = -pi * speed * (1 / sqrt(1 - epsilon**2) - 1) / 30
    previous = None
    closest = None
    for radius in (12, 24, 48):
        energy, quadratic = radial_sum(radius, epsilon, speed**2, mass_squared)
        remainder = energy + quadratic / 2
        print(f"R={radius:2d}, ground energy={energy:.8f}, difference from quadratic={remainder:.8f}")
        assert energy < 0 and abs(remainder) < 0.01
        if previous is not None:
            closest = (energy - previous) / (log(2) * coefficient)
            print(f"        shell increment / predicted increment={closest:.6f}")
        previous = energy
    assert abs(closest - 1) < 0.07


if __name__ == "__main__":
    main()
