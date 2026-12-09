"""Check the relative ground squeezing of opposite transverse cosine weights."""

from collections import Counter
from math import fsum, isqrt, log, pi

import numpy as np


def gaussian_parameter(momentum, position):
    values, modes = np.linalg.eigh(momentum)
    momentum_root = (modes * np.sqrt(values)) @ modes.T
    inverse_root = (modes / np.sqrt(values)) @ modes.T
    energy_squared, energy_modes = np.linalg.eigh(momentum_root @ position @ momentum_root)
    energy = (energy_modes * np.sqrt(energy_squared)) @ energy_modes.T
    width = inverse_root @ energy @ inverse_root
    identity = np.eye(width.shape[0])
    return np.linalg.solve(identity + width, identity - width)


def weighted_line(radius, perpendicular_squared, epsilon, c_squared, mass_squared):
    maximum = isqrt(radius**2 - perpendicular_squared)
    x = np.arange(-maximum, maximum + 1)
    if not perpendicular_squared:
        x = x[x != 0]
    squared_length = x**2 + perpendicular_squared
    frequency = np.sqrt(c_squared * squared_length + mass_squared)
    left = np.flatnonzero(np.diff(x) == 1)
    right = left + 1
    length_product = np.sqrt(squared_length[left] * squared_length[right])
    dot_product = x[left] * x[right] + perpendicular_squared
    frequency_product = np.sqrt(frequency[left] * frequency[right])
    opposite_profile = 1 - 2 * (x % 2)
    factor = epsilon / 4

    for overlap, curl_overlap in (
        (np.ones(len(left)), dot_product),
        (dot_product / length_product, length_product),
    ):
        momentum = np.diag(frequency / 2)
        position = momentum.copy()
        momentum[left, right] = momentum[right, left] = factor * frequency_product * overlap
        position[left, right] = position[right, left] = (
            factor * (c_squared * curl_overlap + mass_squared * overlap) / frequency_product
        )
        parameter = gaussian_parameter(momentum, position)
        translated = opposite_profile[:, None] * parameter * opposite_profile[None, :]
        difference = parameter - translated
        yield float(np.sum(frequency[:, None] * difference**2))


def weighted_radial(radius, epsilon, c_squared, mass_squared):
    perpendicular_counts = Counter(
        y**2 + z**2
        for y in range(-radius, radius + 1)
        for z in range(-isqrt(radius**2 - y**2), isqrt(radius**2 - y**2) + 1)
    )
    return fsum(
        multiplicity * value
        for perpendicular_squared, multiplicity in sorted(perpendicular_counts.items())
        for value in weighted_line(radius, perpendicular_squared, epsilon, c_squared, mass_squared)
    )


def main():
    epsilon, speed, mass_squared = 0.43, 0.8, 1.7
    assert weighted_radial(5, 0, speed**2, mass_squared) < 1e-20
    coefficient = 2 * pi * speed * epsilon**2 / (15 * (1 - epsilon**2)**1.5)
    previous = None
    ratio = None
    for radius in (12, 24, 48):
        result = weighted_radial(radius, epsilon, speed**2, mass_squared)
        print(f"R={radius:2d}, weighted covariance difference squared={result:.8f}")
        if previous is not None:
            ratio = (result - previous) / (log(2) * coefficient)
            print(f"        shell increment / predicted increment={ratio:.6f}")
        previous = result
    assert abs(ratio - 1) < 0.06


if __name__ == "__main__":
    main()
