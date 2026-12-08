"""Finite ultrastatic transverse point-measure and padded resolvent checks.

Use the frozen uncoupled specialization with unit row factor and one massive
transverse polarization. The replay samples eight real Fourier oscillators.
"""

from collections import defaultdict
from math import pi, sqrt

import numpy as np


SPEED = 0.8
MASS = 0.9
POINT = np.array([0.29, -0.17, 0.0])
POLARIZATION = np.array([0.0, 0.0, 1.0])
WAVE_VECTORS = np.array([(1, 0, 0), (0, 2, 0), (2, 1, 0), (3, 0, 0)])
CENTER, HALF_WIDTH = 0.46, 0.20


def point_observations():
    """Use cosine and sine modes of one transverse polarization on the torus."""
    wave_squared = np.sum(WAVE_VECTORS**2, axis=1)
    frequencies = np.sqrt(SPEED**2 * wave_squared + MASS**2)
    normalization = sqrt(2 / (2 * pi)**3)
    angles = WAVE_VECTORS @ POINT
    values = normalization * np.column_stack((np.cos(angles), np.sin(angles))).ravel()
    derivative = normalization * np.column_stack((-np.sin(angles), np.cos(angles)))
    curls = (derivative[:, :, None] * np.cross(WAVE_VECTORS, POLARIZATION)[:, None, :])
    curls = curls.reshape(-1, 3).T
    frequencies = np.repeat(frequencies, 2)
    inverse_width = 1 / np.sqrt(2 * frequencies)
    # The momentum, three curl components, and mass term are separate squares.
    observations = np.vstack((
        -1j * np.sqrt(frequencies / 2) * values,
        SPEED * curls * inverse_width,
        MASS * values * inverse_width,
    ))
    return np.repeat(wave_squared, 2), frequencies, observations


def time_samples(frequencies, observations, order):
    nodes, gauss_weights = np.polynomial.legendre.leggauss(order)
    times = CENTER + HALF_WIDTH * nodes
    weights = HALF_WIDTH * gauss_weights * np.exp(1 - 1 / (1 - nodes**2))
    assert np.all(weights >= 0) and np.any(weights > 0)
    assert np.all((times > 0) & (times < 1))
    phases = np.exp(-1j * times[:, None] * frequencies)
    return weights, observations[None, :, :] * phases[:, None, :]


def number_and_pair(weights, samples):
    weighted = (np.sqrt(weights)[:, None, None] * samples).reshape(-1, samples.shape[-1])
    number = weighted.conj().T @ weighted
    pair = weighted.conj().T @ weighted.conj()
    return number, pair


def apply_field(coefficients, state):
    for index, (coefficient, occupation) in enumerate(zip(coefficients, state)):
        target = list(state)
        target[index] += 1
        yield tuple(target), coefficient.conjugate() * sqrt(occupation + 1)
        if occupation:
            target[index] -= 2
            yield tuple(target), coefficient * sqrt(occupation)


def apply_smeared_square(state, weights, samples):
    output = defaultdict(complex)
    for weight, local_fields in zip(weights, samples):
        for coefficients in local_fields:
            for intermediate, first in apply_field(coefficients, state):
                for target, second in apply_field(coefficients, intermediate):
                    output[target] += weight * first * second / 2
    return output


def check_normal_ordering(number, pair, weights, samples):
    count = number.shape[0]
    vacuum = (0,) * count
    one_particle = [tuple(int(j == i) for j in range(count)) for i in range(count)]
    vacuum_image = apply_smeared_square(vacuum, weights, samples)
    vacuum_scalar = vacuum_image[vacuum]
    assert np.allclose(vacuum_scalar, np.trace(number) / 2, atol=1e-13, rtol=0)
    direct_pair = np.empty_like(pair)
    direct_number = np.empty_like(number)
    for j, state in enumerate(one_particle):
        image = apply_smeared_square(state, weights, samples)
        for i, target in enumerate(one_particle):
            direct_number[i, j] = image[target] - vacuum_scalar * (i == j)
            double_state = tuple(a + b for a, b in zip(state, target))
            direct_pair[i, j] = vacuum_image[double_state] * sqrt(1 + (i == j))
    assert np.allclose(direct_number, number, atol=1e-13, rtol=0)
    assert np.allclose(direct_pair, pair, atol=1e-13, rtol=0)
    unique_pairs = count * (count + 1) // 2
    print(f"normal ordering agrees on {count**2} number and {unique_pairs} pair entries")


def check_padded_resolvents(wave_squared, number):
    identity = np.eye(len(wave_squared))
    probe = identity[:, 0]
    full_resolvent = np.linalg.solve(identity + number, identity)
    diagonal_values = []
    for radius_squared in sorted(set(wave_squared)):
        kept = wave_squared <= radius_squared
        projection = np.diag(kept)
        padded = projection @ number @ projection
        resolvent = np.linalg.solve(identity + padded, identity)
        expected = identity.astype(complex)
        restricted_identity = np.eye(np.sum(kept))
        expected[np.ix_(kept, kept)] = np.linalg.solve(
            restricted_identity + number[np.ix_(kept, kept)], restricted_identity
        )
        assert np.allclose(resolvent, expected, atol=1e-14, rtol=0)
        eigenvalues = np.linalg.eigvalsh(resolvent)
        assert 0 < eigenvalues[0] <= eigenvalues[-1] <= 1 + 1e-13
        diagonal_values.append(float(np.vdot(probe, resolvent @ probe).real))
    assert all(earlier < later for earlier, later in zip(diagonal_values, diagonal_values[1:]))
    assert np.isclose(diagonal_values[-1], np.vdot(probe, full_resolvent @ probe).real)
    print("finite padded resolvent expectations", ", ".join(f"{x:.12f}" for x in diagonal_values))


def main():
    wave_squared, frequencies, observations = point_observations()
    coarse = time_samples(frequencies, observations, 64)
    weights, samples = time_samples(frequencies, observations, 128)
    number, pair = number_and_pair(weights, samples)
    coarse_number, coarse_pair = number_and_pair(*coarse)
    assert np.allclose(number, coarse_number, atol=2e-12, rtol=0)
    assert np.allclose(pair, coarse_pair, atol=2e-12, rtol=0)
    assert np.allclose(number, number.conj().T, atol=1e-13, rtol=0)
    assert np.allclose(pair, pair.T, atol=1e-13, rtol=0)
    eigenvalues = np.linalg.eigvalsh(number)
    assert eigenvalues[0] >= -1e-13 and eigenvalues[-1] > 1e-4
    assert np.linalg.norm(pair) > 1e-4
    print(f"finite point-measure number eigenvalues from {eigenvalues[0]:.7g} to {eigenvalues[-1]:.7g}")
    print(f"pair Hilbert-Schmidt norm {np.linalg.norm(pair):.9g}")
    check_normal_ordering(number, pair, weights, samples)
    check_padded_resolvents(wave_squared, number)


if __name__ == "__main__":
    main()
