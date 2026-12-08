"""Test the exact homogeneous match and directional two-species pair coefficients."""

from functools import lru_cache

import numpy as np


SPEED = 0.8
COUPLING = 0.65
REFERENCE_MASS_SQUARED = 1.2
MASS_MATRIX = np.diag([0.9, 2.2])
SPECIES_IDENTITY = np.eye(2)
ROTATION = np.array([[0, -1], [1, 0]])
SYMPLECTIC_SIGN = np.diag([1, 1, -1, -1])


def oscillator_frame(squared_length):
    frequency = np.sqrt(SPEED**2 * squared_length + REFERENCE_MASS_SQUARED)
    q = SPECIES_IDENTITY / np.sqrt(2 * frequency)
    p = SPECIES_IDENTITY * np.sqrt(frequency / 2)
    return np.block([[q, q], [-1j * p, 1j * p]])


def doubled_weight(k_squared, j_squared, overlap, curl_overlap):
    cross = (COUPLING / 2) * overlap * ROTATION
    position = SPEED**2 * curl_overlap * SPECIES_IDENTITY + overlap * MASS_MATRIX
    real_form = np.block([[position, cross.T], [cross, overlap * SPECIES_IDENTITY]])
    left = oscillator_frame(k_squared)
    right = oscillator_frame(j_squared)
    return left.conj().T @ real_form @ right / 2


@lru_cache(maxsize=None)
def homogeneous_match(squared_length):
    form = doubled_weight(squared_length, squared_length, 1, squared_length)
    roots, eigenvectors = np.linalg.eig(SYMPLECTIC_SIGN @ form)
    assert np.max(np.abs(roots.imag)) < 1e-10
    negative = eigenvectors[:, roots.real < 0]
    assert negative.shape == (4, 2)
    squeeze = negative[:2] @ np.linalg.inv(negative[2:])
    assert np.linalg.norm(squeeze - squeeze.T) < 1e-10
    inverse_norm, diagonalizer = np.linalg.eigh(
        SPECIES_IDENTITY - squeeze @ squeeze.conj().T
    )
    p = (diagonalizer / np.sqrt(inverse_norm)) @ diagonalizer.conj().T
    q = p @ squeeze
    normal_to_reference = np.block([[p, q], [q.conj(), p.conj()]])
    normalized = normal_to_reference.conj().T @ form @ normal_to_reference
    assert np.linalg.norm(normalized[:2, 2:]) < 1e-10
    assert np.linalg.norm(
        normal_to_reference @ SYMPLECTIC_SIGN @ normal_to_reference.conj().T
        - SYMPLECTIC_SIGN
    ) < 1e-10
    return normal_to_reference


def actual_pair(k, j, overlap, curl_overlap):
    k_squared, j_squared = int(k @ k), int(j @ j)
    weight = doubled_weight(k_squared, j_squared, overlap, curl_overlap)
    return (
        homogeneous_match(k_squared).conj().T @ weight @ homogeneous_match(j_squared)
    )[:2, 2:]


def directional_error(direction, harmonic, multiplier):
    k = multiplier * np.array(direction)
    j = k - harmonic
    radius, j_radius = np.linalg.norm(k), np.linalg.norm(j)
    u = k / radius
    axial = u @ harmonic
    transverse = harmonic @ harmonic - axial**2
    rotation = 1j * COUPLING * axial * ROTATION / 2
    errors = []
    for overlap, curl_overlap, sign in (
        (1.0, k @ j, -1),
        (k @ j / (radius * j_radius), radius * j_radius, 1),
    ):
        expected = (rotation + sign * SPEED * transverse * SPECIES_IDENTITY / 2) / 4
        observed = radius * actual_pair(k, j, overlap, curl_overlap)
        errors.append(np.linalg.norm(observed - expected) / np.linalg.norm(expected))
    return max(errors)


def main():
    harmonic = np.array([1, 0, 0])
    for direction in ((1, 0, 0), (0, 1, 0), (1, 2, 3)):
        errors = [directional_error(direction, harmonic, n) for n in (16, 64, 256)]
        assert errors[2] < errors[1] < errors[0]
        assert errors[-1] < 0.008
        print(f"direction={direction}, relative errors={errors[0]:.6f}, "
              f"{errors[1]:.6f}, {errors[2]:.6f}")


if __name__ == "__main__":
    main()
