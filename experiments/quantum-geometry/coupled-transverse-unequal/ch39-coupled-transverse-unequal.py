"""Check the unequal-speed matched pair symbol and homogeneous squeeze."""

from functools import lru_cache

import numpy as np


SPEEDS = np.array([0.57, 0.81])
COUPLING = 0.65
REFERENCE_MASSES_SQUARED = np.array([0.8, 1.2])
MASS_MATRIX = np.diag([0.9, 2.2])
IDENTITY = np.eye(2)
GYRO = np.array([[0, -1], [1, 0]])
SYMPLECTIC_SIGN = np.diag([1, 1, -1, -1])


def frame(radial_squared):
    frequency = np.sqrt(SPEEDS**2 * radial_squared + REFERENCE_MASSES_SQUARED)
    q = np.diag(1 / np.sqrt(2 * frequency))
    p = np.diag(np.sqrt(frequency / 2))
    return np.block([[q, q], [-1j * p, 1j * p]])


def doubled_form(r_squared, s_squared, overlap, curl_overlap):
    cross = COUPLING * overlap * GYRO / 2
    position = np.diag(SPEEDS**2 * curl_overlap) + overlap * MASS_MATRIX
    canonical = np.block([[position, cross.T], [cross, overlap * IDENTITY]])
    return frame(r_squared).conj().T @ canonical @ frame(s_squared) / 2


@lru_cache(maxsize=None)
def match(radial_squared):
    homogeneous = doubled_form(radial_squared, radial_squared, 1, radial_squared)
    roots, eigenvectors = np.linalg.eig(SYMPLECTIC_SIGN @ homogeneous)
    assert np.max(np.abs(roots.imag)) < 1e-10
    negative = eigenvectors[:, roots.real < 0]
    assert negative.shape == (4, 2)
    z = negative[:2] @ np.linalg.inv(negative[2:])
    assert np.linalg.norm(z - z.T) < 1e-10
    roots, basis = np.linalg.eigh(IDENTITY - z @ z.conj().T)
    p = (basis / np.sqrt(roots)) @ basis.conj().T
    q = p @ z
    reference_from_matched = np.block([[p, q], [q.conj(), p.conj()]])
    matched = reference_from_matched.conj().T @ homogeneous @ reference_from_matched
    assert np.linalg.norm(matched[:2, 2:]) < 1e-10
    assert np.linalg.norm(
        reference_from_matched @ SYMPLECTIC_SIGN @ reference_from_matched.conj().T
        - SYMPLECTIC_SIGN
    ) < 1e-10
    return reference_from_matched, z


def pair(k, j, overlap, curl_overlap):
    r_squared, s_squared = int(k @ k), int(j @ j)
    left, _ = match(r_squared)
    right, _ = match(s_squared)
    transformed = left.conj().T @ doubled_form(r_squared, s_squared, overlap, curl_overlap) @ right
    return transformed[:2, 2:]


def directional_error(direction, harmonic, n):
    k = n * np.array(direction)
    j = k - harmonic
    r, s = np.linalg.norm(k), np.linalg.norm(j)
    axial = (k / r) @ harmonic
    transverse = harmonic @ harmonic - axial**2
    gyro = 1j * COUPLING * np.sqrt(np.prod(SPEEDS)) / np.sum(SPEEDS) * axial * GYRO
    errors = []
    for overlap, curl_overlap, sign in (
        (1.0, k @ j, -1),
        (k @ j / (r * s), r * s, 1),
    ):
        predicted = (gyro + sign * transverse * np.diag(SPEEDS) / 2) / 4
        actual = r * pair(k, j, overlap, curl_overlap)
        errors.append(np.linalg.norm(actual - predicted) / np.linalg.norm(predicted))
    return float(max(errors))


def main():
    numerator = SPEEDS[:, None] - SPEEDS[None, :]
    predicted_z = -1j * COUPLING * numerator * GYRO / (
        4 * np.sum(SPEEDS) * np.sqrt(np.prod(SPEEDS))
    )
    z_errors = []
    for r in (16, 64, 1024):
        _, z = match(r**2)
        z_errors.append(float(np.linalg.norm(r * z - predicted_z) / np.linalg.norm(predicted_z)))
    assert z_errors[2] < z_errors[1] < z_errors[0] and z_errors[-1] < 0.02
    print(f"homogeneous squeeze relative errors={z_errors}")

    harmonic = np.array([1, 0, 0])
    for direction in ((1, 0, 0), (0, 1, 0), (1, 2, 3)):
        errors = [directional_error(direction, harmonic, n) for n in (16, 64, 256)]
        assert errors[2] < errors[1] < errors[0] and errors[-1] < 0.02
        print(f"direction={direction}, matched pair relative errors={errors}")


if __name__ == "__main__":
    main()
