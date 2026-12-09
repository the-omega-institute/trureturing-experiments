"""Finite scalar and coupled checks of the instantaneous acoustic energy frame.

Run with Python 3 and NumPy. All oscillators are evolved over 1 <= eta <= 2.
"""

from fractions import Fraction
from itertools import product
from math import ceil, cos, fsum, sin, sqrt
from struct import iter_unpack, pack_into

import numpy as np


SQRT_THREE = sqrt(3)
IDENTITY = np.eye(2)
ZERO = np.zeros((2, 2))
FORM = np.block([[ZERO, IDENTITY], [-IDENTITY, ZERO]])


def beta(transfer):
    split = transfer.shape[0] // 2
    a, b = transfer[:split, :split], transfer[:split, split:]
    c, d = transfer[split:, :split], transfer[split:, split:]
    return (a - d + 1j * (c + b)) / 2


def scalar_frequency_ratio(wave_squared, eta):
    x = wave_squared * eta**2 / 6
    y = x / (1 + x)
    return 1 - 3 * (y + 3 * y**2) / (eta**2 * wave_squared)


def scalar_chart(radius, eta):
    x = radius * eta
    y = x**2 / (6 + x**2)
    factor = -1 / sqrt(2 + x**2 / 3)
    return factor * np.array([[1 + y, x / SQRT_THREE], [-x * y / SQRT_THREE, 2]])


def scalar_transfer(radius):
    phase = radius / SQRT_THREE
    rotation = np.array([[cos(phase), sin(phase)], [-sin(phase), cos(phase)]])
    initial, final = scalar_chart(radius, 1), scalar_chart(radius, 2)
    transfer = np.linalg.solve(final, rotation @ initial)
    initial_scale = scalar_frequency_ratio(radius**2, 1)**0.25
    final_scale = scalar_frequency_ratio(radius**2, 2)**0.25
    into_final = np.diag([final_scale, 1 / final_scale])
    from_initial = np.diag([1 / initial_scale, initial_scale])
    return into_final @ transfer @ from_initial


def check_scalar():
    for wave_squared, eta in product(
        map(Fraction, (1, 3, 16, 257)), (Fraction(1, 2), Fraction(1), Fraction(2))
    ):
        z = 1 / (1 + wave_squared * eta**2 / 6)
        ratio = scalar_frequency_ratio(wave_squared, eta)
        assert ratio == Fraction(1, 3) + Fraction(3, 2) * (z - Fraction(2, 3))**2
        assert ratio >= Fraction(1, 3)
    assert scalar_frequency_ratio(Fraction(3), Fraction(1)) == Fraction(1, 3)

    for radius in (1, 4, 16, 32, 64, 128, 256, 512):
        transfer = scalar_transfer(radius)
        assert abs(np.linalg.det(transfer) - 1) < 1e-13
        scaled = radius**3 * abs(beta(transfer).item())
        assert 0 < scaled < 25
        print(f"scalar r={radius:3d}, r^3 |beta|={scaled:.9g}")


def lattice_shells(radius):
    # Pack signed one-axis counts in base 2^32. The cube count prevents carry.
    assert (2 * radius + 1)**3 < 2**32
    data = bytearray(4 * (radius**2 + 1))
    pack_into("<I", data, 0, 1)
    for coordinate in range(1, radius + 1):
        pack_into("<I", data, 4 * coordinate**2, 2)
    axis = int.from_bytes(data, "little")
    cube = (axis**3).to_bytes(4 * (3 * radius**2 + 1), "little")
    return tuple(count for (count,) in iter_unpack("<I", memoryview(cube)[:4 * (radius**2 + 1)]))


def check_energy_shells():
    radii = (16, 32, 64, 128)
    counts = lattice_shells(radii[-1])
    previous = 8
    for radius in radii:
        def shell_energy(square):
            length = sqrt(square)
            endpoint_frequency = length / SQRT_THREE * sqrt(scalar_frequency_ratio(square, 2))
            return counts[square] * endpoint_frequency * abs(beta(scalar_transfer(length)).item())**2

        increment = fsum(
            shell_energy(square) for square in range(previous**2 + 1, radius**2 + 1)
            if counts[square]
        )
        scaled = radius**2 * increment
        assert 0 < scaled < 300
        print(f"scalar annulus ({previous},{radius}], R^2 times energy={scaled:.9g}")
        previous = radius


def potential(eta):
    angle = 0.42 + 0.7 * (eta - 1)
    cosine, sine = cos(angle), sin(angle)
    turn = np.array([[cosine, -sine], [sine, cosine]])
    eigenvalues = np.array([0.7 + 0.25 * sin(2 * eta), -0.3 + 0.15 * cos(3 * eta)])
    return (turn * eigenvalues) @ turn.T


def rotations(frequencies, duration):
    cosine, sine = np.diag(np.cos(frequencies * duration)), np.diag(np.sin(frequencies * duration))
    return np.block([[cosine, sine], [-sine, cosine]])


def interaction_generator(frequencies, eta):
    root = np.sqrt(frequencies)
    perturbation = -potential(eta) / np.outer(root, root)
    phases = frequencies * (eta - 1)
    cosine, sine = np.cos(phases), np.sin(phases)
    return np.block([
        [-sine[:, None] * perturbation * cosine, -sine[:, None] * perturbation * sine],
        [cosine[:, None] * perturbation * cosine, cosine[:, None] * perturbation * sine],
    ])


def coupled_transfer(frequencies, steps):
    step = 1 / steps
    state = np.eye(4)
    left = interaction_generator(frequencies, 1)
    for index in range(steps):
        middle = interaction_generator(frequencies, 1 + (index + 0.5) * step)
        right = interaction_generator(frequencies, 1 + (index + 1) * step)
        first = left @ state
        second = middle @ (state + step * first / 2)
        third = middle @ (state + step * second / 2)
        fourth = right @ (state + step * third)
        state += step / 6 * (first + 2 * second + 2 * third + fourth)
        left = right
    return rotations(frequencies, 1) @ state


def normalized_endpoint(frequencies, eta):
    stiffness = np.diag(frequencies**2) + potential(eta)
    eigenvalues, vectors = np.linalg.eigh(stiffness)
    assert eigenvalues[0] > 0
    fourth_root = (vectors * eigenvalues**0.25) @ vectors.T
    squared = fourth_root @ fourth_root
    assert np.allclose(squared @ squared, stiffness, atol=1e-9, rtol=5e-14)
    position = fourth_root / np.sqrt(frequencies)
    momentum = np.linalg.inv(fourth_root) * np.sqrt(frequencies)
    frame = np.block([[position, ZERO], [ZERO, momentum]])
    assert np.linalg.norm(frame.T @ FORM @ frame - FORM) < 1e-13
    return frame


def check_coupled():
    before, after = potential(1), potential(2)
    assert np.linalg.norm(before @ after - after @ before) > 0.05
    for speeds in ((0.72, 0.93), (0.8, 0.8)):
        print(f"coupled principal speeds {speeds}")
        for radius in (16, 32, 64, 128, 256):
            frequencies = radius * np.array(speeds)
            steps = ceil(max(frequencies) / 0.08)
            initial = normalized_endpoint(frequencies, 1)
            final = normalized_endpoint(frequencies, 2)
            initial_inverse = np.linalg.inv(initial)
            coarse = final @ coupled_transfer(frequencies, steps) @ initial_inverse
            principal_transfer = coupled_transfer(frequencies, 2 * steps)
            refined = final @ principal_transfer @ initial_inverse
            symplectic_error = np.linalg.norm(refined.T @ FORM @ refined - FORM)
            assert symplectic_error < 1e-9
            scaled = radius**3 * np.linalg.norm(beta(refined))
            principal_scaled = radius**2 * np.linalg.norm(beta(principal_transfer))
            difference = radius**3 * np.linalg.norm(beta(refined) - beta(coarse))
            assert 0 < scaled < 2
            assert difference < 0.001
            print(f"r={radius:3d}, r^3 |beta_energy|_HS={scaled:.9g}, "
                  f"r^2 |beta_principal|_HS={principal_scaled:.9g}, "
                  f"scaled refinement={difference:.3g}, symplectic error={symplectic_error:.3g}")


if __name__ == "__main__":
    check_scalar()
    check_energy_shells()
    check_coupled()
