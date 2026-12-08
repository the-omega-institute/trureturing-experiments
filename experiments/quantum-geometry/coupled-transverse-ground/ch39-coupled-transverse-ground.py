"""Check the logarithmic ground subtraction for a cosine weight at h = 1."""

from collections import Counter
from math import fsum, isqrt, log, pi, sqrt
from pathlib import Path
from runpy import run_path

import numpy as np


PARENT = Path(__file__).resolve().parent.parent
SIBLING = PARENT / "coupled-transverse-unequal" / "ch39-coupled-transverse-unequal.py"
if not SIBLING.is_file():
    SIBLING = PARENT / f"ch39-{SIBLING.parent.name}" / SIBLING.name

MATCHING = run_path(str(SIBLING))
doubled_form = MATCHING["doubled_form"]
match = MATCHING["match"]
SPEEDS = MATCHING["SPEEDS"]
COUPLING = MATCHING["COUPLING"]
SYMPLECTIC_SIGN = MATCHING["SYMPLECTIC_SIGN"]


def transverse_shells(radius):
    """Count signed transverse lattice momenta of each squared length."""
    multiplicities = Counter()
    for y in range(-radius, radius + 1):
        max_z = isqrt(radius**2 - y**2)
        for z in range(-max_z, max_z + 1):
            multiplicities[y**2 + z**2] += 1
    return multiplicities


def screen_energies(longitudinal, transverse_squared, epsilon):
    """Compute the ground energies of both polarization screens of one chain."""
    mode_squares = [x**2 + transverse_squared for x in longitudinal]
    frames = [match(squared)[0] for squared in mode_squares]
    size = 4 * len(longitudinal)
    diagonal = np.zeros((size, size), dtype=complex)
    reference_trace = []
    for index, (squared, frame) in enumerate(zip(mode_squares, frames)):
        block = frame.conj().T @ doubled_form(squared, squared, 1, squared) @ frame
        start = 4 * index
        diagonal[start:start + 4, start:start + 4] = block
        reference_trace.append(np.trace(block[:2, :2]).real)
    # The cosine has zero mean, so only the homogeneous matched blocks enter this trace.
    reference_trace = fsum(reference_trace)
    sign = np.tile(SYMPLECTIC_SIGN.diagonal(), len(longitudinal))

    energies = []
    for in_plane in (False, True):
        hessian = diagonal.copy()
        for index, (x, next_x) in enumerate(zip(longitudinal, longitudinal[1:])):
            if next_x - x != 1:
                continue
            left, right = mode_squares[index:index + 2]
            dot = x * next_x + transverse_squared
            radius_product = sqrt(left * right)
            overlap, curl = (dot / radius_product, radius_product) if in_plane else (1, dot)
            link = frames[index].conj().T @ doubled_form(
                left, right, overlap, curl
            ) @ frames[index + 1]
            link *= epsilon / 2
            start = 4 * index
            hessian[start:start + 4, start + 4:start + 8] = link
            hessian[start + 4:start + 8, start:start + 4] = link.conj().T
        eigenvalues, basis = np.linalg.eigh(hessian)
        assert eigenvalues[0] > 0
        root = (basis * np.sqrt(eigenvalues)) @ basis.conj().T
        symplectic = np.linalg.eigvalsh((root * sign) @ root)
        half = size // 2
        assert symplectic[half - 1] < 0 < symplectic[half]
        energies.append((fsum(symplectic[half:]) - reference_trace) / 2)
    return energies


def ground_energy(radius, epsilon):
    contributions = []
    for transverse_squared, count in transverse_shells(radius).items():
        edge = isqrt(radius**2 - transverse_squared)
        longitudinal = [
            x for x in range(-edge, edge + 1) if x**2 + transverse_squared > 0
        ]
        energies = screen_energies(longitudinal, transverse_squared, epsilon)
        contributions.extend(count * energy for energy in energies)
    return fsum(contributions)


def logarithmic_coefficient(epsilon):
    speed_a, speed_y = SPEEDS
    speed_sum = speed_a + speed_y
    root = sqrt(1 - epsilon**2)
    return pi * (
        speed_sum / 30 * (1 / root - 1)
        + COUPLING**2 * speed_a * speed_y / (3 * speed_sum**3) * (1 - root)
    )


def main():
    assert abs(ground_energy(4, 0)) < 1e-10
    epsilon = 0.6
    radii = (8, 16, 32)
    energies = [ground_energy(radius, epsilon) for radius in radii]
    predicted_increment = -logarithmic_coefficient(epsilon) * log(2)
    print(f"predicted energy increment per doubling={predicted_increment:.8f}")
    for radius, energy in zip(radii, energies):
        print(f"R={radius}, ground energy={energy:.8f}")
    ratios = [
        (upper - lower) / predicted_increment
        for lower, upper in zip(energies, energies[1:])
    ]
    for ratio in ratios:
        print(f"doubling increment divided by prediction={ratio:.8f}")
    assert all(energy < 0 for energy in energies)
    assert all(abs(ratio - 1) < 0.04 for ratio in ratios)


if __name__ == "__main__":
    main()
