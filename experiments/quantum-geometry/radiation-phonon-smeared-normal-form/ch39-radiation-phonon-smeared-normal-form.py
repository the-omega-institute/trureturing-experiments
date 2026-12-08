"""Gaussian replay for two time-smeared radiation normal forms.

Run with Python 3 and NumPy. The Fourier profiles exp(-s^2/2) and
i*s*exp(-s^2/2) are Schwartz fixtures for the two mean conditions.
"""

from itertools import product
from math import ceil, floor, fsum, pi, sqrt

import numpy as np


SOUND_SPEED = 1 / sqrt(3)
COUPLING, VOLUME = 0.4, 7


def transverse_counts(radius_squared):
    radius = ceil(sqrt(radius_squared))
    squares = np.arange(-radius, radius + 1, dtype=np.int64)**2
    return np.bincount((squares[:, None] + squares[None, :]).ravel())[:radius_squared + 1]


def square_lattice_constant():
    # 4 zeta(2) beta(2), with an alternating-series bound for beta(2).
    terms = 10000
    catalan = fsum((-1)**index / (2 * index + 1)**2 for index in range(terms))
    analytic = 4 * (pi**2 / 6) * catalan
    series_error = 4 * (pi**2 / 6) / (2 * terms + 1)**2
    radius = 128
    squares = np.arange(1, radius**2 + 1)
    partial = np.sum(transverse_counts(radius**2)[1:] / squares**2)
    cell_radius = 1 / sqrt(2)
    tail_bound = pi * (1 + cell_radius / radius)**4 / (radius - cell_radius)**2
    assert partial < analytic - series_error < analytic + series_error < partial + tail_bound
    return analytic


def allowable_box(incoming, max_gap):
    # |p|+|q| <= incoming + max_gap/c defines an ellipsoid with axial foci.
    extra = max_gap / SOUND_SPEED
    outer_longitudinal = floor(extra / 2)
    transverse_square = floor(extra * (2 * incoming + extra) / 4)
    return outer_longitudinal, transverse_square


def smeared_norms(incoming, max_gap):
    outside, transverse_square = allowable_box(incoming, max_gap)
    all_counts = transverse_counts(transverse_square)
    squares = np.flatnonzero(all_counts)
    counts = all_counts[squares]
    nonzero_mean, derivative_mean = 0.0, 0.0
    resonant_count = 0
    for longitudinal in range(-outside, incoming // 2 + 1):
        other_longitudinal = incoming - longitudinal
        axial_weight = 1 if longitudinal == other_longitudinal else 2
        momentum_dot = longitudinal * other_longitudinal - squares
        cross_squared = incoming**2 * squares
        nonzero = (longitudinal != 0) | (squares != 0)
        resonant = (momentum_dot > 0) & (cross_squared == 0)
        resonant_count += axial_weight * np.count_nonzero(resonant)
        selected = nonzero & ~resonant
        assert not np.any((longitudinal == other_longitudinal) & (squares == 0) & selected)

        p_length = np.sqrt(longitudinal**2 + squares[selected])
        q_length = np.sqrt(other_longitudinal**2 + squares[selected])
        pq = momentum_dot[selected]
        product_length = p_length * q_length
        alignment = product_length - pq
        # The cross product gives the stable small difference |p||q| - p.q.
        np.divide(cross_squared[selected], product_length + pq, out=alignment, where=(pq >= 0))
        gap = 2 * SOUND_SPEED * alignment / (p_length + q_length + incoming)
        assert (gap > 0).all()

        keep = gap <= max_gap
        bracket = p_length * other_longitudinal + q_length * longitudinal - alignment
        vertex_squared = COUPLING**2 * incoming * bracket**2 / (8 * VOLUME * SOUND_SPEED * product_length)
        gaussian_weight = np.exp(-gap[keep]**2)
        # Sum over ordered distinct pairs, with factor two for creation amplitudes.
        weighted = 2 * axial_weight * counts[selected][keep] * vertex_squared[keep] * gaussian_weight
        nonzero_mean += np.sum(weighted / gap[keep]**2)
        derivative_mean += np.sum(weighted)
    assert resonant_count == incoming - 1
    return np.array([nonzero_mean, derivative_mean])


def check_small_input():
    # Independent coordinate sum using the original vertex and direct triangle gap.
    incoming, max_gap = 8, 4
    outside, transverse_square = allowable_box(incoming, max_gap)
    transverse_cutoff = ceil(sqrt(transverse_square))
    coordinates = range(-transverse_cutoff, transverse_cutoff + 1)
    expected = np.zeros(2)
    for j, y, z in product(range(-outside, incoming + outside + 1), coordinates, coordinates):
        square = y**2 + z**2
        if square > transverse_square or (square == 0 and 0 <= j <= incoming):
            continue
        other_j = incoming - j
        p_length, q_length = sqrt(j**2 + square), sqrt(other_j**2 + square)
        omega_p, omega_q, omega_k = SOUND_SPEED * np.array([p_length, q_length, incoming])
        gap = omega_p + omega_q - omega_k
        if gap > max_gap:
            continue
        product_omega = omega_p * omega_q * omega_k
        numerator = (
            omega_k * (j * other_j - square)
            + omega_p * incoming * other_j
            + omega_q * incoming * j
            - 3 * product_omega
        )
        vertex = -1j * COUPLING * numerator / (2 * sqrt(2 * VOLUME * product_omega))
        gaussian = np.exp(-gap**2 / 2)
        derivative_window = 1j * gap * gaussian
        expected += 2 * np.abs(vertex / gap * np.array([gaussian, derivative_window]))**2
    np.testing.assert_allclose(smeared_norms(incoming, max_gap), expected, rtol=5e-14)


def main():
    check_small_input()
    lattice_constant = square_lattice_constant()
    limits = np.array([
        9 * COUPLING**2 * SOUND_SPEED * lattice_constant / (35 * VOLUME),
        3 * pi * COUPLING**2 * SOUND_SPEED**2 * (sqrt(pi) / 2) / (5 * VOLUME),
    ])
    print(f"predicted constants {limits[0]:.10f} and {limits[1]:.10f}")
    relative_errors = []
    for incoming in (32, 64, 128, 256, 512, 1024, 2048, 4096):
        normalization = np.array([float(incoming)**6, float(incoming)**5])
        scaled = smeared_norms(incoming, 8) / normalization
        relative_errors.append(np.abs(scaled / limits - 1))
        print(f"N={incoming:4d}, mean-window norm^2/N^6={scaled[0]:.10f}, derivative-window norm^2/N^5={scaled[1]:.10f}")
    assert np.all(relative_errors[-1] < 0.002)
    assert np.all(relative_errors[-1] < relative_errors[0] / 8)
    narrower = smeared_norms(incoming, 5) / normalization
    np.testing.assert_allclose(narrower, scaled, rtol=3e-11, atol=0)
    print(f"relative changes widening the detuning cutoff from 5 to 8: {np.abs(narrower / scaled - 1)}")


if __name__ == "__main__":
    main()
