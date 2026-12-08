"""Check radiation small divisors and fixed-input pair creation.

Run with Python 3 and NumPy. The cutoff uses all three momentum lengths.
Resonances are classified with integer products before division.
"""

from itertools import permutations
from math import pi, sqrt

import numpy as np


SOUND_SPEED = 1 / sqrt(3)
COUPLING, VOLUME = 0.4, 7


def detuning(p_length, q_length, k_length, dot, cross_squared):
    # Rationalize the whole triangle gap. Only the nonnegative-dot branch
    # also needs rationalization of the difference |p||q| - p.q.
    product = p_length * q_length
    alignment = np.array(product - dot, dtype=float)
    np.divide(cross_squared, product + dot, out=alignment, where=(dot >= 0))
    return 2 * SOUND_SPEED * alignment / (p_length + q_length + k_length)


def ordered_vertex(p_length, q_length, k_length, pq, kp, kq):
    omega_p, omega_q, omega_k = SOUND_SPEED * p_length, SOUND_SPEED * q_length, SOUND_SPEED * k_length
    product = omega_p * omega_q * omega_k
    bracket = omega_k * pq + omega_p * kq + omega_q * kp - 3 * product
    return -1j * COUPLING * bracket / (2 * np.sqrt(2 * VOLUME * product))


def triple_data(p, q):
    p, q = np.array(p), np.array(q)
    k = p + q
    lengths = np.linalg.norm(p), np.linalg.norm(q), np.linalg.norm(k)
    dots = np.dot(p, q), np.dot(k, p), np.dot(k, q)
    cross = np.cross(p, q)
    return lengths, dots, np.dot(cross, cross)


def check_vertex_and_occupations():
    for p, q in (((1, 2, 0), (2, 0, 1)), ((1, 1, 0), (1, 1, 0)), ((6, 1, 0), (-5, -1, 0))):
        lengths, dots, _ = triple_data(p, q)
        k = tuple(a + b for a, b in zip(p, q))
        creator, annihilator = -1, 1
        legs = ((creator, k), (annihilator, p), (annihilator, q))
        value = 0j
        for assignment in sorted(set(permutations(legs))):
            factors = []
            for sign, vector in assignment:
                omega = SOUND_SPEED * np.linalg.norm(vector)
                field = 1 / sqrt(2 * VOLUME * omega)
                factors.append((-1j * sign * omega * field, 1j * sign * np.array(vector) * field))
            first, second, third = factors
            value += COUPLING * VOLUME * first[0] * (
                np.dot(second[1], third[1]) - second[0] * third[0]
            )
        multiplicity = 1 if p == q else 2
        np.testing.assert_allclose(value, multiplicity * ordered_vertex(*lengths, *dots), rtol=2e-14)

        # Apply both creation operators to vacuum in the output modes.
        occupations = {}
        creation_norm_squared = 1
        for mode in (p, q):
            occupations[mode] = occupations.get(mode, 0) + 1
            creation_norm_squared *= occupations[mode]
        assert multiplicity**2 * creation_norm_squared == (2 if p == q else 4)
    print("three field-permutation checks and both two-phonon occupation factors agree")


def check_small_divisors():
    predicted_gap = 2 * SOUND_SPEED
    predicted_divided = 3 * abs(COUPLING) * sqrt(SOUND_SPEED) / (4 * sqrt(2 * VOLUME))
    errors = []
    for n in (8, 32, 128, 512, 2048, 8192, 32768):
        lengths, dots, cross_squared = triple_data((n, 1, 0), (n + 1, 1, 0))
        assert cross_squared == 1
        assert max(lengths) == lengths[2]
        cutoff = lengths[2]
        gap = detuning(*lengths, dots[0], cross_squared)
        scaled_gap = cutoff**3 * gap
        divided = abs(ordered_vertex(*lengths, *dots)) / gap / cutoff**4.5
        assert scaled_gap * (1 + gap / (2 * SOUND_SPEED * cutoff)) >= predicted_gap * (1 - 1e-14)
        errors.append(max(abs(scaled_gap / predicted_gap - 1), abs(divided / predicted_divided - 1)))
        print(f"n={n:5d}, R^3 detuning={scaled_gap:.10f}, |vertex/detuning| / R^(9/2)={divided:.10f}")
    assert errors[-1] < 1e-8
    assert all(later < earlier for earlier, later in zip(errors, errors[1:]))
    print(f"predictions 2c={predicted_gap:.10f}, divided coefficient={predicted_divided:.10f}")


def check_triple_cutoffs():
    for cutoff in (4, 6, 8):
        coordinate_axis = np.arange(-cutoff, cutoff + 1)
        points = np.stack(np.meshgrid(*([coordinate_axis] * 3), indexing="ij"), axis=-1).reshape(-1, 3)
        squares = np.sum(points**2, axis=1)
        p_in_ball = (squares > 0) & (squares <= cutoff**2)
        points, squares = points[p_in_ball], squares[p_in_ball]
        lengths = np.sqrt(squares)
        minimum = np.inf
        for p, p_square, p_length in zip(points, squares, lengths):
            dot = points @ p
            k_square = p_square + squares + 2 * dot
            cross_squared = p_square * squares - dot**2
            resonant = (dot > 0) & (cross_squared == 0)
            accepted = (k_square > 0) & (k_square <= cutoff**2) & ~resonant
            gap = detuning(
                p_length, lengths[accepted], np.sqrt(k_square[accepted]), dot[accepted], cross_squared[accepted]
            )
            assert np.all(gap > 0)
            assert np.all(
                cutoff**3 * gap * (1 + gap / (2 * SOUND_SPEED * cutoff)) >= 2 * SOUND_SPEED * (1 - 1e-14)
            )
            minimum = min(minimum, np.min(gap, initial=np.inf))
        assert np.isfinite(minimum)
        print(f"full triple cutoff R={cutoff}, R^3 times minimum nonresonant detuning={cutoff**3 * minimum:.8f}")


def projected_shells(k, maximum):
    k_x, k_y, k_z = k
    k_square = k_x**2 + k_y**2 + k_z**2
    k_length = sqrt(k_square)
    coordinates = np.arange(-maximum, maximum + 1)
    y, z = np.meshgrid(coordinates, coordinates, indexing="ij")
    shells = np.zeros(maximum**2 + 1)
    multiplicities = np.zeros(maximum**2 + 1, dtype=np.int64)
    deleted_resonant = 0
    for x in coordinates:
        if 2 * x > k_x:
            continue
        unordered = (2 * x < k_x) | (2 * y < k_y) | ((2 * y == k_y) & (2 * z <= k_z))
        p_square = x**2 + y**2 + z**2
        kp = k_x * x + k_y * y + k_z * z
        q_square = k_square + p_square - 2 * kp
        radius_squared = np.maximum(p_square, q_square)
        inside = unordered & (p_square > 0) & (q_square > 0) & (radius_squared <= maximum**2)
        pq = kp - p_square
        cross_squared = p_square * q_square - pq**2
        resonant = (pq > 0) & (cross_squared == 0)
        deleted_resonant += np.count_nonzero(inside & resonant)
        accepted = inside & ~resonant

        p_length, q_length = np.sqrt(p_square[accepted]), np.sqrt(q_square[accepted])
        gap = detuning(p_length, q_length, k_length, pq[accepted], cross_squared[accepted])
        assert np.all(gap > 0)
        coefficient = ordered_vertex(p_length, q_length, k_length, pq[accepted], kp[accepted], k_square - kp[accepted])
        diagonal = (2 * x == k_x) & (2 * y == k_y) & (2 * z == k_z)
        assert not np.any(diagonal & accepted)
        pair_weights = np.where(diagonal[accepted], 2, 4)
        indices = radius_squared[accepted]
        shells += np.bincount(indices, weights=pair_weights * np.abs(coefficient / gap)**2, minlength=maximum**2 + 1)
        multiplicities += np.bincount(indices, minlength=maximum**2 + 1)
    return np.cumsum(shells), np.cumsum(multiplicities), deleted_resonant


def check_fixed_input(k, expected_resonant):
    radii = (16, 32, 64, 96, 128)
    weights, counts, deleted_resonant = projected_shells(k, radii[-1])
    assert deleted_resonant == expected_resonant
    expected = pi * COUPLING**2 * np.linalg.norm(k) / (3 * VOLUME * SOUND_SPEED**3)
    errors = []
    print(f"fixed incoming k={k}, analytic coefficient={expected:.9f}, exact resonances excluded={deleted_resonant}")
    for cutoff in radii:
        coefficient = weights[cutoff**2] / cutoff**3
        errors.append(abs(coefficient / expected - 1))
        print(f"R={cutoff:3d}, pairs={counts[cutoff**2]:8d}, projected norm squared / R^3={coefficient:.9f}")
    assert errors[-1] < 0.05 and errors[-1] < errors[0] / 3


if __name__ == "__main__":
    check_vertex_and_occupations()
    check_small_divisors()
    check_triple_cutoffs()
    check_fixed_input((1, 0, 0), expected_resonant=0)
    check_fixed_input((4, 4, 0), expected_resonant=2)
