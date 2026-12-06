"""Check the native rows that determine the axial threshold."""

from fractions import Fraction
from itertools import product
from math import sqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb, ctx
from scipy.optimize import brentq


def odd_row(left, right):
    return tuple(Fraction(-left[0] * right[k] - right[0] * left[k], 8) for k in (1, 2, 3))


def real_factor(pair):
    return any(factor[1:] == (0, 0, 0) for factor in pair)


def active_mixed_row(left, right, axis, direction, axial_sign):
    row = odd_row(left, right)
    horizontal = direction * row[axis - 1]
    axial = axial_sign * row[2]
    if abs(horizontal) != 1 or horizontal != axial:
        return None
    left_component = direction * left[axis]
    right_component = direction * right[axis]
    coefficient = Fraction(
        2 * (left_component * right_component - left[0] * right[0])
        + axial_sign * (left_component * right[3] + right_component * left[3]),
        16,
    )
    return horizontal * row[2 - axis], abs(coefficient)


def verify_rows(hamilton):
    signs = tuple(product((-1, 1), repeat=3))
    trigrams = [(1, *sign) for sign in signs]
    native = set(product({hamilton(a, b) for a, b in product(trigrams, repeat=2)}, repeat=2))
    ctx.prec = 160
    logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
    actual = {}
    for index, zero in enumerate(acb.zeta_zeros(1, 142), 1):
        phases = [(zero.imag * log_prime).cos() for log_prime in logs]
        assert all(not phase.contains(0) for phase in phases)
        word = [1 if phase > 0 else -1 for phase in phases]
        a, b, c, d = [(1, *word[offset:offset + 3]) for offset in (0, 3, 6, 9)]
        actual[index] = hamilton(c, a), hamilton(d, b)

    doubled_coordinates = {13: 1, 22: 0, 142: 2}
    for index, coordinate in doubled_coordinates.items():
        left, right = actual[index]
        row = odd_row(left, right)
        assert abs(row[coordinate]) == 2 and all(row[j] == 0 for j in range(3) if j != coordinate)
        assert any(factor[0] == 4 and factor[1:] == (0, 0, 0) for factor in (left, right))
        assert all(abs(odd_row(*actual[i])[coordinate]) < 2 for i in range(1, index))

    assert all(max(map(abs, row)) <= 1 or sum(map(abs, row)) == 2 and 2 in tuple(map(abs, row))
               for row in (odd_row(left, right) for left, right in native))
    for left, right in native:
        row = odd_row(left, right)
        if max(map(abs, row)) == 2:
            assert real_factor((left, right))
        if all(abs(item) == 1 for item in row) and not real_factor((left, right)):
            assert left[1:] == tuple(-right[0] * value for value in row)
            assert right[1:] == tuple(-left[0] * value for value in row)

    corners = {}
    paired_corner_first = {}
    for index, pair in actual.items():
        row = odd_row(*pair)
        if all(abs(item) == 1 for item in row):
            paired_corner_first.setdefault(max(row, tuple(-item for item in row)), index)
        if not real_factor(pair) or not all(abs(item) == 1 for item in row):
            continue
        sign = -row[0] * Fraction(pair[0][0] * pair[1][0], 8)
        corners.setdefault((row[0] * row[1], row[0] * row[2], sign), index)
    assert corners == {
        (-1, -1, -1): 12, (-1, -1, 1): 59, (-1, 1, -1): 19, (-1, 1, 1): 79,
        (1, -1, -1): 118, (1, -1, 1): 5, (1, 1, -1): 20, (1, 1, 1): 18,
    }
    assert {sigma: max(index for (_, axial, even), index in corners.items() if even == sigma * axial)
            for sigma in (-1, 1)} == {-1: 59, 1: 118}
    assert paired_corner_first == {
        (1, 1, -1): 5, (1, -1, -1): 12, (1, 1, 1): 18, (1, -1, 1): 19,
    }
    assert all(real_factor(actual[index]) for index in paired_corner_first.values())
    for axis, direction, axial_sign in product((1, 2), (-1, 1), (-1, 1)):
        entries = [entry for left, right in native
                   if (entry := active_mixed_row(left, right, axis, direction, axial_sign)) is not None]
        assert max(magnitude for _, magnitude in entries) == 1
        assert all(entry[1] <= Fraction(1, 2) for pair in native
                   if not real_factor(pair)
                   if (entry := active_mixed_row(*pair, axis, direction, axial_sign)) is not None)
        witnesses = {
            slope for index in (5, 12, 18, 19)
            if (entry := active_mixed_row(*actual[index], axis, direction, axial_sign)) is not None
            for slope, magnitude in [entry] if magnitude == 1
        }
        assert witnesses == {-1, 1}
    for diagonal in (-1, 1):
        for pair in native:
            if real_factor(pair):
                continue
            left, right = pair
            row = odd_row(left, right)
            if abs(row[0] + diagonal * row[1]) != 2:
                continue
            numerator = ((left[1] + diagonal * left[2]) * (right[1] + diagonal * right[2])
                         - 2 * left[0] * right[0])
            assert abs(Fraction(numerator, 16)) <= Fraction(1, 2)


def verify_exact_radius_shooting(directory, hamilton):
    geometry = run_path(str(directory / "intrinsic-thin-matched-geodesics.py"))
    geometry |= run_path(str(directory / "cubic-clock-fibre-intrinsic-joins.py"))
    induced = run_path(str(directory / "cubic-clock-fibre-full-induced-readout.py"))
    trigrams = [(1, *signs) for signs in product((-1, 1), repeat=3)]
    factors = np.array(sorted({hamilton(a, b) for a, b in product(trigrams, repeat=2)})) / 4
    scalars, vectors = factors[:, 0], factors[:, 1:]
    odd = -2 * (scalars[:, None, None] * vectors[None, :, :]
                + scalars[None, :, None] * vectors[:, None, :])
    eta = geometry["ETA"]
    axial_threshold = (1 - eta) * sqrt(2) * (1 - eta**2) / 12
    height, axial_direction = np.eye(4)[1], np.eye(3)[2]
    scale = 0.23
    vertices = geometry["cubic_template"](directory, scale)
    controls = geometry["symmetric_clock_fibre"](vertices, scale, geometry["unit"])

    def find_lifts(multiplier):
        once, twice, _ = induced["match_length_and_first_join"](
            scale, controls, geometry, height, eta, multiplier * axial_threshold * scale**2
        )
        return (induced["spin_measurements"](once, geometry, height),
                induced["spin_measurements"](twice, geometry, height))

    def gap_ratio_defect(multiplier):
        (w1, v1z, r1), (w2, v2z, r2) = find_lifts(multiplier)
        return abs(r1 - r2) / abs(w1 * v1z - w2 * v2z) - 1

    middle = brentq(gap_ratio_defect, 0.5, 2, xtol=1e-5)
    observed_regimes = []
    for multiplier in (0.5, middle, 2):
        (w1, v1z, r1), (w2, v2z, r2) = find_lifts(multiplier)
        delta_radius = r1 - r2
        g = abs(delta_radius)
        z1, z2 = w1 * v1z, w2 * v2z
        z = abs(z1 - z2)
        # Evaluate the scalar difference via the weighted Spin norm to avoid cancellation.
        delta_scalar_squared = -(delta_radius * (r1 + r2) + (z1 - z2) * (z1 + z2)) / (w1*w1 + w2*w2 - 1)
        q = z + abs(delta_scalar_squared)
        if g > q:
            ratio = q / g
            orientation = np.array([sqrt(2 - ratio**2) + ratio, sqrt(2 - ratio**2) - ratio, 0]) / 2
            expected = q + sqrt(2*g*g - q*q)
            observed_regimes.append("balanced")
        else:
            orientation = np.eye(3)[0]
            expected = max(2*z, g + q)
            observed_regimes.append("axial" if expected == 2*z else "mixed")

        first_vector = (r1 / w1) * orientation + v1z * axial_direction
        second_vector = (r2 / w2) * orientation + v2z * axial_direction
        delta_vector = (
            (delta_radius / w1 - r2 * delta_scalar_squared / (w1*w2*(w1+w2))) * orientation
            + (v1z - v2z) * axial_direction
        )
        delta_weighted = delta_radius * orientation + (z1 - z2) * axial_direction
        even = 2 * (
            np.outer(scalars, scalars) * delta_scalar_squared
            + np.outer(vectors @ delta_vector, vectors @ first_vector)
            + np.outer(vectors @ second_vector, vectors @ delta_vector)
        )
        attained = np.max(np.abs(odd @ delta_weighted) + np.abs(even))
        assert abs(attained - expected) <= 1e-12 * expected
        print(f"{observed_regimes[-1]} case: g/z={g/z:.6f}, radius attained={attained:.8e}")
    assert observed_regimes == ["axial", "mixed", "balanced"]


if __name__ == "__main__":
    directory = Path(__file__).parent
    hamilton = run_path(str(directory / "matched-return-odd-zero.py"))["hamilton"]
    verify_rows(hamilton)
    print("Verified the pure axes, the eight invariant corner signs, and the even-term margins.")
    verify_exact_radius_shooting(directory, hamilton)
