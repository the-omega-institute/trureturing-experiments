"""Replay arbitrary-axis bounds on the small cubic reversed route pair."""

from fractions import Fraction
from itertools import product
from math import sqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import acb, arb, ctx


def verify_axial_row_margins(hamilton):
    words = [(1, *signs) for signs in product((-1, 1), repeat=3)]
    factors = {hamilton(a, b) for a, b in product(words, repeat=2)}
    assert {tuple(sorted(map(abs, factor))) for factor in factors} == {
        (0, 0, 0, 4), (2, 2, 2, 2),
    }
    for left, right in product(factors, repeat=2):
        c = tuple(Fraction(-left[0] * right[j] - right[0] * left[j], 8)
                  for j in (1, 2, 3))
        if not any(left[1:]) or not any(right[1:]):
            assert max(map(abs, c)) <= 1 or sum(map(abs, c)) == 2
            continue
        assert all(abs(value) <= 1 and value.denominator == 1 for value in c)
        for sign in (-1, 1):
            if abs(c[0] + sign * c[2]) == 2:
                for factor in (left, right):
                    assert abs(factor[1]) == 2 and factor[1] == sign * factor[3]


def native_panel(hamilton):
    ctx.prec = 160
    logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
    pairs = []
    for zero in acb.zeta_zeros(1, 142):
        phases = [(zero.imag * log).cos() for log in logs]
        assert all(not phase.contains(0) for phase in phases)
        word = [1 if phase > 0 else -1 for phase in phases]
        a, b, c, d = [(1, *word[j:j + 3]) for j in (0, 3, 6, 9)]
        pairs.append((hamilton(c, a), hamilton(d, b)))
    left, right = (np.asarray(side) / 4 for side in zip(*pairs))
    left_xyz, right_xyz = left[:, 1:], right[:, 1:]
    odd = -2 * (left[:, :1] * right_xyz + right[:, :1] * left_xyz)
    for index, signs in ((48, (1, 1, 1)), (82, (-1, 1, 1))):
        quaternion = [0.5, *(-np.asarray(signs) / 2)]
        assert np.array_equal(odd[index - 1], signs)
        assert np.array_equal(left[index - 1], quaternion)
        assert np.array_equal(right[index - 1], quaternion)
    active = {(-1, 0): [], (-1, 1): [], (1, -1): [], (1, 0): [], (1, 1): []}
    for index, (row, l, r) in enumerate(zip(odd, left, right), 1):
        if not (np.any(l[1:]) and np.any(r[1:]) and abs(row[0]) == abs(row[1]) == 1):
            continue
        assert abs(l[0]) == abs(r[0]) == 0.5
        np.testing.assert_array_equal(l[1:3], -r[0] * row[:2])
        np.testing.assert_array_equal(r[1:3], -l[0] * row[:2])
        if row[2]:
            assert l[3] == -r[0] * row[2] and r[3] == -l[0] * row[2]
        else:
            assert l[3] * r[3] == -l[0] * r[0]
        active[(int(row[0] * row[1]), int(4 * l[0] * r[0] * row[2]))].append(index)
    assert active == {
        (-1, 0): [55, 62], (-1, 1): [82],
        (1, -1): [56, 70], (1, 0): [4, 53, 130, 132], (1, 1): [48, 88],
    }
    assert abs(odd[141, 2]) == 2 and not np.any(odd[141, :2])
    assert not np.any(left_xyz[141]) or not np.any(right_xyz[141])
    return odd, left_xyz, right_xyz


def aligned_half_gaps(r1, r2, z1, z2, direction, w, panel):
    axial = np.array([0, 0, 1])
    delta = (r1 - r2) * direction + (z1 - z2) * axial
    v1, v2 = (r1 * direction + z1 * axial) / w, (r2 * direction + z2 * axial) / w
    dv = delta / w
    odd, left, right = panel
    # Scalar square cancels for equal w. Use product differences to keep small gaps accurate.
    even = 2 * ((left @ dv) * (right @ v1) + (left @ v2) * (right @ dv))
    return odd @ delta, even


def report_at_aligned_rolls(axis, first, second, w, panel):
    z1, z2 = first @ axis, second @ axis
    r1 = np.linalg.norm(first - z1 * axis)
    r2 = np.linalg.norm(second - z2 * axis)
    horizontal, vertical = r1 - r2, z1 - z2
    g, z = abs(horizontal), abs(vertical)
    if g > z:
        ratio = z / g
        root = sqrt(2 - ratio**2)
        direction = np.array([(root + ratio) / 2, (root - ratio) / 2, 0])
        lower = z + g * root
    else:
        direction = np.array([1, 0, 0])
        lower = 2 * z
    odd, even = aligned_half_gaps(r1, r2, z1, z2, direction, w, panel)
    row_values = np.abs(odd) + np.abs(even)
    rho = np.linalg.norm(first) / w
    bound = lower + (4 * rho / w) * sqrt(g**2 + z**2)
    attained = max(row_values)
    assert lower - 2e-15 <= attained <= bound + 2e-15
    return r1, r2, g, z, lower, attained, row_values[141]


def replay(directory):
    assert Fraction(8, 3) < Fraction(7, 4)**2
    assert Fraction(15, 64) < (Fraction(7, 8) - Fraction(1, 4))**2
    geometry = run_path(str(directory / "intrinsic-thin-matched-geodesics.py"))
    geometry |= run_path(str(directory / "cubic-clock-fibre-intrinsic-joins.py"))
    fit = run_path(str(directory / "cubic-clock-fibre-full-induced-readout.py"))
    reversal = run_path(str(directory / "cubic-clock-fibre-sparse-reversal.py"))
    hamilton = run_path(str(directory / "matched-return-odd-zero.py"))["hamilton"]
    verify_axial_row_margins(hamilton)
    panel = native_panel(hamilton)
    height, vertical = np.eye(4)[1], np.eye(4)[3]
    reflection = np.diag([1, 1, -1, -1])
    pole_samples = ((1, 0), (0.5, 0), (2, 0.75), (0, 1))
    for scale in (0.23, 0.19, 0.15):
        unit = geometry["unit"]
        vertices = geometry["cubic_template"](directory, scale)
        controls = geometry["symmetric_clock_fibre"](vertices, scale, unit)
        route, _, _ = fit["match_length_and_first_join"](
            scale, controls, geometry, height, geometry["ETA"], 0.25,
        )
        start, finish = route[0], route[-1]
        chord = unit(finish - (finish @ start) * start)
        first = unit(height - (height @ start) * start - (height @ chord) * chord)
        second = unit(vertical - (vertical @ start) * start
                      - (vertical @ chord) * chord - (vertical @ first) * first)
        frame = np.column_stack([first, second, chord])
        transport = geometry["section_geodesic"](start, finish, height, transport=True)[3]
        reverse = route[::-1] @ reflection
        w, plus = reversal["weighted_return"](route, geometry, height, frame, transport)
        w_minus, minus = reversal["weighted_return"](reverse, geometry, height, frame, transport)
        assert abs(w - w_minus) < 4e-14
        m = unit(first + reflection @ transport @ first)
        if (plus - minus) @ m < 0:
            m = -m
        a = (plus - minus) @ m / 2
        mean = (plus + minus) / 2
        e = unit(mean - (mean @ m) * m)
        B = mean @ e
        ell = frame @ np.cross(frame.T @ e, frame.T @ m)
        assert a > 0 and B > 0
        # Project the numerical trajectories onto the identities verified by reversal.
        P, Q = B * e + a * m, B * e - a * m
        np.testing.assert_allclose([plus, minus], [P, Q], rtol=0, atol=4e-14)
        assert np.linalg.norm(P) / w**2 <= 1 / 16

        for sign in (-1, 1):
            for t in (0.0, 0.69, 0.72, 0.9):
                n = sign * (t * e + sqrt(1 - t**2) * m)
                r1, r2, g, z, lower, attained, axial_row = report_at_aligned_rolls(n, P, Q, w, panel)
                np.testing.assert_allclose(g, 2 * B * t * z / (r1 + r2), rtol=2e-11, atol=2e-15)
                if t < 1 / sqrt(2):
                    assert g < z and abs(attained - 2 * z) < 2e-15
                else:
                    assert g > z and lower > 2 * z
                if t == 0:
                    assert abs(axial_row - 4 * a) < 2e-15
                else:
                    assert attained < 4 * a
            for n in (sign * e, sign * ell, sign * unit(e + ell)):
                assert report_at_aligned_rolls(n, P, Q, w, panel)[5] < 2e-15

        eps = a / B
        for latitude in (0, 0.5):
            boundary = 0.5 + eps**2 * latitude**2 / (1 - eps**2)
            for displacement in (-1e-6, 0, 1e-6):
                t = sqrt(boundary + displacement)
                s = sqrt(1 - latitude**2 - t**2)
                for se, sm in product((-1, 1), repeat=2):
                    n = se * t * e + sm * s * m + latitude * ell
                    _, _, g, z, lower, attained, _ = report_at_aligned_rolls(n, P, Q, w, panel)
                    if displacement < 0:
                        assert g < z and abs(attained - 2 * z) < 2e-15
                    elif displacement > 0:
                        assert g > z and lower > 2 * z
                    else:
                        assert abs(g - z) < 2e-15 and abs(attained - 2 * z) < 2e-15
        pole_errors = []
        for u, v in pole_samples:
            n = unit(e + eps * (u * m + v * ell))
            r1, r2, g, z, odd_floor, attained, _ = report_at_aligned_rolls(n, P, Q, w, panel)
            D = sqrt(1 + eps**2 * (u**2 + v**2))
            d1, d2 = sqrt((u - 1)**2 + v**2), sqrt((u + 1)**2 + v**2)
            np.testing.assert_allclose([r1, r2, z], [
                a * sqrt(d1**2 + eps**2 * v**2) / D,
                a * sqrt(d2**2 + eps**2 * v**2) / D,
                2 * a * eps * abs(u) / D,
            ], rtol=2e-10, atol=2e-15)
            error = abs(attained / a - sqrt(2) * abs(d1 - d2))
            radial_error = 2 * eps * abs(v) / D + abs(d1 - d2) * (1 - 1 / D)
            # F differs from sqrt(2)g by at most 2z. The aligned quadratic
            # correction divided by a is at most 8 rho/w in every direction.
            error_bound = sqrt(2) * radial_error + 2 * z / a + 8 * np.linalg.norm(P) / w**2
            assert error <= error_bound + 2e-10
            pole_errors.append(error)
            if u:
                ratio = z / g
                assert ratio <= 1 / 4
                root = sqrt(2 - ratio**2)
                opposite_signs = np.array([(root + ratio) / 2, -(root - ratio) / 2, 0])
                for pole_sign in (-1, 1):
                    odd, even = aligned_half_gaps(
                        r1, r2, pole_sign * (P @ n), pole_sign * (Q @ n),
                        opposite_signs, w, panel,
                    )
                    forward = np.abs(odd + even)
                    stop = 142 if pole_sign < 0 else 81
                    for prefix in (22, stop):
                        assert abs(max(forward[:prefix]) - odd_floor) < 2e-15
                    if pole_sign > 0:
                        assert forward[81] > odd_floor
            if (u, v) == (1, 0):
                # The upper bound caps each transverse difference coordinate
                # of any minimizer. Zeros 48 and 82 then cover both relative signs.
                largest = attained / 2
                smallest = sqrt(g**2 - largest**2)
                horizontal_sum = sqrt(2 * g**2 - (largest - smallest)**2)
                axial_mean = abs((P + Q) @ n) / 2
                even_factor = max(0, axial_mean - (r1 + r2) / sqrt(2)) / w**2
                lower = (horizontal_sum - z) * (1 + even_factor)
                assert odd_floor < lower <= attained
                correction = ((lower - odd_floor) / (B * g),
                              (attained - odd_floor) / (B * g))
        print(f"x={scale:.2f}, a/B={eps:.8g}, maximum={4 * a:.8g}, "
              f"pole error={max(pole_errors):.3g}, "
              f"normalized correction in [{correction[0]:.4f}, {correction[1]:.4f}]")


if __name__ == "__main__":
    replay(Path(__file__).parent)
