"""Check the exact one-zero-transverse-radius solution using the actual gate panel."""

from math import cos, pi, sin, sqrt
from pathlib import Path
from runpy import run_path

import numpy as np
import mpmath as mp
from scipy.optimize import brentq


def check_poles(directory):
    observer = run_path(str(directory / "cubic-clock-fibre-off-section.py"))
    geometry = run_path(str(directory / "intrinsic-thin-matched-geodesics.py"))
    geometry |= run_path(str(directory / "cubic-clock-fibre-intrinsic-joins.py"))
    fit = run_path(str(directory / "cubic-clock-fibre-full-induced-readout.py"))
    reversal = run_path(str(directory / "cubic-clock-fibre-sparse-reversal.py"))
    hamilton = run_path(str(directory / "matched-return-odd-zero.py"))["hamilton"]
    panel = observer["native_panel"](hamilton)
    report = observer["aligned_half_gaps"]
    sparse = np.array([13, 22, 48, 82]) - 1
    height, vertical = np.eye(4)[1], np.eye(4)[3]
    reflection = np.diag([1, 1, -1, -1])
    unit = geometry["unit"]
    shot_errors = []
    for scale in (0.23, 0.19, 0.15):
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
        w, plus = reversal["weighted_return"](route, geometry, height, frame, transport)
        w_rev, minus = reversal["weighted_return"](
            route[::-1] @ reflection, geometry, height, frame, transport,
        )
        assert abs(w_rev - w) < 4e-14
        for fixed, other in ((plus, minus), (minus, plus)):
            axis = unit(fixed)
            fixed_z, other_z = fixed @ axis, other @ axis
            J = (fixed_z + other_z) / 2
            g = np.linalg.norm(other - other_z * axis)
            # Use the exact equal-norm relation to avoid subtracting nearly equal axial components.
            z = g**2 / (2 * J)
            assert abs((fixed_z - other_z) - z) < 4e-14
            r, lam = z / g, J / w**2
            assert 0 < r <= lam / 4 and np.linalg.norm(fixed) / w**2 <= 1 / 16

            def crossing(angle):
                h = cos(angle) + sin(angle)
                return 2 * cos(angle) - (h - r) * (1 + lam * (1 + r * h))

            angle = brentq(crossing, 0, pi / 4)
            radius = 2 * g * cos(angle)
            direction = np.array([-cos(angle), sin(angle), 0])
            odd, even = report(g, 0, J - z / 2, J + z / 2, direction, w, panel)
            np.testing.assert_allclose(max(abs(odd + even)), radius, rtol=2e-12)
            np.testing.assert_allclose(max(abs(odd) + abs(even)), radius, rtol=2e-12)
            np.testing.assert_allclose(max(abs(odd[sparse] + even[sparse])), radius, rtol=2e-12)
            np.testing.assert_allclose(abs(odd[81] + even[81]), radius, rtol=2e-12)
            negative_odd, negative_even = report(
                g, 0, -J + z / 2, -J - z / 2, -direction, w, panel,
            )
            np.testing.assert_allclose(max(abs(negative_odd) + abs(negative_even)),
                                       radius, rtol=2e-12)
            odd_limit = z + sqrt(2 * g**2 - z**2)
            assert radius > odd_limit
            print(f"x={scale:.2f}, r={r:.7g}, radius/g={radius/g:.9f}, F/g={odd_limit/g:.9f}")
        shot_errors.append(check_shot_relative_roll(scale, plus, minus, w))
    assert shot_errors[0] > shot_errors[1] > shot_errors[2]
    assert shot_errors[2] < mp.mpf("0.08")
    check_nonaligned_poles(panel)
    check_optimal_relative_roll()


def check_nonaligned_poles(panel):
    with mp.workdps(70):
        normalized_rows = [[tuple(mp.mpf(float(value)) for value in row) for row in array]
                           for array in panel]
        for length_ratio in (mp.mpf("1.5"), mp.mpf(2), mp.mpf(5)):
            lam, r = mp.mpf("0.03"), mp.mpf("0.001")
            # Express all weighted coordinates in units of w^2.
            J, L = lam, 2 * lam * r
            g, z = L / length_ratio, L * r / length_ratio
            def equation(h):
                return h + mp.sqrt(2 - h**2) - (h - r) * (1 + lam * (1 + r * h))

            lo, hi = mp.mpf(1), mp.sqrt(2)
            for _ in range(190):
                mid = (lo + hi) / 2
                if equation(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            H0 = g * (lo + hi) / 2
            root0 = mp.sqrt(2 * g**2 - H0**2)
            aligned = H0 + root0
            slope = 2 * g / (H0 - root0) + 1
            # Choose a small positive change in D and move H enough to lower both terms.
            delta = g * mp.mpf("1e-18")
            D, H = g + delta, H0 + slope * delta
            root = mp.sqrt(2 * D**2 - H**2)
            X, Y = (H + root) / 2, (H - root) / 2
            d = (-X, Y, -z)
            offset = mp.sqrt((D**2 - g**2) * (L**2 - D**2)) / (2 * D)
            S = (J * z * d[0] / D**2 - offset * Y / D,
                 J * z * d[1] / D**2 - offset * X / D, J)
            alpha = -S[0] + S[1]
            reduced = max(H + root, (H - z) * (1 + J + alpha))
            assert reduced < aligned
            forward, paired = [], []
            for c, left, right in zip(*normalized_rows):
                odd = mp.fdot(c, d)
                even = 2 * (mp.fdot(left, d) * mp.fdot(right, S)
                            + mp.fdot(left, S) * mp.fdot(right, d))
                forward.append(abs(odd + even))
                paired.append(abs(odd) + abs(even))
            assert mp.almosteq(max(forward), reduced)
            assert mp.almosteq(max(paired), reduced)
            assert mp.almosteq(max(forward[index - 1] for index in (13, 22, 48, 82)), reduced)
            print(f"L/g={length_ratio}, strict improvement/g={mp.nstr((aligned-reduced)/g, 8)}")


def optimal_relative_roll(k, lam, r):
    def doubled(u, y):
        return mp.sqrt(2 * (1 + u**2) - y**2) + y

    def gap(u, y):
        h = doubled(u, y) - y
        q = mp.sqrt(k**2 - 1 - u**2) / k
        corner = (h - r) * (1 + lam + lam * r * (h - u * y * q) / (1 + u**2))
        return h + y - corner

    def y_at(u):
        return mp.findroot(lambda y: gap(u, y), mp.sqrt(2) * lam)

    def derivative(u):
        y = y_at(u)
        y_prime = -mp.diff(lambda s: gap(s, y), u) / mp.diff(lambda t: gap(u, t), y)
        return (mp.diff(lambda s: doubled(s, y), u)
                + mp.diff(lambda t: doubled(u, t), y) * y_prime)

    expected_u = mp.sqrt(2) * lam**2 * r * mp.sqrt(1 - k**-2)
    u = mp.findroot(derivative, (expected_u / 2, 2 * expected_u))
    assert u > 0 and abs(derivative(u)) < mp.mpf("1e-60")
    gain = doubled(0, y_at(0)) - doubled(u, y_at(u))
    bump = mp.sqrt(1 + u**2) - 1
    angle = 2 * mp.asin(u / mp.sqrt(k**2 - 1))
    assert gain > 0
    return bump, angle, gain


def check_shot_relative_roll(scale, plus, minus, w):
    mean, half_difference = (plus + minus) / 2, (plus - minus) / 2
    B, a = np.linalg.norm(mean), np.linalg.norm(half_difference)
    e, m = mean / B, half_difference / a
    assert abs(e @ m) < 1e-7
    axis = e + (a / (2 * B)) * m
    axis /= np.linalg.norm(axis)
    transverse = np.array([np.linalg.norm(v - (v @ axis) * axis) for v in (plus, minus)])
    with mp.workdps(70):
        R1, R2 = sorted(mp.mpf(float(value)) for value in transverse)
        g, L = R2 - R1, R1 + R2
        J, w = mp.mpf(float(mean @ axis)), mp.mpf(float(w))
        _, angle, gain = optimal_relative_roll(L / g, J / w**2, L / (2 * J))
        angle_ratio = angle / (mp.sqrt(2) * B * a)
        gain_ratio = g * gain / (mp.sqrt(2) * B**2 * a**3 * mp.mpf("0.75"))
        print(f"x={scale:.2f}, optimal angle/x^8={mp.nstr(angle / scale**8, 8)}, "
              f"radius gain/x^22={mp.nstr(g * gain / scale**22, 8)}, "
              f"asymptotic ratios={mp.nstr(angle_ratio, 8)}, {mp.nstr(gain_ratio, 8)}")
        return max(abs(angle_ratio - 1), abs(gain_ratio - 1))


def check_optimal_relative_roll():
    with mp.workdps(70):
        for k in (mp.mpf("1.000001"), mp.mpf(2), mp.mpf(5), mp.mpf("1000000")):
            q0 = mp.sqrt(1 - k**-2)
            errors = []
            for lam in (mp.mpf("0.04"), mp.mpf("0.01"), mp.mpf("0.0025")):
                r = lam**2 / 4
                bump, angle, gain = optimal_relative_roll(k, lam, r)
                ratios = (
                    bump / (q0**2 * lam**4 * r**2),
                    angle / (2 * mp.sqrt(2) * lam**2 * r / k),
                    gain / (mp.sqrt(2) * q0**2 * lam**4 * r**2),
                )
                errors.append(max(abs(ratio - 1) for ratio in ratios))
                print(f"L/g={k}, lambda={lam}, asymptotic ratios "
                      + ", ".join(mp.nstr(ratio, 9) for ratio in ratios))
            assert errors[0] > errors[1] > errors[2] and errors[2] < mp.mpf("0.02")


if __name__ == "__main__":
    check_poles(Path(__file__).parent)
