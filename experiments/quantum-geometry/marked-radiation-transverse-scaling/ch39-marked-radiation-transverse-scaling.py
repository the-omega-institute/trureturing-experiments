"""Test the parabolic transverse scaling of the marked radiation vertex.

Run with Python 3, NumPy, SciPy and mpmath. The optional positional argument
is the path to the #2193 tensor replay. By default the adjacent lab is used.
The tensor checks use the full vertex. The lattice sums use its limiting symbol.
"""

import argparse
from hashlib import sha256
from math import comb, factorial, pi, sqrt
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre


C = 1 / sqrt(3)
PREF = (1 / (3 * C))**3 / (4 * C**3.5 * sqrt(2 * (2 * pi)**3))
TENSOR_HASH = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"
TIME_POWERS = tuple(range(-3, 4))


def bump_data(order, derivative_profile):
    nodes, weights = roots_legendre(order)
    center, width = 1.6, .72
    times, weights = center + width * nodes, width * weights
    exponent_derivatives = [None] + [
        -factorial(j) / 2 * ((1 - nodes)**(-j - 1) + (-1)**j * (1 + nodes)**(-j - 1))
        for j in range(1, 6)
    ]
    derivatives = [np.exp(-1 / (1 - nodes**2))]
    for degree in range(5):
        derivatives.append(sum(
            comb(degree, j) * exponent_derivatives[j + 1] * derivatives[degree - j]
            for j in range(degree + 1)
        ))
    derivatives = [value / width**degree for degree, value in enumerate(derivatives)]
    f, f_prime, f_second = derivatives[derivative_profile:derivative_profile + 3]
    g = -times**5 * f_prime
    g_prime = -5 * times**4 * f_prime - times**5 * f_second
    return times, weights, f, g, g_prime


def tensor_coefficients(tensor, triad):
    times = [mp.mpf(n) / 8 for n in range(6, 13)]
    samples = [tensor(triad, 1 / t)[0] for t in times]
    matrix = mp.matrix([[t**power for power in TIME_POWERS] for t in times])
    coefficients = mp.lu_solve(matrix, samples)
    control = mp.mpf(17) / 11
    prediction = mp.fsum(value * control**power for power, value in zip(TIME_POWERS, coefficients))
    assert mp.almosteq(tensor(triad, 1 / control)[0], prediction, rel_eps=mp.mpf("1e-68"))
    return coefficients


def check_pointwise(tensor, mode_norm, windows):
    for incoming, split, offset in (
        ((1, 0, 0), 1 / 3, (0, 1, 2)),
        ((3, 4, 0), 2 / 5, (-4, 3, 5)),
    ):
        errors = []
        for multiple in (64, 256, 1024, 4096):
            k = np.array(incoming) * multiple
            radius = mode_norm(k)
            transverse_direction = np.array(offset) / np.linalg.norm(offset)
            p = np.rint(split * k + sqrt(float(radius)) * transverse_direction).astype(int)
            q = k - p
            triad = (-k, p, q)
            p_length, q_length = mode_norm(p), mode_norm(q)
            cross_squared = mp.mpf(sum(int(value)**2 for value in np.cross(k, p)))
            fraction = float(mp.mpf(int(p @ k)) / radius**2)
            transverse_sq = float(cross_squared / radius**3)
            dot = mp.mpf(int(p @ q))
            gap = 2 * cross_squared / ((p_length * q_length + dot) * (p_length + q_length + radius))
            physical_gap = C * float(gap)
            limiting_gap = C * transverse_sq / (2 * fraction * (1 - fraction))
            assert abs(physical_gap - limiting_gap) < 8 / float(radius)
            coefficients = tensor_coefficients(tensor, triad)
            scale = float(radius)
            normalization = PREF / sqrt(float(radius * p_length * q_length))

            local_errors = []
            for times, weights, f, g, _ in windows:
                weighted_phase = weights * np.exp(1j * physical_gap * times)
                actual = -2j * normalization * sum(
                    complex(coefficient).conjugate() * np.dot(weighted_phase, f * times**(power + 2))
                    for power, coefficient in zip(TIME_POWERS, coefficients)
                ) / scale**4.5
                expected = (
                    PREF * C / 36 * sqrt(fraction * (1 - fraction)) * transverse_sq
                    * np.dot(weights, g * np.exp(1j * limiting_gap * times))
                )
                assert abs(expected) > 1e-8
                local_errors.append(abs(actual / expected - 1))
            errors.append(max(local_errors))

            # Compare the raw tensor coefficient with the two top-degree groups.
            time = mp.mpf(13) / 11
            H = 1 / time
            lengths = (radius, p_length, q_length)
            u = [sign * mp.j * length / mp.sqrt(3) - 2 * H for sign, length in zip((1, -1, -1), lengths)]
            S = mp.fsum(lengths[i]**2 * u[(i + 1) % 3] * u[(i + 2) % 3] for i in range(3))
            top = -cross_squared * mp.fprod(u) / (24 * H**2) - cross_squared * S / (72 * H**3)
            raw = mp.fsum(value * time**power for power, value in zip(TIME_POWERS, coefficients))
            top_error = float(abs(raw / top - 1))
            assert top_error * scale < 150
            print(f"Full tensor k={tuple(map(int, k))}, transfer relative errors {np.array(local_errors)}, "
                  f"top-degree relative error {top_error:.3g}.")
        assert errors[-1] < .035 and errors[-1] < errors[0] / 12


def transform_table(window, cutoff):
    times, weights, _, g, g_prime = window
    frequency = np.linspace(0, cutoff, int(64 * cutoff) + 1)
    # Remove the center phase for smoother interpolation of the modulus.
    shifted = times - (times[0] + times[-1]) / 2
    transformed = np.concatenate([
        np.exp(1j * part[:, None] * shifted) @ (weights * g)
        for part in np.array_split(frequency, 24)
    ])
    power = np.abs(transformed)**2
    parseval = pi * np.dot(weights, g_prime**2)
    finite = simpson(frequency**2 * power, x=frequency)
    assert 0 < finite <= parseval * (1 + 1e-11)
    return CubicSpline(frequency, power), parseval, finite


def lattice_norm(incoming, transform, cutoff):
    k_x, k_y, k_z = incoming
    assert k_x > 0 and k_z == 0
    radius = sqrt(k_x**2 + k_y**2)
    radius_squared = radius**2
    disk_radius = sqrt(radius * cutoff / (2 * C))
    z = np.arange(int(disk_radius) + 1)[None, :]
    z_weight = np.where(z == 0, 1, 2)
    total = 0.
    for p_x in range(-int(disk_radius), k_x + int(disk_radius) + 1):
        y_center = k_y * p_x / k_x
        y_width = radius * disk_radius / k_x
        y = np.arange(int(np.ceil(y_center - y_width)), int(np.floor(y_center + y_width)) + 1)[:, None]
        fraction = (k_x * p_x + k_y * y) / radius_squared
        axial = fraction * (1 - fraction)
        transverse_sq = ((k_x * y - k_y * p_x)**2 + radius_squared * z**2) / radius**3
        longitudinal = (fraction > 0) & (fraction < 1)
        frequency = np.divide(C * transverse_sq, 2 * axial, where=longitudinal,
                              out=np.full_like(transverse_sq, np.inf))
        included = (frequency <= cutoff) & (transverse_sq > 0)
        profile = transform(frequency[included])
        assert np.all(profile >= -1e-7)
        total += np.sum(
            (axial * transverse_sq**2 * z_weight)[included] * np.maximum(profile, 0)
        )
    # Each state occurs twice in the ordered p list. Its amplitude already
    # includes the ordered multiplicity. The rescaled lattice cell is K^-2.
    return .5 * (PREF * C / 36)**2 * total / radius_squared


def check_lattice(windows):
    for index, (window, cutoff) in enumerate(zip(windows, (160, 500))):
        transform, parseval, finite = transform_table(window, cutoff)
        tail = (parseval - finite) / parseval
        assert tail < .002
        expected = PREF**2 * pi * parseval / (204120 * C)
        print(f"Window {index}, limiting coefficient={expected:.10g}, frequency cutoff deficit={tail:.3g}.")
        for scale in (10, 20, 40):
            ratios = []
            for incoming in ((5 * scale, 0, 0), (4 * scale, 3 * scale, 0), (5 * scale, 5 * scale, 0)):
                value = lattice_norm(incoming, transform, cutoff)
                ratios.append(value / expected)
            assert np.max(np.abs(np.array(ratios) - 1)) < .003
            assert max(ratios) - min(ratios) < .003
            print(f"Limiting-symbol lattice scale {scale}, axial/rotated/diagonal ratios {np.array(ratios)}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "tensor_replay", nargs="?", type=Path,
        default=Path(__file__).resolve().parent.parent / "marked-radiation-nonplanar-symbol"
        / "ch39-marked-radiation-nonplanar-symbol.py",
    )
    arguments = parser.parse_args()
    assert sha256(arguments.tensor_replay.read_bytes()).hexdigest() == TENSOR_HASH
    tensor_source = run_path(str(arguments.tensor_replay))
    mp.mp.dps = 105
    windows = (bump_data(640, 0), bump_data(640, 3))
    for power in (0, 1, 2):
        times, weights, f, _, _ = windows[1]
        assert abs(np.dot(weights, f * times**power)) < 1e-9
    check_pointwise(tensor_source["tensor_bracket"], tensor_source["mode_norm"], windows)
    check_lattice(windows)


if __name__ == "__main__":
    main()
