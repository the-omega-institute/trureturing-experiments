"""Check the shell transfer from one marked tensor phonon to two scalars.

Run with Python 3, NumPy, SciPy and mpmath. Optional positional arguments
select the pinned mixed-shell and tensor-geometry scripts. The full tensor
checks are pointwise. The lattice checks use the leading transfer symbol.
"""

from argparse import ArgumentParser
from fractions import Fraction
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
L = 1 / (3 * C)
PREF = L**2 / (8 * C * sqrt(2 * (2 * pi)**3))
MIXED_HASH = "12776ff913be42de6e4f6a93ffcd6f3e7be45be74eb9443833bc62530c9fc672"
GEOMETRY_HASH = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"
TIME_POWERS = tuple(range(-2, 4))


def window(order, profile, center=4.5, width=3.2):
    nodes, weights = roots_legendre(order)
    times, weights = center + width * nodes, width * weights
    exponent_derivatives = [None] + [
        -factorial(j) / 2 * ((1 - nodes)**(-j - 1) + (-1)**j * (1 + nodes)**(-j - 1))
        for j in range(1, profile + 2)
    ]
    derivatives = [np.exp(-1 / (1 - nodes**2))]
    for degree in range(profile + 1):
        derivatives.append(sum(
            comb(degree, j) * exponent_derivatives[j + 1] * derivatives[degree - j]
            for j in range(degree + 1)
        ))
    f, f_prime = [derivatives[j] / width**j for j in (profile, profile + 1)]
    return times, weights, f, times**3 * f_prime


def polarization(direction, cross):
    k_x, k_y, _ = map(int, direction)
    radius = mp.sqrt(k_x**2 + k_y**2)
    e = np.array([-k_y / radius, k_x / radius, 0], dtype=object)
    z = np.array([0, 0, 1], dtype=object)
    if cross:
        return (np.outer(e, z) + np.outer(z, e)) / mp.sqrt(2)
    return (np.outer(e, e) - np.outer(z, z)) / mp.sqrt(2)


def coefficients_in_time(evaluate):
    nodes = [mp.mpf(i) / 7 for i in range(7, 7 + len(TIME_POWERS))]
    matrix = mp.matrix([[t**power for power in TIME_POWERS] for t in nodes])
    coefficients = mp.lu_solve(matrix, [evaluate(t) for t in nodes])
    control = mp.mpf(23) / 11
    approximation = mp.fsum(value * control**power for power, value in zip(TIME_POWERS, coefficients))
    assert mp.almosteq(approximation, evaluate(control), rel_eps=mp.mpf("1e-63"))
    return coefficients


def check_full_tensor(mixed, geometry):
    windows = [window(480, profile, center=1.6, width=.72) for profile in (0, 3)]
    for sequence, cross in (
        (((10, 0, 0), (5, -1, 7), (0, 1, 1)), False),
        (((8, 6, 0), (1, 7, 5), (-1, 0, -2)), True),
    ):
        incoming, daughter, shift = map(np.array, sequence)
        E = polarization(incoming, cross)
        errors = []
        for scale in (8, 32, 128, 512):
            k = scale * incoming
            p = scale * daughter + shift
            q = k - p
            K, P, Q = (geometry["mode_norm"](vector) for vector in (k, p, q))
            detuning = (P + Q) / mp.sqrt(3) - K
            assert mp.mpf(".4") < abs(detuning) < 5
            F = p @ E @ p
            assert abs(F) > K**2 / 10

            def evaluate(time):
                return mixed(geometry, k, p, q, 1 / time, E)

            coefficients = coefficients_in_time(evaluate)
            sixth = F * K * P * Q * detuning / 12
            fifth = mp.j * F * K * P * Q / 4
            assert mp.almosteq(coefficients[TIME_POWERS.index(3)], sixth, rel_eps=mp.mpf("1e-61"))
            fifth_error = float(abs(coefficients[TIME_POWERS.index(2)] / fifth - 1))
            assert fifth_error * float(K) < 30

            local_errors = []
            for times, weights, f, derivative_profile in windows:
                phase = weights * np.exp(1j * float(detuning) * times)
                vertex_integral = sum(
                    complex(value).conjugate() * np.dot(phase, f * times**power)
                    for power, value in zip(TIME_POWERS, coefficients)
                )
                actual = -4j * PREF * vertex_integral / sqrt(float(K * P * Q))
                expected = (PREF / 3) * float(F) * sqrt(float(K * P * Q)) * np.dot(phase, derivative_profile)
                assert abs(expected) > 1e-8
                local_errors.append(abs(actual / expected - 1))
            errors.append(max(local_errors))
            print(f"Full tensor k={tuple(map(int, k))}, s={float(detuning):+.8f}, "
                  f"fifth-degree error={fifth_error:.3g}, transfer errors={np.array(local_errors)}.")
        assert errors[-1] < .004 and errors[-1] < errors[0] / 12

    times, weights, f, _ = windows[1]
    assert max(abs(np.dot(weights, f * times**degree)) for degree in range(3)) < 1e-9


def transform_table(data, detuning_cutoff):
    times, weights, _, derivative = data
    frequencies = np.linspace(0., detuning_cutoff, int(80 * detuning_cutoff) + 1)
    transforms = np.concatenate([
        np.exp(1j * block[:, None] * (times - times.mean())) @ (weights * derivative)
        for block in np.array_split(frequencies, 16)
    ])
    spectrum = np.abs(transforms)**2
    parseval = 2 * pi * np.dot(weights, derivative**2)
    finite = 2 * simpson(spectrum, x=frequencies)
    return CubicSpline(frequencies, spectrum), parseval, finite


def shell_constants():
    # The dimensionless latitude integral at lambda^2=3.
    exact = Fraction(2) * (
        9 - Fraction(24, 3) + Fraction(22, 5) - Fraction(8, 7) + Fraction(1, 9)
    )
    assert exact == Fraction(2752, 315)
    assert exact / 4608 == Fraction(43, 22680)
    return 43 * pi * PREF**2 / (22680 * C)


def lattice_shell(incoming, transform, cap):
    k_x, k_y, k_z = incoming
    assert k_x > 0 and k_z == 0
    K = sqrt(k_x**2 + k_y**2)
    K_sq = K**2
    # |p|+|k-p| <= (K+cap)/c gives the outer ellipsoid.
    a = (K + cap) / (2 * C)
    b_sq = a**2 - K_sq / 4
    x_sq = b_sq + k_x**2 / 4
    y_sq = b_sq * a**2 / x_sq
    shear = k_x * k_y / (4 * x_sq)
    totals = np.zeros(2)
    count = 0
    for x in range(int(np.floor(k_x / 2 - sqrt(x_sq))), int(np.ceil(k_x / 2 + sqrt(x_sq))) + 1):
        centered_x = x - k_x / 2
        section = 1 - centered_x**2 / x_sq
        if section <= 0:
            continue
        center_y, radius_y = k_y / 2 + shear * centered_x, sqrt(y_sq * section)
        y = np.arange(int(np.ceil(center_y - radius_y)), int(np.floor(center_y + radius_y)) + 1)[:, None]
        z = np.arange(int(np.floor(sqrt(b_sq * section))) + 1)[None, :]
        P = np.sqrt(x**2 + y**2 + z**2)
        Q = np.sqrt((k_x - x)**2 + (k_y - y)**2 + z**2)
        detuning = C * (P + Q) - K
        included = (np.abs(detuning) <= cap) & (P > 0) & (Q > 0)
        multiplicity = np.broadcast_to(np.where(z == 0, 1, 2), included.shape)[included]
        profile = transform(np.abs(detuning[included]))
        assert np.all(profile >= -1e-7 * max(1, float(np.max(np.abs(profile), initial=0))))
        screen_coordinate = (k_x * y - k_y * x) / K
        plus = (screen_coordinate**2 - z**2) / sqrt(2)
        cross = sqrt(2) * screen_coordinate * z
        # Each ordered pair contributes half its full labeled norm.
        measure = multiplicity * np.maximum(profile, 0) * (K * P * Q)[included]
        totals += [np.dot(measure, F[included]**2) for F in (plus, cross)]
        count += multiplicity.sum()
    return .5 * (PREF / 3)**2 * totals / K**9, int(count)


def check_lattice():
    constant = shell_constants()
    for profile, center, width, cap in ((0, 4.5, 3.2, 28), (3, 18., 12.8, 27)):
        transform, parseval, finite = transform_table(window(640, profile, center, width), cap)
        deficit = 1 - finite / parseval
        assert abs(deficit) < .004
        print(f"Window derivative order {profile}, analytic coefficient={constant * parseval:.10g}, "
              f"frequency cutoff deficit={deficit:.4g}.")
        for scale in (12, 24, 48):
            values = []
            for incoming in ((5 * scale, 0, 0), (4 * scale, 3 * scale, 0), (4 * scale, 4 * scale, 0)):
                result, count = lattice_shell(incoming, transform, cap)
                ratios = result / (constant * finite)
                values.append(ratios)
                radius = sqrt(sum(component**2 for component in incoming))
                frequencies = np.linspace(-cap, cap, 8193)
                lambda_squared = ((1 + frequencies / radius) / C)**2
                latitude_integral = 2 * (
                    lambda_squared**2 * (1 - 2 / 3 + 1 / 5)
                    - 2 * lambda_squared * (1 / 3 - 2 / 5 + 1 / 7)
                    + (1 / 5 - 2 / 7 + 1 / 9)
                )
                geometry_weight = (lambda_squared - 1)**2 * latitude_integral
                geometry_weight[lambda_squared < 1] = 0
                finite_continuum = pi * PREF**2 * simpson(
                    geometry_weight * transform(np.abs(frequencies)), x=frequencies
                ) / (18432 * C)
                np.testing.assert_allclose(result, finite_continuum, rtol=.001, atol=0)
                print(f"Leading-symbol shell k={incoming}, {count} ordered points, plus and cross ratios={ratios}.")
            if scale == 48:
                assert np.max(np.abs(np.array(values) - 1)) < .04
                assert np.max(np.ptp(values, axis=0)) < .02
                assert max(abs(plus - cross) for plus, cross in values) < .015


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mixed", nargs="?", type=Path,
                        default=adjacent / "marked-radiation-mixed-shell/ch39-marked-radiation-mixed-shell.py")
    parser.add_argument("geometry", nargs="?", type=Path,
                        default=adjacent / "marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py")
    paths = parser.parse_args()
    assert sha256(paths.mixed.read_bytes()).hexdigest() == MIXED_HASH
    assert sha256(paths.geometry.read_bytes()).hexdigest() == GEOMETRY_HASH
    mixed = run_path(str(paths.mixed))
    geometry = run_path(str(paths.geometry))
    mp.mp.dps = 105
    check_full_tensor(mixed["mixed_vertex"], geometry)
    check_lattice()


if __name__ == "__main__":
    main()
