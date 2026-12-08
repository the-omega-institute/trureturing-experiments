"""Test cancellation of the centered order-rho^6 Dyson weights.

Run with Python 3, NumPy, SciPy and mpmath. Optional positional arguments
select the pinned #2199 geometry and #2220 connected-symbol replays.
The time-diagonal checks use the full centered tensor amplitudes.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


GEOMETRY_SHA = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"
CONNECTED_SHA = "d6b938610c9edccab65146eadcf1420aeb9da75ed864dd01360d683598df837d"
POWERS = tuple(range(-1, 6))
SCALES = (128, 192, 256, 384, 512, 768)
INTERVALS = ((.6, 2., False), (.83, 1.71, True))


def prefactor():
    c = 1 / mp.sqrt(3)
    return (1 / (3 * c))**3 / (4 * c**(mp.mpf(7) / 2) * mp.sqrt(2 * (2 * mp.pi)**3))


def window(times, interval):
    start, stop, asymmetric = interval
    coordinate = (2 * times - start - stop) / (stop - start)
    core = np.exp(-1 / (1 - coordinate**2))
    return core * (coordinate + .3 * coordinate**2) if asymmetric else core


def full_amplitude(geometry, k, p, q, hard_sign):
    norm, tensor = geometry["mode_norm"], geometry["tensor_bracket"]
    K, P, Q = (norm(mode) for mode in (k, p, q))
    c = 1 / mp.sqrt(3)
    harmonics = (1, hard_sign, hard_sign)
    sample_times = [mp.mpf(index) / 8 for index in range(6, 13)]
    matrix = mp.matrix([[time**power for power in POWERS] for time in sample_times])
    normalization = 2 * prefactor() / mp.sqrt(K * P * Q)
    samples = [
        normalization * time**2 * tensor((k, p, q), 1 / time, harmonics)[0]
        for time in sample_times
    ]
    coefficients = mp.lu_solve(matrix, samples)
    control = mp.mpf(19) / 13
    reference = normalization * control**2 * tensor((k, p, q), 1 / control, harmonics)[0]
    assert mp.almosteq(mp.polyval(coefficients[::-1], control) / control, reference, rel_eps=mp.mpf("1e-63"))
    frequency = c * (P + Q + hard_sign * K)
    assert frequency > 0
    return coefficients, frequency


def radial_coefficients(radii, values):
    # The rescaled variable keeps the interpolation matrix well conditioned.
    first = radii[0]
    matrix = mp.matrix([[(first / radius)**j for j in range(len(radii))] for radius in radii])
    result = mp.lu_solve(matrix, values)
    return result[0], first * result[1]


def time_moments(interval):
    start, stop, _ = interval
    nodes, weights = roots_legendre(200)
    times = (start + stop) / 2 + (stop - start) / 2 * nodes
    weighted = (stop - start) / 2 * weights * window(times, interval)**2
    return {
        degree: mp.mpf(float(np.dot(weighted, times**degree)))
        for degree in range(2 * min(POWERS) - 1, 2 * max(POWERS) + 1)
    }


def time_diagonal(amplitude, frequency, moments, hard_sign):
    # The split from the soft state uses the conjugate raw vertex.
    physical = [value.conjugate() if hard_sign < 0 else value for value in amplitude]
    zeroth = mp.fsum(
        (left.conjugate() * right).real * moments[i + j]
        for i, left in zip(POWERS, physical) for j, right in zip(POWERS, physical)
    )
    first = -mp.fsum(
        (left.conjugate() * right).imag * j * moments[i + j - 1]
        for i, left in zip(POWERS, physical) for j, right in zip(POWERS, physical)
    )
    return zeroth / frequency, first / frequency**2


def check_full_ordered_integral(amplitude, frequency, interval, hard_sign, radius):
    start, stop, _ = interval
    nodes, weights = roots_legendre(200)
    amplitude = [
        complex((value.conjugate() if hard_sign < 0 else value) / radius**4) for value in amplitude
    ]
    frequency = float(frequency)

    def f_amp(times):
        return window(times, interval) * sum(
            coefficient * times**power for coefficient, power in zip(amplitude, POWERS)
        )

    def correlation(lag):
        width = (stop - start - lag) / 2
        if width <= 0:
            return 0j
        times = (start + stop + lag) / 2 + width * nodes
        return width * np.dot(weights, f_amp(times).conjugate() * f_amp(times - lag))

    direct_imaginary = quad(
        lambda lag: correlation(lag).real, 0, stop - start, weight="sin",
        wvar=frequency, epsabs=1e-17, epsrel=1e-10,
    )[0] - quad(
        lambda lag: correlation(lag).imag, 0, stop - start, weight="cos",
        wvar=frequency, epsabs=1e-17, epsrel=1e-10,
    )[0]

    moments = time_moments(interval)
    terms = time_diagonal(
        [mp.mpc(value) for value in amplitude], mp.mpf(frequency), moments, 1
    )
    zeroth_only_error = abs(direct_imaginary - float(terms[0]))
    combined_error = abs(direct_imaginary - float(sum(terms)))
    return combined_error / zeroth_only_error


def check_centered_pairs(geometry, connected):
    norm = geometry["mode_norm"]
    c = 1 / mp.sqrt(3)
    for incoming, direction in (((2, 0, 0), (1, 0, 0)), ((2, 0, 0), (1, 2, -1)),
                                ((6, 8, 0), (-2, 3, 2))):
        k, direction = np.array(incoming), np.array(direction)
        assert np.all(k % 2 == 0)
        K, direction_length = norm(k), norm(direction)
        cosine_sq = (mp.mpf(int(k @ direction)) / (K * direction_length))**2
        radii = [scale * direction_length for scale in SCALES]
        amplitudes = {sign: [] for sign in (-1, 1)}
        for multiple, radius in zip(SCALES, radii):
            p = -k // 2 + multiple * direction
            q = -k - p
            assert np.array_equal(p - q, 2 * multiple * direction)
            for sign in amplitudes:
                coefficients, frequency = full_amplitude(geometry, k, p, q, sign)
                amplitude = mp.fsum(value for value in coefficients) / radius**4
                amplitudes[sign].append((coefficients, frequency, amplitude))

        leading = 2 * prefactor() / mp.sqrt(K) * connected["leading_bracket"](
            K, cosine_sq, mp.mpf(1), c, mp.j
        )
        soft_limits = {}
        for sign in amplitudes:
            first, second = radial_coefficients(radii, [entry[2] for entry in amplitudes[sign]])
            soft_limits[sign] = (first, second)
            assert mp.almosteq(first, -sign * leading, rel_eps=mp.mpf("1e-9"))
        assert mp.almosteq(soft_limits[-1][1], soft_limits[1][1], rel_eps=mp.mpf("5e-7"))

        for interval in INTERVALS:
            moments = time_moments(interval)
            coefficients = {}
            for sign in amplitudes:
                boundaries = [
                    time_diagonal(amplitude, omega, moments, sign)
                    for amplitude, omega, _ in amplitudes[sign]
                ]
                first = radial_coefficients(radii, [row[0] / radius**7 for row, radius in zip(boundaries, radii)])
                second = radial_coefficients(radii, [row[1] / radius**6 for row, radius in zip(boundaries, radii)])
                coefficients[sign] = first, second
            split, stimulated = coefficients[-1], coefficients[1]
            assert split[0][0] > 0
            assert mp.almosteq(split[0][0], stimulated[0][0], rel_eps=mp.mpf("1e-9"))

            residuals = []
            for (left, right) in ((split[0][1], stimulated[0][1]), (split[1][0], stimulated[1][0])):
                assert min(abs(left), abs(right)) > mp.mpf("1e-9")
                residual = abs(left + right) / max(abs(left), abs(right))
                assert residual < mp.mpf("1e-7")
                residuals.append(float(residual))
            print(f"k={incoming}, ray={tuple(map(int, direction))}, asymmetric window={interval[2]}, "
                  f"relative rho^6 residuals={residuals}.")

        if incoming == (2, 0, 0) and tuple(direction) == (1, 2, -1):
            for sign in amplitudes:
                amplitude, frequency, _ = amplitudes[sign][0]
                improvement = check_full_ordered_integral(amplitude, frequency, INTERVALS[0], sign, radii[0])
                assert improvement < .15
                print(f"Direct ordered integral, hard sign {sign}, two-term vs one-term error ratio {improvement:.6g}.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "geometry", nargs="?", type=Path,
        default=adjacent / "marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py",
    )
    parser.add_argument(
        "connected", nargs="?", type=Path,
        default=adjacent / "marked-radiation-connected-dyson/ch39-marked-radiation-connected-dyson.py",
    )
    paths = parser.parse_args()
    assert sha256(paths.geometry.read_bytes()).hexdigest() == GEOMETRY_SHA
    assert sha256(paths.connected.read_bytes()).hexdigest() == CONNECTED_SHA
    geometry, connected = run_path(str(paths.geometry)), run_path(str(paths.connected))
    mp.mp.dps = 105
    check_centered_pairs(geometry, connected)


if __name__ == "__main__":
    main()
