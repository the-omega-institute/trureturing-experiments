"""Centered-minus-sharp cutoff shell for the connected radiation phase.

Run with Python 3, NumPy and SciPy. Membership is decided in doubled integer
coordinates. The shell uses the leading fixed-input symbol of the two channels.
"""

from fractions import Fraction
from itertools import product
from math import ceil, pi, sqrt

import numpy as np
from scipy.special import roots_legendre


C = 1 / sqrt(3)
PREF = (1 / (3 * C))**3 / (4 * C**3.5 * sqrt(2 * (2 * pi)**3))


def integer_roots(values):
    nonnegative = np.maximum(values, 0)
    roots = np.sqrt(nonnegative).astype(np.int64)
    assert np.all((roots**2 <= nonnegative) & ((roots + 1)**2 > nonnegative))
    return roots


def shell_sections(incoming, cutoff):
    """Yield dot products and squared doubled radii of exact shell points."""
    k_x, k_y, k_z = incoming
    k_sq = sum(component**2 for component in incoming)
    width = ceil(sqrt(k_sq))
    assert 2 * cutoff > width
    outer_sq, inner_sq = (2 * cutoff)**2, (2 * cutoff - width)**2
    all_y = np.arange(-2 * cutoff + (k_y % 2), 2 * cutoff + 1, 2, dtype=np.int64)
    for x in range(-2 * cutoff + k_x % 2, 2 * cutoff + 1, 2):
        available = outer_sq - x**2 - all_y**2
        y = all_y[available >= 0]
        upper_z = integer_roots(available[available >= 0])
        inside = inner_sq - x**2 - y**2
        lower_z = np.where(inside < 0, 0, integer_roots(inside) + 1)
        lower_z += (k_z - lower_z) % 2
        counts = np.maximum((upper_z - lower_z) // 2 + 1, 0)
        row = np.repeat(np.arange(len(y)), counts)
        offsets = np.arange(len(row)) - np.repeat(np.cumsum(counts) - counts, counts)
        z = lower_z[row] + 2 * offsets
        base = x * k_x + y[row] * k_y
        radial = x**2 + y[row]**2 + z**2
        for sign in (1, -1):
            dot = base + sign * z * k_z
            accepted = (radial + k_sq + 2 * np.abs(dot) > outer_sq)
            if sign == -1:
                accepted &= z > 0
            yield radial[accepted], dot[accepted]


def check_exact_small_sections():
    for incoming, cutoff in (((3, 0, 0), 7), ((3, 2, 1), 6)):
        domains = [range(-cutoff - abs(k), cutoff + abs(k) + 1) for k in incoming]
        brute = []
        for pair_choice in (1, -1):
            directed = [pair_choice * k for k in incoming]
            channel = []
            for p in product(*domains):
                q = tuple(k - a for a, k in zip(p, directed))
                w = tuple(a - b for a, b in zip(p, q))
                radius_squared = sum(a**2 for a in w)
                centered = radius_squared <= (2 * cutoff)**2
                sharp = sum(a**2 for a in p) <= cutoff**2 and sum(a**2 for a in q) <= cutoff**2
                assert not sharp or centered
                if centered and not sharp:
                    dot = sum(a * k for a, k in zip(w, incoming))
                    channel.append((radius_squared, dot))
            brute.append(sorted(channel))
        sliced = sorted(
            (int(rho_sq), int(dot)) for rr, dd in shell_sections(incoming, cutoff)
            for rho_sq, dot in zip(rr, dd)
        )
        assert sliced == brute[0] == brute[1]
    print("Exact sections reproduce both small brute-force channels, including half-lattice centers.")


def angular_weighted_moment(left, right):
    return sum(
        Fraction(a * b, 2 * (i + j) + 2)
        for i, a in enumerate(left) for j, b in enumerate(right)
    )


def time_profile():
    nodes, gaussian_weights = roots_legendre(160)
    times = 1.3 + .65 * nodes
    f = np.exp(-1 / (1 - nodes**2))
    return times, .65 * gaussian_weights * f**2


def integrated_symbol(radius, nodes):
    times, weights = time_profile()
    angle, transverse = 1 - 3 * nodes[..., None], 1 - nodes[..., None]
    scaled = radius**2 * times**2
    x = 2 * PREF * sqrt(radius) * times**3 * (angle / 18 - scaled * transverse / 108)
    y = 2 * PREF * C / sqrt(radius) * times**2 * (5 * angle / 18 - scaled * transverse / 18)
    return (x**2 + y**2) @ weights


def predicted_coefficient(radius):
    A, B = (1, -3), (1, -1)
    AA, AB, BB = (
        angular_weighted_moment(A, A), angular_weighted_moment(A, B), angular_weighted_moment(B, B)
    )
    assert (AA, AB, BB) == (Fraction(1, 2), 0, Fraction(1, 6))
    # Normalize by 4 pi P*^2 c^5/9, using c^2=1/3 exactly.
    expected_weights = (
        243 * BB / 108**2, 81 * BB / 18**2, 243 * AA / 18**2, 81 * 25 * AA / 18**2
    )
    assert expected_weights == (Fraction(1, 288), Fraction(1, 24), Fraction(3, 8), Fraction(25, 8))
    times, weights = time_profile()
    integrated = np.dot(weights, (
        radius**6 * times**10 / 288 + radius**4 * times**8 / 24
        + 3 * radius**2 * times**6 / 8 + 25 * times**4 / 8
    ))
    prediction = 4 * pi * PREF**2 * C**5 / 9 * integrated
    nodes, gauss_weights = roots_legendre(12)
    positive_latitude = (nodes + 1) / 2
    direct = pi * radius / C * np.dot(
        gauss_weights / 2, positive_latitude * integrated_symbol(radius, positive_latitude**2)
    )
    np.testing.assert_allclose(direct, prediction, rtol=3e-15)
    return prediction


def weighted_shell(incoming, cutoff):
    radius = sqrt(sum(component**2 for component in incoming))
    interpolation = np.array([0., .5, 1.])
    basis = np.polynomial.polynomial.polyfit(interpolation, integrated_symbol(radius, interpolation), 2)
    count, total, max_error = 0, 0., 0.
    for doubled_squared, dot in shell_sections(incoming, cutoff):
        rho = np.sqrt(doubled_squared) / 2
        cosine = np.minimum(1., np.abs(dot) / (2 * radius * rho))
        root = np.sqrt((2 * cutoff)**2 - radius**2 * (1 - cosine**2))
        first_shift = radius * cosine / 2
        correction = radius**2 * (1 - cosine**2) / (2 * (2 * cutoff + root))
        exact_shift = first_shift + correction
        assert np.all((cutoff - rho < exact_shift + 2e-12) & (rho <= cutoff))
        max_error = max(max_error, float(np.max(correction, initial=0.)))
        angular_weight = np.polynomial.polynomial.polyval(cosine**2, basis)
        total += np.dot(rho**7, angular_weight)
        count += len(rho)
    assert max_error <= radius**2 / (4 * cutoff)
    # Both high-pair channels have the same lattice and squared magnitude.
    # Their factor two cancels the unordered-pair factor one half.
    return total / (2 * C * cutoff**9), count, max_error


def check_surface():
    for incoming in ((3, 0, 0), (5, 4, 0), (7, 5, 3)):
        expected = predicted_coefficient(sqrt(sum(component**2 for component in incoming)))
        print(f"k={incoming}, analytic R^9 coefficient {expected:.11g}.")
        ratios = []
        for cutoff in (24, 48, 96, 192, 384):
            measured, count, correction = weighted_shell(incoming, cutoff)
            ratio = measured / expected
            ratios.append(ratio)
            print(f"R={cutoff:3d}, shell points={count:8d}, coefficient ratio={ratio:.8f}, "
                  f"maximum boundary correction={correction:.5g}.")
        assert abs(ratios[-1] - 1) < .055
        assert abs(ratios[-1] - 1) < abs(ratios[0] - 1)


if __name__ == "__main__":
    check_exact_small_sections()
    check_surface()
