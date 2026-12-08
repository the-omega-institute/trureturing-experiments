"""Connected two- and four-particle vacuum-subtracted phase replay.

Run with Python 3, NumPy, SciPy and mpmath. An optional argument selects
the pinned #2199 tensor replay. The lattice sum uses the limiting symbols.
"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import factorial, pi, sqrt
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.special import roots_legendre


C = 1 / sqrt(3)
PREF = (1 / (3 * C))**3 / (4 * C**3.5 * sqrt(2 * (2 * pi)**3))
TENSOR_HASH = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"


def leading_bracket(k, cosine_squared, time, c, imaginary_unit):
    angle = 1 - 3 * cosine_squared
    transverse = 1 - cosine_squared
    return (
        k * time**3 * angle / 18 - k**3 * time**5 * transverse / 108
        + imaginary_unit * c * (
            5 * time**2 * angle / 18 - k**2 * time**4 * transverse / 18
        )
    )


def connected_symbol(radius, cosine_squared, time):
    return 2 * PREF / sqrt(radius) * leading_bracket(radius, cosine_squared, time, C, 1j)


def extract_at_infinity(samples):
    inverse_radii, values = zip(*samples)
    weights = [
        mp.fprod(-y / (x - y) for j, y in enumerate(inverse_radii) if i != j)
        for i, x in enumerate(inverse_radii)
    ]
    return mp.fsum(weight * value for weight, value in zip(weights, values))


def check_tensor(geometry):
    norm, evaluate = geometry["mode_norm"], geometry["tensor_bracket"]
    c = 1 / mp.sqrt(3)
    cases = (
        ((2, 0, 0), (1, 0, 0), mp.mpf(1)),
        ((2, 0, 0), (0, 1, 0), mp.mpf(1)),
        ((2, 0, 0), (1, 1, 0), mp.mpf(3) / 2),
        ((2, 0, 0), (1, 2, 3), mp.mpf(7) / 5),
        ((3, 4, 0), (-2, 3, 2), mp.mpf(11) / 7),
        ((3, 4, 0), (1, -2, 2), mp.mpf(4) / 3),
    )
    for incoming, direction, time in cases:
        k, direction = np.array(incoming), np.array(direction)
        K = norm(k)
        cosine_squared = (mp.mpf(int(k @ direction)) / (K * norm(direction)))**2
        target = leading_bracket(K, cosine_squared, time, c, mp.j)
        assert abs(target) > mp.mpf("0.001")
        errors = []
        for splitting in (True, False):
            signs = (1, -1, -1) if splitting else (1, 1, 1)
            samples = []
            for multiple in (384, 544, 768, 1088, 1536, 2176):
                p = multiple * direction
                q = (k if splitting else -k) - p
                vectors = (-k if splitting else k, p, q)
                bracket, _ = evaluate(vectors, 1 / time, signs)
                radius = norm(p)
                if multiple == 384:
                    swapped, _ = evaluate((vectors[0], q, p), 1 / time, signs)
                    assert mp.almosteq(swapped, bracket, rel_eps=mp.mpf("1e-60"))
                # Strip 2P*/sqrt(K). The full vertex still includes sqrt(PQ).
                normalized = time**2 * bracket / (radius**4 * mp.sqrt(radius * norm(q)))
                samples.append((1 / radius, normalized))
            expected = target if splitting else -target
            extrapolated = extract_at_infinity(samples)
            error = abs(extrapolated / expected - 1)
            assert error < mp.mpf("1e-9")
            assert abs(samples[-1][1] / expected - 1) < mp.mpf("0.02")
            errors.append(float(error))
        if cosine_squared == 1:
            # #2192 gives the ordered coefficient, with Lambda=P*/(9 sqrt(K)).
            full_planar = -2 * PREF / (9 * sqrt(float(K))) * (
                float(K * time**3) + 5j * C * float(time**2)
            )
            np.testing.assert_allclose(connected_symbol(float(K), 1, float(time)), full_planar, rtol=1e-15)
        print(f"k={incoming}, high direction={tuple(map(int, direction))}, split/stimulated limit errors {errors}.")


def check_occupation():
    weight = Fraction(5, 7)
    # Full labeled amplitude of distinct k, p, q has its squared value weight.
    for occupation in (0, 1, 2, 7, 24):
        before = factorial(occupation)
        after = factorial(occupation + 1)
        all_creation = weight * Fraction(after, before)
        assert all_creation == weight * (occupation + 1)
        vacuum = weight
        assert all_creation - vacuum == weight * occupation
        if occupation > 0:
            split = weight * occupation**2 * Fraction(factorial(occupation - 1), before)
            assert split == weight * occupation
    print("Exact Bose factors give m+1 for stimulated creation and m after vacuum subtraction.")


def continuum_coefficient(incoming, times, time_weights):
    radius = np.linalg.norm(incoming)
    latitude, angle_weights = roots_legendre(24)
    symbol = connected_symbol(radius, latitude[:, None]**2, times[None, :])
    angular_integral = 2 * pi * np.dot(angle_weights, 2 * np.abs(symbol)**2)
    return np.dot(time_weights, angular_integral) / (40 * C)


def lattice_coefficient(incoming, cutoff, times, time_weights):
    k_x, k_y, k_z = incoming
    radius = np.linalg.norm(incoming)
    axis = np.arange(-cutoff, cutoff + 1, dtype=np.int64)
    y, z = axis[:, None], axis[None, :]
    # Preintegrate the squared limiting symbol as a polynomial in cosine^2.
    nodes = np.array([0., .5, 1.])
    values = np.abs(connected_symbol(radius, nodes[:, None], times[None, :]))**2 @ time_weights
    coefficients = np.linalg.solve(np.array([np.ones(3), nodes, nodes**2]).T, values)
    total = 0.
    for x in axis:
        p_squared = x**2 + y**2 + z**2
        dot = k_x * x + k_y * y + k_z * z
        band = (p_squared >= (2 * radius)**2) & (p_squared <= cutoff**2)
        for sign in (-1, 1):
            q_squared = p_squared + radius**2 + sign * 2 * dot
            included = band & (q_squared >= (2 * radius)**2) & (q_squared <= cutoff**2)
            p_length = np.sqrt(p_squared[included])
            q_length = np.sqrt(q_squared[included])
            cosine_squared = (dot[included] / (radius * p_length))**2
            squared_symbol = np.polynomial.polynomial.polyval(cosine_squared, coefficients)
            gap = C * (p_length + q_length + sign * radius)
            assert np.all(gap > 0)
            total += np.sum(p_length**8 * squared_symbol / gap)
    return total / (2 * cutoff**10)


def check_lattice():
    nodes, weights = roots_legendre(160)
    times = 1.3 + .7 * nodes
    f = np.exp(-1 / (1 - nodes**2))
    time_weights = .7 * weights * f**2
    for incoming in ((2, 0, 0), (3, 4, 0)):
        limit = continuum_coefficient(incoming, times, time_weights)
        ratios = []
        for cutoff in (24, 48, 96, 192):
            ratio = lattice_coefficient(incoming, cutoff, times, time_weights) / limit
            ratios.append(ratio)
            print(f"k={incoming}, R={cutoff:2d}, leading phase/R^10 ratio {ratio:.9f}.")
        assert abs(ratios[-1] - 1) < .05
        assert abs(ratios[-1] - 1) < abs(ratios[0] - 1) / 5
        print(f"Positive continuum phase coefficient {limit:.12g}.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "tensor_replay", nargs="?", type=Path,
        default=adjacent / "marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py",
    )
    source = parser.parse_args().tensor_replay
    assert sha256(source.read_bytes()).hexdigest() == TENSOR_HASH
    geometry = run_path(str(source))
    mp.mp.dps = 105
    check_tensor(geometry)
    check_occupation()
    check_lattice()


if __name__ == "__main__":
    main()
