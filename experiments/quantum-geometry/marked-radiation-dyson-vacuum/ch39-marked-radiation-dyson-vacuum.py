"""Full tensor vertex and vacuum Dyson replay.

Run with Python 3, NumPy, SciPy and mpmath. The positional argument may point
to the pinned #2199 tensor script. The lattice sum uses the leading vertex.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import factorial, pi, prod, sqrt
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


C = 1 / sqrt(3)
L = 1 / (3 * C)
PREF = L**3 / (4 * C**3.5 * sqrt(2 * (2 * pi)**3))
GEOMETRY_HASH = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"
TIME_POWERS = tuple(range(-3, 4))
LEFT, RIGHT = .6, 2.0


def check_tensor(geometry):
    evaluate, norm = geometry["tensor_bracket"], geometry["mode_norm"]
    time = mp.mpf(13) / 11
    for modes in (
        ((1, 0, 0), (0, 1, 0), (-1, -1, 0)),
        ((2, -1, 3), (1, 4, -2), (-3, -3, -1)),
        ((1, 0, 0), (1, 0, 0), (-2, 0, 0)),
    ):
        modes = np.array(modes)
        lengths = [norm(mode) for mode in modes]
        area_squared = sum(int(component)**2 for component in np.cross(modes[0], modes[1]))
        top = area_squared * mp.fprod(lengths) * mp.fsum(lengths) * time**3 / 216
        integer_scales = range(1, 10)
        matrix = mp.matrix([[scale**j for j in range(9)] for scale in integer_scales])
        coefficients = mp.lu_solve(matrix, [
            evaluate(scale * modes, 1 / time, (1, 1, 1))[0] for scale in integer_scales
        ])
        control = evaluate(11 * modes, 1 / time, (1, 1, 1))[0]
        assert mp.almosteq(mp.polyval(coefficients[::-1], 11), control, rel_eps=mp.mpf("1e-65"))
        assert mp.almosteq(coefficients[8], top, rel_eps=mp.mpf("1e-65"), abs_eps=mp.mpf("1e-65"))
        labeled = 2 * PREF * time**2 * coefficients[8] / mp.sqrt(mp.fprod(lengths))
        expected = PREF * (mp.mpf(1) / 3) * time**5 * area_squared * mp.fsum(lengths) * mp.sqrt(
            mp.fprod(lengths)
        ) / 36
        assert mp.almosteq(labeled, expected, rel_eps=mp.mpf("1e-65"), abs_eps=mp.mpf("1e-65"))
        print(f"Area squared {area_squared}, full labeled degree-13/2 coefficient {mp.nstr(labeled, 12)}.")


def window(times):
    position = 2 * (times - LEFT) / (RIGHT - LEFT) - 1
    return np.exp(-1 / (1 - position**2))


def vertex_coefficients(geometry, modes, scale):
    evaluate, norm = geometry["tensor_bracket"], geometry["mode_norm"]
    vectors = scale * modes
    lengths = [norm(mode) for mode in vectors]
    times = [mp.mpf(index) / 8 for index in range(6, 13)]
    samples = [evaluate(vectors, 1 / time, (1, 1, 1))[0] for time in times]
    matrix = mp.matrix([[time**power for power in TIME_POWERS] for time in times])
    coefficients = mp.lu_solve(matrix, samples)
    time = mp.mpf(19) / 13
    control = evaluate(vectors, 1 / time, (1, 1, 1))[0]
    assert mp.almosteq(
        mp.fsum(coefficient * time**power for power, coefficient in zip(TIME_POWERS, coefficients)),
        control, rel_eps=mp.mpf("1e-65"),
    )
    # Divide the labeled amplitude by scale^(13/2) for stable quadrature.
    prefactor = 2 * PREF / float(mp.sqrt(mp.fprod(lengths))) / scale**6.5
    time_coefficients = [prefactor * complex(coefficient) for coefficient in coefficients]
    return C * float(mp.fsum(lengths)), time_coefficients


def check_dyson(geometry):
    modes = np.array(((1, 0, 0), (0, 1, 0), (-1, -1, 0)))
    nodes, weights = roots_legendre(320)
    normal_times = (RIGHT + LEFT) / 2 + (RIGHT - LEFT) / 2 * nodes
    normal_weights = (RIGHT - LEFT) / 2 * weights
    asymptotic_errors = []
    for multiple in (1, 4, 16, 64, 256):
        omega, coefficients = vertex_coefficients(geometry, modes, multiple)

        def amplitude(times):
            return window(times) * sum(
                coefficient * times**(power + 2)
                for power, coefficient in zip(TIME_POWERS, coefficients)
            )

        integrated = np.dot(normal_weights, np.exp(1j * omega * normal_times) * amplitude(normal_times))
        if omega > 300:
            fine_nodes, fine_weights = roots_legendre(640)
            points = (RIGHT + LEFT) / 2 + (RIGHT - LEFT) / 2 * fine_nodes
            integrated = (RIGHT - LEFT) / 2 * np.dot(
                fine_weights, np.exp(1j * omega * points) * amplitude(points)
            )

        def correlation(lag):
            size = (RIGHT - LEFT - lag) / 2
            if size <= 0:
                return 0j
            times = (RIGHT + LEFT + lag) / 2 + size * nodes
            return size * np.dot(weights, amplitude(times).conjugate() * amplitude(times - lag))

        def transformed(part, weight):
            return quad(
                lambda lag: getattr(correlation(lag), part), 0, RIGHT - LEFT, weight=weight,
                wvar=omega, epsabs=3e-19, epsrel=1e-11, limit=120,
            )[0]

        second = complex(
            -transformed("real", "cos") - transformed("imag", "sin"),
             transformed("real", "sin") - transformed("imag", "cos"),
        )
        leading = np.dot(normal_weights, np.abs(amplitude(normal_times))**2) / omega
        assert abs(second.real + abs(integrated)**2 / 2) < 2e-10 * leading
        asymptotic_errors.append(abs(second.imag / leading - 1))
        print(f"Omega={omega:8.3f}, imaginary Dyson / equal-time term={second.imag / leading:.9f}.")
    assert asymptotic_errors[-1] < .001
    assert asymptotic_errors[-1] < asymptotic_errors[2] / 40


def check_bose_factors():
    # The finite test includes multiplicity-two triples even though their
    # degree-eight angular symbol vanishes.
    modes = {point for point in product(range(-2, 3), repeat=3) if any(point)}
    triples = Counter()
    for first, second in product(modes, repeat=2):
        third = tuple(-x - y for x, y in zip(first, second))
        if third in modes:
            triples[tuple(sorted((first, second, third)))] += 1
    ordered_weight = Fraction(0)
    unordered_weight = Fraction(0)
    for triplet, occurrences in triples.items():
        denominator = prod(factorial(count) for count in Counter(triplet).values())
        assert occurrences * denominator == 6
        full_label_squared = sum(sum(component**2 for component in momentum) for momentum in triplet)
        ordered_weight += Fraction(occurrences * full_label_squared, 6)
        unordered_weight += Fraction(full_label_squared, denominator)
    repeated = ((-2, 0, 0), (1, 0, 0), (1, 0, 0))
    assert triples[repeated] == 3
    assert ordered_weight == unordered_weight
    print("Ordered counting agrees with the normalized repeated-daughter Bose factors.")


def continuum_integral():
    # Rotational measure in three triangle lengths is 8 pi^2 P Q K.
    # Symmetry lets K be the largest side and P<=Q, cancelling 1/6.
    nodes, weights = roots_legendre(20)
    q = .75 + .25 * nodes
    p = .5 + (q - .5) * nodes[:, None]
    q = q[None, :]
    area_squared = p**2 * q**2 - ((1 - p**2 - q**2) / 2)**2
    polynomial = area_squared**2 * (p + q + 1) * (p * q)**2
    result = np.sum((q - .5) * weights[:, None] * (.25 * weights) * polynomial)
    return 8 * pi**2 / 18 * result


def lattice_sum(radius):
    axis = np.arange(-radius, radius + 1, dtype=np.int64)
    vectors = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), axis=-1).reshape(-1, 3)
    q_squared = np.sum(vectors**2, axis=1)
    interior = (q_squared > 0) & (q_squared <= radius**2)
    vectors, q_squared = vectors[interior], q_squared[interior]
    q_lengths = np.sqrt(q_squared)
    total = 0.
    for x in range(1, radius + 1):
        for y in range(x + 1):
            for z in range(y + 1):
                p = (x, y, z)
                p_squared = x**2 + y**2 + z**2
                if p_squared > radius**2:
                    continue
                # Multiplicity of this signed-permutation orbit of p.
                multiplicity = 6 * 2**sum(value != 0 for value in p)
                multiplicity //= prod(factorial(value) for value in Counter(p).values())
                dot = vectors @ p
                k_squared = p_squared + q_squared + 2 * dot
                accepted = (k_squared > 0) & (k_squared <= radius**2)
                area_squared = p_squared * q_squared[accepted] - dot[accepted]**2
                p_length, q_length, k_length = sqrt(p_squared), q_lengths[accepted], np.sqrt(k_squared[accepted])
                weights = area_squared.astype(float)**2 * (p_length + q_length + k_length)
                total += multiplicity * np.dot(weights, p_length * q_length * k_length)
    return total / 6


def check_lattice():
    expected = continuum_integral()
    cutoff_ratios = []
    for cutoff in (4, 6, 8, 12, 16, 24):
        ratio = lattice_sum(cutoff) / cutoff**18 / expected
        cutoff_ratios.append(ratio)
        print(f"Leading lattice phase at R={cutoff:2d}, ratio to continuum R^18 coefficient={ratio:.8f}.")
    assert abs(cutoff_ratios[-1] - 1) < .04
    assert abs(cutoff_ratios[-1] - 1) < abs(cutoff_ratios[0] - 1)
    nodes, weights = roots_legendre(160)
    times = (RIGHT + LEFT) / 2 + (RIGHT - LEFT) / 2 * nodes
    time_integral = (RIGHT - LEFT) / 2 * np.dot(weights, window(times)**2 * times**10)
    print(f"Leading vacuum phase coefficient including normalization={PREF**2 * C**3 / 1296 * expected * time_integral:.12g}.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("geometry", nargs="?", type=Path,
                        default=adjacent / "marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py")
    source = parser.parse_args().geometry
    assert sha256(source.read_bytes()).hexdigest() == GEOMETRY_HASH
    geometry = run_path(str(source))
    mp.mp.dps = 105
    check_tensor(geometry)
    check_bose_factors()
    check_dyson(geometry)
    check_lattice()


if __name__ == "__main__":
    main()
