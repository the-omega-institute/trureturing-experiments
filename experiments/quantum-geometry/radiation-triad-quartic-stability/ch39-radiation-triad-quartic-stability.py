"""Full tensor coefficients and the isolated quartic triad Jacobi fixture.

Run with Python 3, NumPy and mpmath. Optional positional arguments select
the pinned #2199 tensor and #2242 quartic replays. The background is unit.
"""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path

import mpmath as mp
import numpy as np


GEOMETRY_SHA = "650c1a7bef1054549558eb4a980644e4b4e9da1cfebfa2cf54e1b36fa55eb85c"
QUARTIC_SHA = "28b2a46b59a66032104f77f003e76e41a3df794b50170f2dc154f59099f6d6fa"


def coefficients(geometry, quartic, triad):
    norm = geometry["mode_norm"]
    radii = [norm(vector) for vector in triad]
    c = 1 / mp.sqrt(3)
    volume = (2 * mp.pi)**3
    length = 1 / (3 * c)
    prefactor = length**3 / (4 * c**(mp.mpf(7)/2) * mp.sqrt(2 * volume))
    bracket, _ = geometry["tensor_bracket"](triad, mp.mpf(1), (1, 1, 1))
    B = 2 * prefactor * bracket / mp.sqrt(mp.fprod(radii))
    # Two equal creator labels and two equal annihilator labels divide the
    # fully polarized self coefficient by 2!^2. Cross labels are distinct.
    self_terms = [quartic(geometry, vector, vector)[0] / 4 for vector in triad]
    cross_terms = [quartic(geometry, first, second)[0] for first, second in combinations(triad, 2)]
    assert max(abs(value.imag) for value in (*self_terms, *cross_terms)) < mp.mpf("1e-65")
    self_sum = mp.fsum(value.real for value in self_terms)
    cross_sum = mp.fsum(value.real for value in cross_terms)
    return B, self_sum, cross_sum, c * mp.fsum(radii)


def leading_values(radii, area_squared):
    c = 1 / mp.sqrt(3)
    volume = (2 * mp.pi)**3
    total = mp.fsum(radii)
    prefactor = (1 / (3 * c))**3 / (4 * c**(mp.mpf(7)/2) * mp.sqrt(2 * volume))
    B = prefactor * c**2 * area_squared * total * mp.sqrt(mp.fprod(radii)) / 36
    alpha = area_squared**2 / (31104 * volume) * mp.fsum(
        first * second * (first**2 + second**2) for first, second in combinations(radii, 2)
    )
    ratio = 4 * mp.fsum(
        first**2 / second for i, first in enumerate(radii) for j, second in enumerate(radii) if i != j
    ) / total
    assert mp.almosteq(alpha * c * total / B**2, ratio)
    assert ratio >= 8 - mp.mpf("1e-90")
    return B, alpha, ratio


def check_dilation(geometry, quartic):
    family = (
        ("equilateral", ((1, 1, 0), (-1, 0, 1), (0, -1, -1))),
        ("right triangle", ((1, 0, 0), (0, 1, 0), (-1, -1, 0))),
        ("scalene", ((2, 1, -1), (-1, 3, 2), (-1, -4, -1))),
    )
    for name, triad in family:
        triad = np.array(triad)
        assert np.all(triad.sum(axis=0) == 0)
        radii = [geometry["mode_norm"](vector) for vector in triad]
        area_squared = sum(int(component)**2 for component in np.cross(triad[0], triad[1]))
        expected_B, expected_alpha, expected_ratio = leading_values(radii, area_squared)
        if name == "equilateral":
            assert mp.almosteq(expected_ratio, 8)
        errors = []
        for dilation in (8, 32, 128, 512):
            B, self_sum, cross_sum, free = coefficients(geometry, quartic, dilation * triad)
            alpha = self_sum + cross_sum
            assert alpha > 0
            B_ratio = B / (expected_B * dilation**(mp.mpf(13)/2))
            alpha_ratio = alpha / (expected_alpha * dilation**12)
            ratio = alpha * free / abs(B)**2
            errors.append(abs(ratio / expected_ratio - 1))
            print(f"{name}, N={dilation:3d}, B/leading={mp.nstr(B_ratio, 9)}, "
                  f"alpha/leading={mp.nstr(alpha_ratio, 9)}, |self/alpha|={mp.nstr(abs(self_sum/alpha), 7)}, "
                  f"alpha*nu/|B|²={mp.nstr(ratio, 11)}.")
        assert errors[-1] < mp.mpf(".002") and errors[-1] < errors[0] / 20
        assert abs(B_ratio - 1) < mp.mpf(".015")
        assert abs(alpha_ratio - 1) < mp.mpf(".003")
        assert abs(self_sum / alpha) < mp.mpf(".001")
        print(f"{name}, limiting ratio {mp.nstr(expected_ratio, 11)}.")
        check_occupation_operator(float(ratio), float(self_sum / alpha))


def check_occupation_operator(ratio, self_fraction):
    # On the equal-population sector the self term is n(n-1) and the
    # cross term is n^2. Use a common phase to make cubic edges positive.
    for x in (.003, .02, .08):
        maximum = 2048
        for n in range(maximum):
            diagonal = n + ratio * x**2 * (n*n - self_fraction*n)
            edge_sum = x * ((n+1)**1.5 + n**1.5)
            assert diagonal - edge_sum >= n/8 + 2*x**2*n*n - .5

    x = .08
    values = []
    for cutoff in (24, 48, 96, 192):
        value = 0j
        for n in range(cutoff, -1, -1):
            diagonal = n + ratio * x**2 * (n*n - self_fraction*n)
            value = 1 / (diagonal - 1j - x**2 * (n+1)**3 * value)
        values.append(value)
    assert values[-1].imag > 0 and abs(values[-1] - values[-2]) < 1e-12
    print(f"Sampled occupation bound and vacuum resolvent cutoff checks pass, m(i)={values[-1]:.9f}.")


def main():
    adjacent = Path(__file__).resolve().parent.parent
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "geometry", nargs="?", type=Path,
        default=adjacent / "marked-radiation-nonplanar-symbol/ch39-marked-radiation-nonplanar-symbol.py",
    )
    parser.add_argument(
        "quartic", nargs="?", type=Path,
        default=adjacent / "marked-radiation-quartic-wick/ch39-marked-radiation-quartic-wick.py",
    )
    paths = parser.parse_args()
    assert sha256(paths.geometry.read_bytes()).hexdigest() == GEOMETRY_SHA
    assert sha256(paths.quartic.read_bytes()).hexdigest() == QUARTIC_SHA
    geometry = run_path(str(paths.geometry))
    quartic = run_path(str(paths.quartic))
    mp.mp.dps = 130
    check_dilation(geometry, quartic["quartic_tensor"])


if __name__ == "__main__":
    main()
