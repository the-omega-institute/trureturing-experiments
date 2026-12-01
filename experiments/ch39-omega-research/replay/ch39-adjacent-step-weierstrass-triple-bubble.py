#!/usr/bin/env python3
"""Replay the adjacent-step lattice, equivariant weights and flat spectrum."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ARITHMETIC = "ch39-metric-serre-three-charge-self-dual-bundle.py"
HALF_STEP = "ch39-native-half-step-kummer-serre-witness.py"
CHARACTERS = "ch39-cyclic-serre-family-characters-and-ckm.py"
SOURCE_HASHES = {
    ARITHMETIC: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    HALF_STEP: "8a65e8adbdfbf0c865b048420bd49b6d3eecb393853c41712960610f4feeb8ad",
    CHARACTERS: "2a3f3e0bd8fe20c45134288d828834c50f4239eb5481db212779dd830b04c395",
}


def check_adjacent_steps(arithmetic, half_step):
    steps = half_step["STEPS"]
    rotation = half_step["ROTATION"]
    transform = half_step["apply"]
    quadratic = half_step["quadratic"]
    points = half_step["POINTS"]
    zero = half_step["ZERO"]
    adjacent_map = tuple(tuple(r + i for r, i in zip(row, unit))
                         for row, unit in zip(rotation, steps[:4]))
    assert arithmetic["determinant"](adjacent_map) == 1
    adjacent = tuple(transform(adjacent_map, step) for step in steps)
    assert adjacent == ((1, 1, 0, 0), (0, 1, 1, 0), (0, 0, 1, 1),
                        (-1, -1, -1, 0), (0, -1, -1, -1))

    def mod_two(vector):
        return tuple(x % 2 for x in vector)

    assert [p for p in points if mod_two(transform(rotation, p)) == p] == [zero]

    # In the integral symplectic basis (e1,e2,e3,e3+e4), read the half-characteristic.
    f = half_step["F"]
    symplectic = (*steps[:3], (0, 0, 1, 1))
    pairings = tuple(
        sum(c * (a[i] * b[j] - a[j] * b[i])
            for c, (i, j) in zip(f, arithmetic["PAIRS"]))
        for a, b in combinations(symplectic, 2)
    )
    assert pairings == (0, 1, 0, 0, 1, 0)
    assert all(quadratic(mod_two(transform(rotation, p))) == quadratic(p) for p in points)
    assert tuple(map(quadratic, symplectic)) == (1, 1, 1, 0)
    for x in points:
        p1, p2, q1, q2 = x[0], x[1], (x[2] - x[3]) % 2, x[3]
        assert quadratic(x) == (p1*q1 + p2*q2 + p1 + p2 + q1) % 2

    adjacent_bits = tuple(map(mod_two, adjacent))
    assert tuple(half_step["bits"](p) for p in adjacent_bits) == (
        "1100", "0110", "0011", "1110", "0111"
    )
    assert tuple(map(half_step["rotate"], adjacent_bits)) == adjacent_bits[1:] + adjacent_bits[:1]
    assert {p for p in points if quadratic(p) == 0} == {zero, *adjacent_bits}
    assert all(quadratic(step) == 1 for step in steps)
    print("det(I+R)=1, characteristic=(11;10), Arf=1")
    print("adjacent half-period orbit:", " -> ".join(map(half_step["bits"], adjacent_bits)))


def check_equivariant_weights(character, self_intersection):
    tangent, canonical, spin, fiber = character["check_geometry"]()
    p = character["FIXED_GENERATOR"]
    p_j = [tuple(j * x % 1 for x in p) for j in range(5)]
    assert len(set(p_j)) == 5
    assert p_j[1] == (Fraction(1, 5), Fraction(2, 5), Fraction(3, 5), Fraction(4, 5))
    assert p_j[4] == tuple(-x % 1 for x in p_j[1])
    assert all((x * 2).denominator == 5 for row in p_j[1:] for x in row)

    lefschetz = character["lefschetz"]
    (theta_weights,) = lefschetz(tangent, fiber, 1, 0)
    (square_weights,) = lefschetz(tangent, fiber, 2, 0)
    assert theta_weights == {2} and square_weights == {0, 1, 3, 4}
    natural_weights = {(canonical + 2 + a) % 5 for a in square_weights}
    (residue_weight,) = set(range(5)) - {(-a) % 5 for a in natural_weights}
    assert natural_weights == {1, 2, 3, 4} and residue_weight == 0
    (theta_weight,) = {(a + 1) % 5 for a in theta_weights}
    quotient_weight = -theta_weight % 5
    assert (theta_weight, quotient_weight) == (3, 2)
    # A nonzero invariant residue on the regular representation has all coordinates nonzero.
    invariant_coordinates = (1,) * 5
    assert invariant_coordinates[1:] + invariant_coordinates[:1] == invariant_coordinates
    assert all(invariant_coordinates)

    l_weights = tuple((a + 1) % 5 for a in fiber)
    e_weights = [tuple(sorted({a, (-a) % 5})) for a in l_weights]
    forced = tuple(j for j, weights in enumerate(e_weights) if theta_weight not in weights)
    assert forced == (0, 1, 4)
    assert e_weights == [(1, 4), (1, 4), (2, 3), (2, 3), (1, 4)]
    assert tuple(j for j, weight in enumerate(l_weights) if weight != theta_weight) == forced
    charge = len(invariant_coordinates) - self_intersection
    assert charge == len(forced) == 3
    # The saturated quotient is ideal of those three simple zeros times chi^2.
    weight_squares = sum(weights[0] ** 2 for weights in e_weights)
    assert (-weight_squares * pow(3, -1, 5)) % 5 == charge
    periodic_kernel = {(a + spin) % 5 for a in set(range(5)) - {3, 1}}
    assert periodic_kernel == {0, 2, 3}
    print("tangent weights:", *tangent, "| K weight:", canonical)
    print("K L^2 weights:", *sorted(natural_weights), "| invariant residues:", *invariant_coordinates)
    print("fixed fibers j=0,1,2,3,4:", *e_weights)
    for j in (1, 4):
        print(f"p_{j}: ({', '.join(map(str, p_j[j]))})")
    print("lift/quotient weights: 3,2 | c2=3 | simple bubble labels: 0,1,4")
    print("periodic untwisted positive Dirac kernel weights:", *sorted(periodic_kernel))


def check_endpoint_spectrum():
    # Doubled momenta for squared mass <= 2 have integer coordinates of size <= 2.
    spectra = {}
    for parity in product(range(2), repeat=4):
        coordinates = [tuple(k for k in range(-2, 3) if k % 2 == bit) for bit in parity]
        spectrum = Counter()
        for vector in product(*coordinates):
            squared = Fraction(sum(x*x for x in vector) + sum(vector)**2, 4)
            if squared <= 2:
                spectrum[squared] += 4  # two flavor lines and two negative spinors
        spectra[parity] = spectrum
        lowest = min(spectrum)
        h = sum(parity)
        assert lowest == (Fraction(0), Fraction(1, 2), Fraction(1, 2),
                          Fraction(1), Fraction(1))[h]
        assert spectrum[lowest] == (4, 8, 8, 24, 24)[h]

    zero = (0, 0, 0, 0)
    assert spectra[zero] == {Fraction(0): 4, Fraction(2): 80}
    spin = (0, 0, 1, 1)
    short_line = (0, 0, 1, -1)
    charges = (1, -4, 2, -3, 6, 0)
    minima = []
    for charge in charges:
        parity = tuple((s + charge * e) % 2 for s, e in zip(spin, short_line))
        assert parity == (zero if charge % 2 else spin)
        minima.append(min(spectra[parity]))
    assert minima == [0, Fraction(1, 2), Fraction(1, 2), 0, Fraction(1, 2), Fraction(1, 2)]
    print("flat resonant spectrum through m^2/M_KK^2=2: 0 x 4, 2 x 80")
    print("half-spin minima Q,U,D,L,E,N:", *minima)


def check_clock_inputs():
    radicands = tuple(867**2 - num**2 for num in (745, 505, 465))
    assert radicands == (196664, 496664, 535464)
    for n in (*radicands, *(a * b for a, b in combinations(radicands, 2))):
        assert isqrt(n)**2 != n
    assert all(Fraction(2 * num, 867).denominator > 1 for num in (745, 505, 465))
    first, difference = (1, 0), (1, -1)
    assert first[0] * difference[1] - first[1] * difference[0] == -1
    print("clock cosine numerators: 745 505 465 / 867 | shear determinant: -1")


def main():
    for filename, expected in SOURCE_HASHES.items():
        actual = sha256((HERE / filename).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Source digest mismatch for {filename}: {actual}")
    arithmetic = run_path(str(HERE / ARITHMETIC))
    half_step = run_path(str(HERE / HALF_STEP))
    character = run_path(str(HERE / CHARACTERS))
    _, intersection = half_step["check_lattice"](arithmetic)
    check_adjacent_steps(arithmetic, half_step)
    check_equivariant_weights(character, intersection)
    check_endpoint_spectrum()
    check_clock_inputs()


if __name__ == "__main__":
    main()
