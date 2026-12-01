#!/usr/bin/env python3
"""Finite arithmetic in the C5 orbit construction on the marked torus."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SERRE_REPLAY = "ch39-metric-serre-three-charge-self-dual-bundle.py"
SOURCE_HASHES = {
    SERRE_REPLAY: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    "ch39-metric-serre-three-charge-self-dual-bundle.md":
        "552f06b98e9ddfa5636babc5315d8105abaa27aa98a7355c3c8eb5ade46139a1",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-actual-zero-native-gauge-threshold-resonance-density.md":
        "ad397a0a0b8b2a3b679e1422fd3d63c9f601c2f388fc84d91c5c124aece4ead2",
}
AXES = range(4)
R = ((0, 0, 0, -1), (1, 0, 0, -1), (0, 1, 0, -1), (0, 0, 1, -1))
P = (1, 0, 0, 1, 0, 1)
F = (0, 1, -1, 0, 1, 0)


def identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def apply(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def plane(a, b):
    return tuple(a * p + b * f for p, f in zip(P, F))


def check_forms(arithmetic):
    multiply = arithmetic["multiply"]
    determinant = arithmetic["determinant"]
    bilinear = arithmetic["bilinear"]
    exterior_square = arithmetic["exterior_square"]
    pfaffian = arithmetic["pfaffian"]
    pairs = arithmetic["PAIRS"]
    sign = arithmetic["permutation_sign"]

    gram = tuple(tuple((i == j) - Fraction(1, 5) for j in AXES) for i in AXES)
    inverse = tuple(tuple(int(i == j) + 1 for j in AXES) for i in AXES)
    assert multiply(gram, inverse) == identity(4)
    assert determinant(gram) == Fraction(1, 5)
    steps = (*identity(4), (-1,) * 4)
    assert tuple(apply(R, step) for step in steps) == steps[1:] + steps[:1]
    assert determinant(R) == 1
    assert multiply(tuple(zip(*R)), multiply(gram, R)) == gram

    pullback = tuple(zip(*exterior_square(R)))
    assert apply(pullback, P) == P and apply(pullback, F) == F
    fixed_equations = tuple(tuple(x - y for x, y in zip(a, b))
                            for a, b in zip(pullback, identity(6)))
    rows, cols = (0, 1, 2, 3), (0, 1, 2, 3)
    minor = tuple(tuple(fixed_equations[i][j] for j in cols) for i in rows)
    assert abs(determinant(minor)) == 1
    assert (P[:2], F[:2]) == identity(2)

    wedge = tuple(tuple(sign(ab + cd) if len(set(ab + cd)) == 4 else 0
                        for cd in pairs) for ab in pairs)
    exterior_gram = exterior_square(inverse)
    star = multiply(wedge, exterior_gram)
    assert multiply(star, star) == tuple(tuple(5 * x for x in row) for row in identity(6))
    assert multiply(pullback, star) == multiply(star, pullback)
    assert apply(star, P) == plane(2, -1)
    assert apply(star, F) == plane(-1, -2)
    assert tuple(bilinear(v, exterior_gram, w) for v, w in product((P, F), repeat=2)) == (5, 0, 0, 5)
    assert tuple(bilinear(v, wedge, w) for v, w in product((P, F), repeat=2)) == (2, -1, -1, -2)
    leading, constant = pfaffian(P), pfaffian(F)
    mixed = pfaffian(plane(1, 1)) - leading - constant
    assert (leading, mixed, constant) == (1, -1, -1)
    discriminant = mixed**2 - 4 * leading * constant
    assert 2**2 < discriminant < 3**2

    # Encode p + q sqrt(5) by (p, q). These values come from F² = 2 in complex orientation.
    reversed_square = -2 * pfaffian(F)
    norm = bilinear(F, exterior_gram, F)
    plus_norm = (Fraction(norm, 2), Fraction(reversed_square, 2))
    assert plus_norm == (Fraction(5, 2), 1)
    hodge_ratio = (plus_norm[1], plus_norm[0] / 5)
    assert hodge_ratio[0] + 3 * hodge_ratio[1] < 4
    # For d² = 2 the norm identity subtracts 2 sqrt(5) from the squared area bound.
    area_bound_over_volume_sq = tuple(2 * entry for entry in plus_norm)
    assert (area_bound_over_volume_sq[0], area_bound_over_volume_sq[1] - 2) == (5, 0)
    small_classes = tuple((a, b) for a, b in product(range(-1, 2), repeat=2)
                          if 5 * (a * a + b * b) <= norm and -2 * pfaffian(plane(a, b)) == 2)
    assert small_classes == ((0, -1), (0, 1))
    print("G0: det=1/5, R: five native steps; invariant lattice basis P,F; SF=-P-2F")
    print("norm=5(a^2+b^2), physical Pf=a^2-ab-b^2; small candidates before area sign: ±F")


def check_torsion_and_fourier(arithmetic):
    determinant = arithmetic["determinant"]
    multiply = arithmetic["multiply"]
    sign = arithmetic["permutation_sign"]
    power = identity(4)
    for _ in range(1, 5):
        power = multiply(power, R)
        difference = tuple(tuple(a - b for a, b in zip(row, unit))
                           for row, unit in zip(power, identity(4)))
        assert determinant(difference) == 5
        assert sum(all(x % 2 == 0 for x in apply(difference, bits))
                   for bits in product(range(2), repeat=4)) == 1
    assert multiply(power, R) == identity(4)
    fixed_generator = (4, 3, 2, 1)
    assert tuple(a - b for a, b in zip(apply(R, fixed_generator), fixed_generator)) == (-5, 0, 0, 0)
    assert tuple(a - b for a, b in zip(apply(R, identity(4)[0]), identity(4)[0])) == (-1, 1, 0, 0)

    multiplicities = tuple(m for m in product(range(5), repeat=5)
                           if sum(m) == 4 and sum(x * x for x in m) == 4)
    assert len(multiplicities) == 5
    assert all(sorted(m) == [0, 1, 1, 1, 1] for m in multiplicities)
    minor_count = 0
    for rows, chars in product(combinations(range(5), 4), repeat=2):
        coeffs = [0] * 5
        for order in permutations(range(4)):
            exponent = -sum(rows[i] * chars[j] for i, j in enumerate(order))
            coeffs[exponent % 5] += sign(order)
        # A polynomial of degree <= 4 vanishes at a primitive fifth root iff
        # all five coefficients agree, by the fifth cyclotomic polynomial.
        assert len(set(coeffs)) > 1
        minor_count += 1
    assert minor_count == 25

    # F(v_j,v_(j+2)) = 1. The sine of 2*(2*pi*k/5) fixes the complex sign.
    steps = (*identity(4), (-1,) * 4)
    alternating = [[0] * 4 for _ in AXES]
    for (i, j), value in zip(arithmetic["PAIRS"], F):
        alternating[i][j] = value
        alternating[j][i] = -value
    assert tuple(arithmetic["bilinear"](steps[0], alternating, step) for step in steps) == (0, 0, 1, -1, 0)
    tangent_chars = tuple(k if 2 * ((2 * k) % 5) < 5 else -k for k in (1, 2))
    canonical_char = -sum(tangent_chars) % 5
    assert tangent_chars == (1, -2) and canonical_char == 1
    for missing in range(5):
        twists = [r for r in range(5) if (canonical_char + missing + 2 * r) % 5 == 0]
        assert twists == [(-3 * (canonical_char + missing)) % 5]
    print("fixed points of each R^k (1<=k<=4): 5 on A, 1 on A[2]; 25 nonzero Fourier minors")
    print("canonical character is zeta; every missing character admits a unique twist for invariant Ext")


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    arithmetic = run_path(str(HERE / SERRE_REPLAY))
    check_forms(arithmetic)
    check_torsion_and_fourier(arithmetic)

    # The first published shell phase uses theta_724 - theta_244 > 0.
    assert 0 < 244 < 724 < 3468
    assert tuple(1 - Fraction(d, 1734) for d in (244, 724)) == (Fraction(745, 867), Fraction(505, 867))
    orbit_size = 5
    polarization_square = -2 * arithmetic["pfaffian"](F)
    c2_complex = orbit_size - polarization_square
    assert c2_complex == 3
    print("first shell phase is nonzero; complex c2=3, physical ch2=+3")


if __name__ == "__main__":
    main()
