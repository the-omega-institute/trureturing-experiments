#!/usr/bin/env python3
"""Exact finite checks for the cyclic Weierstrass four-jet Serre construction."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ARITHMETIC = "ch39-metric-serre-three-charge-self-dual-bundle.py"
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    ARITHMETIC: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
}
F = (0, 1, -1, 0, 1, 0)
H = (1, 0, 0, 1, 0, 1)
R = ((0, 0, 0, -1), (1, 0, 0, -1), (0, 1, 0, -1), (0, 0, 1, -1))
SYMPLECTIC_BASIS = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 1), (0, 0, 0, 1))


def identity(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def apply(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector, strict=True)) for row in matrix)


def check_native_geometry(arithmetic):
    multiply = arithmetic["multiply"]
    determinant = arithmetic["determinant"]
    exterior_square = arithmetic["exterior_square"]
    bilinear = arithmetic["bilinear"]
    pairs = arithmetic["PAIRS"]
    sign = arithmetic["permutation_sign"]
    axes = range(4)
    eye = identity(4)
    gram = tuple(tuple(int(i == j) - Fraction(1, 5) for j in axes) for i in axes)
    inverse = tuple(tuple(1 + int(i == j) for j in axes) for i in axes)
    steps = (*eye, (-1,) * 4)
    assert multiply(gram, inverse) == eye and determinant(gram) == Fraction(1, 5)
    assert determinant(R) == 1 and multiply(tuple(zip(*R)), multiply(gram, R)) == gram
    assert tuple(apply(R, v) for v in steps) == steps[1:] + steps[:1]
    assert all(gcd(*(a - b for a, b in zip(v, w))) == 1 for v, w in combinations(steps, 2))
    assert apply(tuple(zip(*exterior_square(R))), F) == F
    assert determinant(tuple(tuple(eye[i][j] - R[i][j] for j in axes) for i in axes)) == 5

    wedge = tuple(tuple(sign(ab + cd) if len(set(ab + cd)) == 4 else 0 for cd in pairs)
                  for ab in pairs)
    covector_gram = exterior_square(inverse)
    star = multiply(wedge, covector_gram)
    assert multiply(star, star) == tuple(tuple(5 * entry for entry in row) for row in identity(6))
    assert apply(star, F) == tuple(-2 * f - h for f, h in zip(F, H))
    assert (F[0], H[0], F[1], H[1]) == (0, 1, 1, 0)
    assert tuple(-bilinear(a, wedge, b) for a, b in product((F, H), repeat=2)) == (2, 1, 1, -2)
    assert tuple(bilinear(a, covector_gram, b) for a, b in product((F, H), repeat=2)) == (5, 0, 0, 5)
    # Discriminant of d²/2 = m² + mn - n²; Hodge bound 1 + sqrt(5)/2 < 4.
    assert 2**2 < 1**2 - 4 * (1) * (-1) < 3**2
    assert 5 < (2 * (4 - 1))**2
    small_square_two = []
    for m, n in product((-1, 0, 1), repeat=2):
        if m * m + n * n <= 1 and m * m + m * n - n * n == 1:
            small_square_two.append((m, n))
    assert small_square_two == [(-1, 0), (1, 0)]
    print("native G0, R and integral Hodge plane verified; area <= f leaves only +f")

    alternating = [[0] * 4 for _ in axes]
    for (i, j), value in zip(pairs, F, strict=True):
        alternating[i][j], alternating[j][i] = value, -value
    symplectic = ((0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0))
    assert determinant(SYMPLECTIC_BASIS) == 1
    assert multiply(tuple(zip(*SYMPLECTIC_BASIS)), multiply(alternating, SYMPLECTIC_BASIS)) == symplectic
    inverse_basis = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, -1), (0, 0, 0, 1))
    assert multiply(inverse_basis, SYMPLECTIC_BASIS) == eye
    rotation = multiply(inverse_basis, multiply(R, SYMPLECTIC_BASIS))
    assert multiply(tuple(zip(*rotation)), multiply(symplectic, rotation)) == symplectic

    def refinement(vector, characteristic):
        p1, p2, q1, q2 = vector
        return (p1 * q1 + p2 * q2 + sum(a * b for a, b in zip(vector, characteristic))) % 2

    fixed = [bits for bits in product((0, 1), repeat=4)
             if all(refinement(column, bits) == bit for column, bit in zip(zip(*rotation), bits))]
    assert fixed == [(1, 1, 1, 0)]
    alpha1, alpha2, beta1, beta2 = fixed[0]
    assert (alpha1 * beta1 + alpha2 * beta2) % 2 == 1
    assert tuple(bilinear(steps[0], alternating, v) for v in steps) == (0, 0, 1, -1, 0)
    # For Fourier direction k, f(w_k, conjugate(w_k)) = 10i sin(4*pi*k/5).
    holomorphic = tuple(k for k in range(1, 5) if (2 * k) % 5 in (1, 2))
    assert holomorphic == (1, 3)
    [(tangent, normal)] = [(a, b) for a, b in permutations(holomorphic) if (3 * a) % 5 == b]
    assert (tangent, normal) == (1, 3)
    print("unique fixed symmetric characteristic (1,1;1,0) is odd; tangent weights (1,3) mod 5")
    return tangent, normal


def multiply_series(left, right, order):
    coeffs = [Fraction(0)] * order
    for i, a in enumerate(left):
        for j, b in enumerate(right[:order - i]):
            coeffs[i + j] += a * b
    return coeffs


def check_curve_and_jet(tangent, normal):
    # At infinity x=u^-2, y=u^-5 sqrt(1+u^10). Work modulo u^14.
    order = 14
    one = [Fraction(1)] + [Fraction(0)] * (order - 1)
    radicand = one.copy()
    radicand[10] = 1
    inverse_root = one.copy()
    inverse_root[10] = Fraction(-1, 2)
    assert multiply_series(multiply_series(inverse_root, inverse_root, order), radicand, order) == one
    t, s = [Fraction(0)] * order, [Fraction(0)] * order
    for power, coeff in enumerate(inverse_root[:order - 1]):
        t[power + 1] = -2 * coeff / (power + 1)
    for power, coeff in enumerate(inverse_root[:order - 3]):
        s[power + 3] = -2 * coeff / (power + 3)
    assert [(j, v) for j, v in enumerate(t) if v] == [(1, -2), (11, Fraction(1, 11))]
    assert [(j, v) for j, v in enumerate(s) if v] == [(3, Fraction(-2, 3)), (13, Fraction(1, 13))]
    t_cubed = multiply_series(multiply_series(t, t, order), t, order)
    assert all(s[j] == t_cubed[j] / 12 for j in range(13)) and s[3] != 0
    assert all((j * tangent) % 5 == tangent for j, v in enumerate(t) if v)
    assert all((j * tangent) % 5 == normal for j, v in enumerate(s) if v)
    print("Abel coordinates give s = t^3/12 + O(t^13); straight tangent contact is exactly 3")

    length = 4
    socle = length - 1
    even = tuple(j for j in range(length) if j % 2 == 0)
    annihilator = tuple(j for j in range(length) if j not in even)
    assert even == (0, 2) and annihilator == (1, 3)
    residue = tuple(tuple(int(i + j == socle) for j in range(length)) for i in range(length))
    assert residue == tuple(row[::-1] for row in identity(length))
    assert tuple(j for j in range(length) if residue[0][j]) == (3,)
    assert tuple(j for j in range(length) if residue[2][j]) == (1,)
    canonical = (tangent + normal) % 5
    twists = [a for a in range(5) if (2 * a + canonical + socle * tangent) % 5 == 0]
    assert twists == [4]
    [twist] = twists
    invariant = tuple(j for j in annihilator if (2 * twist + canonical + j * tangent) % 5 == 0)
    assert invariant == (socle,)
    assert (twist + normal + length * tangent) % 5 == -twist % 5
    fiber = ((twist + normal) % 5, (twist + length * tangent) % 5)
    assert fiber == (2, 3) and sum(fiber) % 5 == 0
    print("residue coefficient t^3 is the invariant unit class; endpoint twist 4; fiber weights (2,3)")

    polarization_square = 2
    charge = length - polarization_square
    orbit_charge = 5 - polarization_square
    assert (charge, orbit_charge) == (2, 3)
    assert Fraction(charge, orbit_charge) == Fraction(2, 3)
    print("c2_complex = ch2_physical = 2; reduced free orbit charge 3; YM ratio 2/3")


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    print(f"source SHA-256 matches: {len(SOURCE_HASHES)}")
    tangent, normal = check_native_geometry(run_path(str(HERE / ARITHMETIC)))
    check_curve_and_jet(tangent, normal)


if __name__ == "__main__":
    main()
