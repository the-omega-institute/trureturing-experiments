#!/usr/bin/env python3
"""Replay the lattice and two-torsion incidence of the native Serre orbit."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ARITHMETIC = "ch39-metric-serre-three-charge-self-dual-bundle.py"
SOURCE_SHA256 = {
    ARITHMETIC: "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
}
AXES = range(4)
STEPS = (*tuple(tuple(int(i == j) for i in AXES) for j in AXES), (-1,) * 4)
ROTATION = tuple(zip(*STEPS[1:]))
P = (1, 0, 0, 1, 0, 1)
F = (0, 1, -1, 0, 1, 0)
ZERO = (0,) * 4
POINTS = tuple(product(range(2), repeat=4))


def apply(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector)) for row in matrix)


def check_lattice(arithmetic):
    multiply = arithmetic["multiply"]
    determinant = arithmetic["determinant"]
    exterior_square = arithmetic["exterior_square"]
    pfaffian = arithmetic["pfaffian"]
    bilinear = arithmetic["bilinear"]
    sign = arithmetic["permutation_sign"]
    pairs = arithmetic["PAIRS"]

    gram = tuple(tuple(int(i == j) - Fraction(1, 5) for j in AXES) for i in AXES)
    inverse = tuple(tuple(int(i == j) + 1 for j in AXES) for i in AXES)
    assert multiply(gram, inverse) == STEPS[:4]
    assert determinant(gram) == Fraction(1, 5)
    assert determinant(ROTATION) == 1
    assert multiply(tuple(zip(*ROTATION)), multiply(gram, ROTATION)) == gram
    assert tuple(apply(ROTATION, v) for v in STEPS) == STEPS[1:] + STEPS[:1]
    rotation_minus_identity = tuple(tuple(a - b for a, b in zip(row, unit))
                                    for row, unit in zip(ROTATION, STEPS[:4]))
    assert determinant(rotation_minus_identity) == 5

    pullback = tuple(zip(*exterior_square(ROTATION)))
    unit_forms = tuple(tuple(int(i == j) for i in range(6)) for j in range(6))
    for form in unit_forms:
        u, v, w, x, y, z = form
        assert apply(pullback, form) == (x, y, u - x - y, z, v + x - z, w + y + z)
    assert apply(pullback, P) == P and apply(pullback, F) == F
    assert (P[:2], F[:2]) == ((1, 0), (0, 1))

    wedge = tuple(tuple(sign(ab + cd) if len(set(ab + cd)) == 4 else 0
                        for cd in pairs) for ab in pairs)
    form_gram = exterior_square(inverse)
    star = multiply(wedge, form_gram)
    assert multiply(star, star) == tuple(tuple(5 * x for x in row) for row in unit_forms)
    assert apply(star, P) == tuple(2 * p - f for p, f in zip(P, F))
    assert apply(star, F) == tuple(-p - 2 * f for p, f in zip(P, F))
    assert tuple(bilinear(v, form_gram, w) for v, w in product((P, F), repeat=2)) == (5, 0, 0, 5)
    assert tuple(bilinear(v, wedge, w) for v, w in product((P, F), repeat=2)) == (2, -1, -1, -2)
    assert pfaffian(F) == -1 and 2**2 < 5 < Fraction(5, 2)**2

    # The square-two area bound implies a*a+b*b <= 1; enumerate that disk.
    candidates = []
    for a, b in product(range(-1, 2), repeat=2):
        form = tuple(a * p + b * f for p, f in zip(P, F))
        if a * a + b * b <= 1 and -2 * pfaffian(form) == 2:
            candidates.append((a, b))
    assert candidates == [(0, -1), (0, 1)]
    print("det(G0)=1/5; det(R-I)=5; fixed lattice=Zp+Zf; Sf=-p-2f")
    print("physical Pf=a^2-ab-b^2; norm^2=5(a^2+b^2); small square-two classes=+-f")
    return pairs, -2 * pfaffian(F)


def add(left, right):
    return tuple(a ^ b for a, b in zip(left, right))


def rotate(point):
    return tuple(x % 2 for x in apply(ROTATION, point))


def quadratic(point):
    x1, x2, x3, x4 = point
    return (sum(point) + x1 * x3 + x1 * x4 + x2 * x4) % 2


def bits(point):
    return "".join(map(str, point))


def check_two_torsion(pairs):
    assert [p for p in POINTS if rotate(p) == p] == [ZERO]
    for left, right in product(POINTS, repeat=2):
        pairing = sum(c * (left[i] * right[j] - left[j] * right[i])
                      for c, (i, j) in zip(F, pairs))
        assert quadratic(add(left, right)) == (quadratic(left) + quadratic(right) + pairing) % 2
    assert all(quadratic(rotate(p)) == quadratic(p) for p in POINTS)
    zeros = {p for p in POINTS if quadratic(p) == 0}
    native = tuple(tuple(x % 2 for x in v) for v in STEPS)
    good_other = ((0, 1, 0, 1), (1, 1, 0, 1), (1, 0, 0, 1), (1, 0, 1, 1), (1, 0, 1, 0))
    bad = ((0, 0, 1, 1), (1, 1, 1, 0), (0, 1, 1, 1), (1, 1, 0, 0), (0, 1, 1, 0))
    assert {ZERO, *native, *good_other, *bad} == set(POINTS)
    assert zeros == {ZERO, *bad}
    print("q=0: " + " ".join(bits(p) for p in sorted(zeros)))
    for label, orbit in (("native", native), ("other", good_other), ("theta", bad)):
        assert tuple(map(rotate, orbit)) == orbit[1:] + orbit[:1]
        q = quadratic(orbit[0])
        assert all(quadratic(p) == q for p in orbit)
        print(f"{label} q={q}: " + " -> ".join(map(bits, orbit)))

    for label, orbit in (("native", native), ("other", good_other)):
        # At two-torsion, the section with divisor 2(Theta+s) is nonzero
        # precisely at those points p with q(p+s)=1.
        assert all(not all(add(p, shift) in zeros for p in orbit) for shift in POINTS)
        supports = {shift: {p for p in orbit if add(p, shift) not in zeros} for shift in orbit}
        assert all(len(support) == 2 for support in supports.values())
        for omitted in orbit:
            remaining = set(orbit) - {omitted}
            pivot_pairs = []
            while remaining:
                shift, point = next(
                    (shift, next(iter(supports[shift] & remaining)))
                    for shift in orbit if len(supports[shift] & remaining) == 1
                )
                pivot_pairs.append(f"{bits(shift)}/{bits(point)}")
                remaining.remove(point)
            assert len(pivot_pairs) == 4
            print(f"{label} omit {bits(omitted)}: " + " ".join(pivot_pairs))
    return len(native)


def main():
    for name, expected in SOURCE_SHA256.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    pairs, square = check_lattice(run_path(str(HERE / ARITHMETIC)))
    point_count = check_two_torsion(pairs)
    assert (point_count, square, point_count - square) == (5, 2, 3)
    print("complex c2=5-2=3; physical ch2=+3")


if __name__ == "__main__":
    main()
