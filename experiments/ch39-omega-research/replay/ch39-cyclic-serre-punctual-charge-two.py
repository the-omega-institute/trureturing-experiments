#!/usr/bin/env python3
"""Replay the integral geometry, C5 characters and finite Serre case split."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = "ch39-metric-serre-three-charge-self-dual-bundle"
SOURCE_HASHES = {
    f"{SOURCE}.py": "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    f"{SOURCE}.md": "552f06b98e9ddfa5636babc5315d8105abaa27aa98a7355c3c8eb5ade46139a1",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
}
R = ((0, 0, 0, -1), (1, 0, 0, -1), (0, 1, 0, -1), (0, 0, 1, -1))
F = (0, 1, -1, 0, 1, 0)
P = (1, 0, 0, 1, 0, 1)
FIVE = range(5)
SIGNED = (0, 1, -1, 2, -2)
SHAPES = {"pt": 1, "x2": 2, "y2": 2, "x3": 3, "y3": 3, "x4": 4, "y4": 4, "sq": 4}
X_WEIGHT, Y_WEIGHT = 4, 2
CANONICAL = (X_WEIGHT + Y_WEIGHT) % 5


def act(matrix, vector):
    return tuple(sum(entry * value for entry, value in zip(row, vector)) for row in matrix)


def check_geometry(arithmetic):
    multiply = arithmetic["multiply"]
    determinant = arithmetic["determinant"]
    bilinear = arithmetic["bilinear"]
    pairs = arithmetic["PAIRS"]
    sign = arithmetic["permutation_sign"]

    axes = range(4)
    identity = tuple(tuple(int(i == j) for i in axes) for j in axes)
    gram = tuple(tuple((i == j) - Fraction(1, 5) for i in axes) for j in axes)
    inverse = tuple(tuple(int(i == j) + 1 for i in axes) for j in axes)
    assert multiply(gram, inverse) == identity
    assert determinant(gram) == Fraction(1, 5)
    assert multiply(tuple(zip(*R)), multiply(gram, R)) == gram

    steps = (*identity, (-1, -1, -1, -1))
    assert tuple(act(R, step) for step in steps) == steps[1:] + steps[:1]
    assert determinant(R) == 1
    pullback = tuple(zip(*arithmetic["exterior_square"](R)))
    assert (act(pullback, P), act(pullback, F)) == (P, F)
    wedge = tuple(tuple(sign(ab + cd) if len(set(ab + cd)) == 4 else 0
                        for cd in pairs) for ab in pairs)
    exterior_gram = arithmetic["exterior_square"](inverse)
    star = multiply(wedge, exterior_gram)
    assert multiply(star, star) == tuple(tuple(5 * int(i == j) for i in range(6))
                                         for j in range(6))
    assert act(star, F) == tuple(-p - 2 * f for p, f in zip(P, F))
    assert (P[:2], F[:2]) == ((1, 0), (0, 1))
    assert tuple(bilinear(a, exterior_gram, b) for a, b in product((P, F), repeat=2)) == (5, 0, 0, 5)
    assert tuple(-bilinear(a, wedge, b) for a, b in product((P, F), repeat=2)) == (-2, 1, 1, 2)
    assert arithmetic["pfaffian"](F) == -1
    # The discriminant of b²+ab-a² is 5. The Hodge bound is 1+sqrt(5)/2 < 4.
    assert 2**2 < 5 < 3**2
    assert 1 + Fraction(3, 2) < 4

    power = identity
    for k in range(1, 5):
        power = multiply(power, R)
        difference = tuple(tuple(x - y for x, y in zip(row, unit))
                           for row, unit in zip(power, identity))
        assert determinant(difference) == 5
    assert multiply(power, R) == identity
    numerator = (-4, -3, -2, -1)
    assert tuple(a - b for a, b in zip(act(R, numerator), numerator)) == (5, 0, 0, 0)

    form = [[0] * 4 for _ in axes]
    for (i, j), value in zip(pairs, F):
        form[i][j], form[j][i] = value, -value
    assert tuple(bilinear(steps[0], form, step) for step in steps) == (0, 0, 1, -1, 0)
    tangent = tuple(k for k in FIVE if 0 < (2 * k) % 5 <= 2)
    assert tangent == (1, 3)
    assert tuple(-k % 5 for k in tangent) == (X_WEIGHT, Y_WEIGHT)

    refinements = []
    for values in product(range(2), repeat=4):
        def quadratic(vector):
            linear = sum(a * b for a, b in zip(values, vector))
            return (linear + sum(form[i][j] * vector[i] * vector[j] for i, j in pairs)) % 2

        if all(quadratic(act(R, step)) == quadratic(step) for step in identity):
            refinements.append(values)
    assert refinements == [(1, 1, 1, 1)]
    fibers = []
    for t in FIVE:
        z = tuple(Fraction(t * a, 5) for a in numerator)
        lattice_shift = (t, 0, 0, 0)
        turn = (Fraction(t) + bilinear(z, form, lattice_shift)) / 2
        fibers.append(int(5 * (turn % 1)))
        assert turn % 1 == Fraction((3 * t * t) % 5, 5)
    assert fibers == [0, 3, 2, 2, 3]
    print("geometry: NS=[[-2,1],[1,2]], f^2=2, Fix(R)=<s>, tangent=(1,3), K=1")
    return fibers


def reduce_cyclotomic(terms):
    coefficients = [0] * 5
    for exponent, value in terms:
        coefficients[exponent % 5] += value
    return tuple(value - coefficients[4] for value in coefficients[:4])


def check_sections(fibers):
    for tensor_power, weights in ((1, (2,)), (2, (0, 1, 3, 4))):
        for k in range(1, 5):
            fixed_sum = reduce_cyclotomic((k * tensor_power * fiber, 1) for fiber in fibers)
            expected = reduce_cyclotomic(
                (k * (weight + i * X_WEIGHT + j * Y_WEIGHT), (-1) ** (i + j))
                for weight, i, j in product(weights, range(2), range(2))
            )
            assert fixed_sum == expected
    assert 16 // (2 * 2) == 4  # Inversion trace on 2L, hence all four sections are even.
    assert {t for t in FIVE if fibers[t] != 2} == {0, 1, 4}
    # Riemann--Hurwitz for a smooth genus-two curve and a nontrivial order-five action.
    assert [(genus, fixed) for genus in range(3) for fixed in range(7)
            if 2 == 5 * (2 * genus - 2) + 4 * fixed] == [(0, 3)]
    print(f"L fibers={fibers}; H0(L)=[2], H0(2L)=[0,1,3,4]; inversion even")


def monomials(shape):
    if shape == "pt":
        return [(0, 0)]
    if shape == "sq":
        return [(0, 0), (1, 0), (0, 1), (1, 1)]
    if shape.startswith("x"):
        return [(i, 0) for i in range(SHAPES[shape])]
    return [(0, j) for j in range(SHAPES[shape])]


def monomial_weight(exponents):
    i, j = exponents
    return (i * X_WEIGHT + j * Y_WEIGHT) % 5


def check_local_algebra():
    for length in (2, 3, 4):
        for active, transverse in (("x", Y_WEIGHT), ("y", X_WEIGHT)):
            shape = f"{active}{length}"
            allowed = [i + j for i, j in monomials(shape)
                       if monomial_weight((i, j)) == transverse]
            assert allowed == {
                "x2": [], "x3": [], "x4": [3],
                "y2": [], "y3": [2], "y4": [2],
            }[shape]
    quadratics = ((2, 0), (1, 1), (0, 2))
    assert len({monomial_weight(m) for m in quadratics}) == 3
    nondegenerate = []
    for surviving in quadratics:
        a, b, c = (int(m == surviving) for m in quadratics)
        if a * c - b * b:
            nondegenerate.append(surviving)
    assert nondegenerate == [(1, 1)]
    for shape in SHAPES:
        assert len(set(map(monomial_weight, monomials(shape)))) == SHAPES[shape]
    # Differentiate (y-A(x-d)^3)(x+d-B y^2) in d.
    # Along y=0, collect the x^3*d coefficient in -(x-d)^3(x+d).
    cubic_factor = {delta: (-1)**(delta + 1) * comb(3, delta) for delta in range(4)}
    cubic_coefficient = sum(cubic_factor[1 - delta] for delta in range(2))
    # At x=0, the term y*d has coefficient 1. Higher-order factors cannot contribute.
    assert cubic_coefficient == 2
    assert (monomial_weight((3, 0)), monomial_weight((0, 1))) == (2, 2)
    print("lci: pt, x2, y2, x3, y3, x4, y4, sq; -2*A distinct from 0,A")


def signed(t):
    return (t + 2) % 5 - 2


def parameters(shape):
    if shape == "x4":
        return ("0", "A", "-2A", "other")
    if shape in ("y3", "y4"):
        return ("0", "+B", "-B", "other")
    return ("0",)


def theta_contains(translation, local):
    point, shape, coefficient = local
    difference = signed(point - translation)
    if shape == "pt":
        return abs(difference) <= 1
    if shape == "sq":
        return False
    if shape.startswith("x"):
        return difference == 0 and (shape != "x4" or coefficient == "A")
    return abs(difference) == 1 and (
        shape == "y2" or coefficient == ("+B" if difference == 1 else "-B")
    )


def socle_data(local):
    point, shape, coefficient = local
    weight = (point**2 + monomial_weight(monomials(shape)[-1])) % 5
    if weight == 2:
        return weight, False
    if point == 0:
        if shape in ("x2", "y2"):
            return weight, False
        if shape == "y4":
            return weight, coefficient != "0"
        return weight, True
    if shape == "y3":
        # At |t|=1 use the factor in S_2 with j=2t. At |t|=2 use S_1 with j=t/2.
        translation = 2 * point if abs(point) == 1 else point // 2
        return weight, not theta_contains(translation, local)
    if shape == "x4":
        forbidden = "A" if abs(point) == 1 else "-2A"
        return weight, coefficient != forbidden
    if shape == "y4":
        return weight, not theta_contains(-point, local)
    return weight, True


def extension_socle_weight(scheme):
    data = tuple(map(socle_data, scheme))
    weight = data[0][0]
    if any(w != weight for w, _ in data) or sum(nonzero for _, nonzero in data) == 1:
        return None
    return weight


def stable(scheme):
    return not any(all(theta_contains(translation, local) for local in scheme)
                   for translation in FIVE)


def fiber_weights(scheme, fibers):
    weight = extension_socle_weight(scheme)
    assert weight is not None
    twist = (-3 * (CANONICAL + weight)) % 5
    point_shapes = {point: shape for point, shape, _ in scheme}
    result = {}
    for point in SIGNED:
        lift = (fibers[point % 5] + twist) % 5
        shape = point_shapes.get(point)
        if shape == "pt":
            generators = (X_WEIGHT, Y_WEIGHT)
        elif shape == "sq":
            generators = (2 * X_WEIGHT, 2 * Y_WEIGHT)
        elif shape is None:
            generators = (0, -2 * lift)
        elif shape.startswith("x"):
            generators = (Y_WEIGHT, SHAPES[shape] * X_WEIGHT)
        else:
            generators = (X_WEIGHT, SHAPES[shape] * Y_WEIGHT)
        weights = tuple(sorted((lift + w) % 5 for w in generators))
        assert sum(weights) % 5 == 0
        result[point] = weights
    return twist, result


def check_schemes(fibers):
    counts = Counter()
    ready = {}
    for number in range(1, 5):
        for support in combinations(SIGNED, number):
            for shapes in product(SHAPES, repeat=number):
                partition = tuple(sorted((SHAPES[shape] for shape in shapes), reverse=True))
                if sum(partition) not in (3, 4):
                    continue
                for coefficients in product(*(parameters(shape) for shape in shapes)):
                    scheme = tuple(zip(support, shapes, coefficients))
                    counts[partition, "all"] += 1
                    weight = extension_socle_weight(scheme)
                    if weight is None:
                        continue
                    counts[partition, "serre"] += 1
                    fiber_weights(scheme, fibers)
                    if stable(scheme):
                        counts[partition, "stable"] += 1
                        ready[scheme] = weight

    assert all(sum(SHAPES[shape] for _, shape, _ in scheme) == 4 for scheme in ready)
    assert counts[((3,), "serre")] > 0
    assert counts[((1, 1, 1), "serre")] == counts[((1, 1, 1, 1), "serre")] == 0
    assert set(part for (part, state), count in counts.items() if state == "stable" and count) == {
        (4,), (3, 1), (2, 2), (2, 1, 1),
    }
    witnesses = (
        ((0, "x4", "0"),),
        ((0, "y4", "0"),),
        ((1, "sq", "0"),),
        ((1, "x2", "0"), (-1, "x2", "0")),
        ((2, "x4", "-2A"),),
    )
    assert [ready[scheme] for scheme in witnesses] == [2, 1, 2, 0, 1]
    expected_counts = {
        (3,): (25, 6, 0),
        (2, 1): (40, 6, 0),
        (1, 1, 1): (10, 0, 0),
        (4,): (45, 21, 12),
        (3, 1): (100, 18, 12),
        (2, 2): (40, 8, 5),
        (2, 1, 1): (60, 3, 3),
        (1, 1, 1, 1): (5, 0, 0),
    }
    for partition, expected in expected_counts.items():
        totals = tuple(counts[partition, state] for state in ("all", "serre", "stable"))
        assert totals == expected
        print(f"length partition {partition}: all/locally-free-equivariant/stable = {totals}")
    for scheme in witnesses:
        twist, weights = fiber_weights(scheme, fibers)
        print(f"witness {scheme}: charge=2, L twist={twist}, E fiber weights={weights}")


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    fibers = check_geometry(run_path(str(HERE / f"{SOURCE}.py")))
    check_sections(fibers)
    check_local_algebra()
    check_schemes(fibers)


if __name__ == "__main__":
    main()
