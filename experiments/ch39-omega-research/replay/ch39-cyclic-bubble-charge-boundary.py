#!/usr/bin/env python3
"""Exact checks for the native C5 Serre collision and its boundary characters."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE_HASHES = {
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-cyclic-five-step-orbit-serre-index.md":
        "63e211c675e583be119ee5faba98deb65df1308d8a6f6d953d2ec027710883b5",
    "ch39-cyclic-serre-family-characters-and-ckm.md":
        "4a47bd82621cadebc39eed0366cc82e3b7ce63766e333f4cd8bf872f9c5f0eee",
    "ch39-cyclic-serre-invariant-moduli-dimension.md":
        "588883e0bdafe7b2fde3baf65b2dfa9b5e4624f6fc089dd194bd662a802b5bc4",
    "ch39-cyclic-serre-phase-exception-set.md":
        "cbb8022c53f5b4b7473b87b2d6752fea58cfd3f0440b1d4b5fc324f4254e9c83",
    "ch39-metric-serre-three-charge-self-dual-bundle.py":
        "39bf55ed3dd7592749bbf38e450bf09604cb18a728d73e84c17f4b4428f225df",
    "ch39-cyclic-serre-punctual-charge-two.md":
        "69037c6b3c5491e521c963f4bc4f293dabdc9fd5d7268fd60af519104a2a8440",
    "ch39-cyclic-serre-punctual-charge-two.py":
        "509f60602ccc1271372d8ff208bb3ff601ca93de56a660f93419250180a29232",
}

# Exponent tuples are in (t, x, y) order. Values are signed integer coefficients.
T = (1, 0, 0)
X = (0, 1, 0)
Y = (0, 0, 1)
ONE = (0, 0, 0)
BASIS = (ONE, X, Y, (0, 2, 0), (0, 1, 1))
SYZYGY_COLUMNS = (((2, 0, 0), Y, X), ((0, 2, 0), T, Y))
SYZYGY_SIGNS = (1, 1, -1)
RELATIONS = (
    {(0, 0, 2): 1, (1, 1, 0): -1},
    {(0, 3, 0): 1, (2, 0, 1): -1},
    {(0, 2, 1): 1, (3, 0, 0): -1},
)


def add(*polynomials):
    result = Counter()
    for polynomial in polynomials:
        result.update(polynomial)
    return {exponents: value for exponents, value in result.items() if value}


def shift(polynomial, exponents, sign=1):
    return {tuple(a + b for a, b in zip(term, exponents)): sign * value
            for term, value in polynomial.items()}


def orbit_image(exponents):
    t, x, y = exponents
    return t + x + y, (x + 3 * y) % 5


def weight(exponents):
    return -orbit_image(exponents)[1] % 5


def reduce_monomial(exponents):
    t, x, y = exponents
    while y >= 2 or x >= 3 or (x >= 2 and y >= 1):
        if y >= 2:
            t, x, y = t + 1, x + 1, y - 2
        elif x >= 3:
            t, x, y = t + 2, x - 3, y + 1
        else:
            t, x, y = t + 3, x - 2, y - 1
    assert (0, x, y) in BASIS
    return t, x, y


def check_collision():
    assert [orbit_image(item) for item in BASIS] == [(0, 0), (1, 1), (1, 3), (2, 2), (2, 4)]
    assert all(len(set(map(orbit_image, relation))) == 1 for relation in RELATIONS)
    for left, right in product(BASIS, repeat=2):
        term = tuple(a + b for a, b in zip(left, right))
        assert orbit_image(reduce_monomial(term)) == orbit_image(term)
    socle = [term for term in BASIS
             if all(next(iter(shift({term: 1}, axis))) not in BASIS for axis in (X, Y))]
    assert socle == [(0, 2, 0), (0, 1, 1)]
    assert tuple(map(weight, BASIS)) == (0, 4, 2, 3, 1)
    print("flat basis: 1,x,y,x^2,xy; central ideal: (y^2,x^3,x^2*y); socle: x^2,xy")


def check_extension():
    first, second = SYZYGY_COLUMNS
    for column in (first, second):
        assert not add(*(shift(f, term, sign) for f, term, sign in
                         zip(RELATIONS, column, SYZYGY_SIGNS)))
    for relation, (i, j) in zip(RELATIONS, ((1, 2), (2, 0), (0, 1))):
        sign = SYZYGY_SIGNS[i] * SYZYGY_SIGNS[j]
        minor = add(shift({first[i]: -sign}, second[j]), shift({first[j]: sign}, second[i]))
        assert minor == relation
    relation_weights = tuple(weight(next(iter(relation))) for relation in RELATIONS)
    assert relation_weights == (4, 2, 0)
    assert {(2 + 1 + w) % 5 for w in (0, 1, 3, 4)} == {1, 2, 3, 4}
    syzygy_weights = []
    for column in (first, second):
        column_weights = {(weight(term) + rw) % 5 for term, rw in zip(column, relation_weights)}
        assert len(column_weights) == 1
        syzygy_weights.append(column_weights.pop())
    assert syzygy_weights == [4, 2]
    ext_weights = tuple((-2 - syzygy) % 5 for syzygy in syzygy_weights)
    invariant_terms = [[term for term in BASIS if (weight(term) + w) % 5 == 0]
                       for w in ext_weights]
    assert invariant_terms == [[(0, 1, 1)], [X]]
    # x*e1 = -y*e2 and y^2 = t*x imply xy*e1 = -t*x*e2.
    assert reduce_monomial((0, 0, 2)) == (1, 1, 0)
    assert [term for term in BASIS if weight(term) == 2] == [Y]

    # On the special fiber, send u,v,w,s into the free double dual (u,k).
    u = ({ONE: 1}, {})
    v = ({}, {(0, 2, 0): 1})
    w = ({}, {(0, 1, 1): 1})
    s = ({X: 1}, {(0, 0, 2): -1})
    for ui, vi, wi, si in zip(u, v, w, s):
        assert not add(shift(vi, Y), shift(wi, X, -1))
        assert not add(shift(ui, (0, 2, 0)), shift(wi, Y, -1), shift(si, X, -1))
    assert tuple((1 + a) % 5 for a in relation_weights) + (4,) == (0, 3, 1, 4)
    assert (3 - weight((0, 2, 0))) % 5 == (1 - weight((0, 1, 1))) % 5 == 0
    for vector, expected in zip((u, v, w, s), ({(0, 0, 2): 1}, {(0, 3, 0): 1},
                                               {(0, 2, 1): 1}, {})):
        assert add(shift(vector[0], (0, 0, 2)), shift(vector[1], X)) == expected
    double_dual_quotient = [term for term in BASIS if sum(term[1:]) < 2]
    assert tuple(map(weight, double_dual_quotient)) == (0, 4, 2)
    serre_length = len(BASIS)
    double_dual_serre_length = 2  # Basis of R/(x,y^2) is 1,y.
    smooth_charge = serre_length - 2  # f^2 = 2.
    residual_charge = double_dual_serre_length - 2
    assert (smooth_charge, residual_charge, len(double_dual_quotient)) == (3, 0, 3)
    print("invariant Ext: C{t}*(x e2); E0 = R*u + (x,y)^2*k; F -> L has ideal (x,y^2)")
    print("origin weights: F=(0,0), F/E0=(0,4,2); smooth charge=3, residual=0, defect=3")


def pair(w):
    return tuple(sorted((w % 5, -w % 5)))


def check_characters(fibers):
    generic = {j: pair(fibers[j % 5] + 1) for j in (-2, -1, 0, 1, 2)}
    flat = {j: pair((fibers[(j + 1) % 5] - fibers[1] - fibers[j % 5]) % 5) for j in generic}
    assert all(flat[j] == pair(j) for j in flat)
    assert {j for j in flat if flat[j] != generic[j]} == {0}
    compatible_lift_shifts = [r for r in range(5)
                              if all(pair(r + j) == generic[j] for j in generic if j)]
    assert compatible_lift_shifts == [0]
    print("fixed points 0,+1,-1,+2,-2:", [generic[j] for j in (0, 1, -1, 2, -2)],
          "->", [flat[j] for j in (0, 1, -1, 2, -2)])

    # Work in Z[z]/(z^5-1). The ambiguities after multiplication by D
    # are multiples of the five-dimensional regular character.
    denominator = {0: 1, 1: 1, 2: -1, 4: -1}
    for origin, quotient in [(0, (0, 4, 2)), (1, ()), (2, (2,))]:
        multiplied = Counter()
        for w in quotient:
            multiplied.update({(power + w) % 5: value for power, value in denominator.items()})
        delta = Counter(pair(origin))
        delta.subtract(generic[0])
        assert multiplied == delta
    assert {origin for origin, size in [(0, 3), (1, 0), (2, 1)] if size % 5 == 1} == {2}
    print("one unit at origin requires residual weights (2,3) and index difference chi^2")
    return generic | {0: (2, 3)}


def compare_charge_two(certificate, fibers, target):
    sizes = certificate["SHAPES"]
    matches = []
    for number in range(1, 5):
        for support in combinations(certificate["SIGNED"], number):
            for shapes in product(sizes, repeat=number):
                if sum(sizes[shape] for shape in shapes) != 4:
                    continue
                for choices in product(*(certificate["parameters"](shape) for shape in shapes)):
                    scheme = tuple(zip(support, shapes, choices))
                    if (certificate["extension_socle_weight"](scheme) is None
                            or not certificate["stable"](scheme)):
                        continue
                    twist, weights = certificate["fiber_weights"](scheme, fibers)
                    if weights == target:
                        matches.append((scheme, twist))
    assert matches == [(((0, "x4", parameter),), 1) for parameter in ("0", "-2A", "other")] + [
        (((2, "x2", "0"), (-2, "x2", "0")), 3),
    ]
    print("charge-2 fixed-weight matches:", matches)


def main():
    for name, expected in SOURCE_HASHES.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    arithmetic = run_path(str(HERE / "ch39-metric-serre-three-charge-self-dual-bundle.py"))
    certificate = run_path(str(HERE / "ch39-cyclic-serre-punctual-charge-two.py"))
    fibers = certificate["check_geometry"](arithmetic)
    certificate["check_sections"](fibers)
    check_collision()
    check_extension()
    target = check_characters(fibers)
    compare_charge_two(certificate, fibers, target)


if __name__ == "__main__":
    main()
