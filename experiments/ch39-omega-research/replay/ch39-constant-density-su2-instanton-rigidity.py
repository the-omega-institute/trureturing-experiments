#!/usr/bin/env python3
"""Replay the finite algebra in the constant-density SU(2) obstruction."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ALGEBRA = "ch39-three-family-cartan-native-metric-discriminant.py"
EYM = "ch39-self-dual-torus-warp-einstein-obstruction.py"
SOURCES = {
    ALGEBRA: "83fceac1a38e8923f7fd7c97cde721563de9e9f84ea9343e7fd54f6e4be77247",
    EYM: "ff98774ba2c48c4562cca581d6f189808d2535e325d3cfb42bcd7ed5ee37dfa0",
    "ch39-three-chiral-vectorlike-resonance-extension.md":
        "bba3e362f5f45a8d83ab198795a224f6fadb0bd898b4f45d4b4ad252609b2016",
    "ch39-three-chiral-vectorlike-resonance-extension.py":
        "60cb7e49eda6fc883d9b0fb294f555aea71cedb11ef3a4b2caf0fba0434b34d7",
    "ch39-native-nonabelian-instanton-three-modes.md":
        "4fc117aa8156f521cc03b3fdb782bf1bbfa5f02b196ecb3bc101f5c21fed5c31",
    "ch39-metric-serre-three-charge-self-dual-bundle.md":
        "552f06b98e9ddfa5636babc5315d8105abaa27aa98a7355c3c8eb5ade46139a1",
}
SD_BASIS = ((1, 0, 0, 0, 0, 1), (0, 1, 0, 0, -1, 0), (0, 0, 1, 1, 0, 0))
CYCLIC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))


def check_curvature_contraction(algebra):
    wedge, apply = algebra["WEDGE"], algebra["apply"]
    for a, b in product(range(3), repeat=2):
        assert apply(wedge, SD_BASIS[a]) == SD_BASIS[a]
        assert sum(x * y for x, y in zip(SD_BASIS[a], SD_BASIS[b])) == 2 * (a == b)

    # Compare coefficients of each formal oriented bracket [X_b, X_c].
    matrices = tuple(map(algebra["skew"], SD_BASIS))
    for a, b, c in CYCLIC:
        for i, j in product(range(4), repeat=2):
            coefficient = 2 * sum(
                matrices[b][k][i] * matrices[c][k][j]
                - matrices[c][k][i] * matrices[b][k][j]
                for k in range(4)
            )
            assert coefficient == 4 * matrices[a][i][j]
    print("SD orientation and Gram: e1234, 2I. All 48 bracket coefficients: rough Laplacian = 4 grad q.")


def check_cubic_derivatives(algebra):
    determinant = algebra["determinant"]
    multiply = algebra["multiply"]
    rows = range(3)
    # Real quaternion matrices realize T_i=-i sigma_i on the underlying R^4.
    generators = tuple(
        algebra["skew"](tuple(-value for value in form)) for form in SD_BASIS
    )
    for a, b in product(rows, repeat=2):
        ab = multiply(generators[a], generators[b])
        assert -sum(ab[i][i] for i in range(4)) == 4 * (a == b)
    for a, b, c in CYCLIC:
        ab = multiply(generators[a], generators[b])
        ba = multiply(generators[b], generators[a])
        assert all(ab[i][j] - ba[i][j] == 2 * generators[c][i][j]
                   for i, j in product(range(4), repeat=2))

    directions = tuple(
        tuple(tuple(int((i, j) == coordinate) for j in rows) for i in rows)
        for coordinate in product(rows, repeat=2)
    )
    pair_sums = tuple(
        tuple(tuple(a + b for a, b in zip(r, s)) for r, s in zip(left, right))
        for left, right in combinations(directions, 2)
    )
    polarization = directions + pair_sums

    def cross(left, right):
        return tuple(left[b] * right[c] - left[c] * right[b] for _, b, c in CYCLIC)

    def trace_pairing(left, right):
        return 2 * sum(a * b for a, b in zip(left, right))

    # In T_i=-i sigma_i coordinates, q=-4 det and the bracket is twice the cross product.
    for x in polarization:
        gradient = tuple(tuple(-2 * value for value in cross(x[b], x[c])) for _, b, c in CYCLIC)
        for y in polarization:
            linear = 0
            quadratic = 0
            for order in permutations(rows):
                parity = algebra["parity"](order)
                for a, b, c in CYCLIC:
                    linear += parity * y[a][order[a]] * x[b][order[b]] * x[c][order[c]]
                    quadratic += parity * x[a][order[a]] * y[b][order[b]] * y[c][order[c]]
            assert -4 * linear == sum(trace_pairing(g, v) for g, v in zip(gradient, y))
            assert -8 * quadratic == -8 * sum(
                determinant((x[a], y[b], y[c])) for a, b, c in CYCLIC
            )

    # The Euler identity is cubic and separable in its three rows.
    unit_vectors = tuple(tuple(int(i == j) for j in rows) for i in rows)
    for x in product(unit_vectors, repeat=3):
        gradient = tuple(tuple(-2 * value for value in cross(x[b], x[c])) for _, b, c in CYCLIC)
        assert sum(trace_pairing(g, v) for g, v in zip(gradient, x)) == -12 * determinant(x)
    print("Cubic q=-4 det. Polarization checks gradient, Hessian and the Euler factor 3.")


def check_integral_classes(algebra):
    identity = algebra["IDENTITY"]
    metric = tuple(tuple(value - Fraction(1, 5) for value in row) for row in identity)
    assert algebra["determinant"](metric) == Fraction(1, 5)
    numerator = algebra["rational_star"](metric)
    assert all(value.denominator == 1 for row in numerator for value in row)
    assert algebra["multiply"](numerator, numerator) == tuple(
        tuple(5 * int(i == j) for j in range(6)) for i in range(6)
    )
    assert not algebra["is_rational_square"](5)

    # Formal Chern roots are coefficients of x. Check the x^2 coefficients.
    roots = (1, -1)
    adjoint_roots = (0, roots[0] - roots[1], roots[1] - roots[0])
    c2 = roots[0] * roots[1]
    adjoint_c2 = sum(a * b for a, b in combinations(adjoint_roots, 2))
    assert -adjoint_c2 == -4 * c2

    # The wedge pairing has an even diagonal quadratic form on the whole integer lattice.
    wedge = algebra["WEDGE"]
    assert all(wedge[i][i] == 0 for i in range(6))
    assert algebra["transpose"](wedge) == wedge
    for m in (1, 2, 3, 5):
        comparison = ((m, 0, 0, 0), (0, m, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))
        flux = (m, 0, 0, 0, 0, 1)
        assert algebra["determinant"](comparison) == m**2
        star = algebra["rational_star"](comparison)
        assert tuple(m * a for a in algebra["apply"](star, flux)) == flux
        assert 2 * algebra["index"](flux) == 2 * m

    # Serre polarization f has complex-oriented square +2, so ch2_phys=5-2.
    serre_polarization = (1, 0, 0, 0, 0, -1)
    serre_charge = 5 + 2 * algebra["index"](serre_polarization)
    assert serre_charge == 3
    print("p1(ad E)=-4 c2(E). G0 Hodge numerator squares to 5I over integers.")
    print("Split charge is even. Rectangular witnesses checked at k=2,4,6,10. Serre charge is 3.")


def main():
    for name, digest in SOURCES.items():
        if sha256((HERE / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Replay source differs from recorded bytes: {name}")
    algebra = run_path(str(HERE / ALGEBRA))
    eym = run_path(str(HERE / EYM))
    check_curvature_contraction(algebra)
    check_cubic_derivatives(algebra)
    check_integral_classes(algebra)
    eym["check_self_dual_algebra"](algebra)
    eym["check_einstein"](algebra)


if __name__ == "__main__":
    main()
