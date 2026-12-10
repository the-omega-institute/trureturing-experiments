"""Replay eight singlet branches and a complete separable failure effect."""

from fractions import Fraction as Q
from itertools import product
from collections import Counter
from pathlib import Path
from runpy import run_path

HERALD = run_path(str(Path(__file__).with_name("flat-product-fixed-herald-singlet.py")))
OCTONION_TABLE = HERALD["OCTONION_TABLE"]
filtered_gram = HERALD["filtered_gram"]

ZERO = (0, 0)
ONE = (1, 0)
I = (0, 1)


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def scale(q, x):
    return (q * x[0], q * x[1])


def conj(x):
    return (x[0], -x[1])


def mul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def dot(x, y):
    return (sum(a*c + b*d for (a, b), (c, d) in zip(x, y)),
            sum(a*d - b*c for (a, b), (c, d) in zip(x, y)))


def gram(columns):
    return [[dot(x, y) for y in columns] for x in columns]


def kron(a, b):
    return [[mul(a[i][k], b[j][l])
             for k, l in product(range(len(a)), range(len(b)))]
            for i, j in product(range(len(a)), range(len(b)))]


def check_fixture():
    table = OCTONION_TABLE
    labels = list(sum(table, ()))
    mult = [sum(abs(label) == k for label in labels) for k in range(1, 9)]
    assert sorted(mult, reverse=True) == [5, 4, 4, 4, 2, 2, 2, 2]
    assert sum(m*m for m in mult) == 89
    cells = list(product(range(5), repeat=2))

    def entry(i, j, k, l):
        a, b = table[i][j], table[k][l]
        return (1 if a == b else -1) if abs(a) == abs(b) else 0

    for (i, j), (k, l) in product(cells, repeat=2):
        assert entry(i, j, k, l) + entry(i, l, k, j) == 2 * ((i, j) == (k, l))
    assert all(abs(table[i][j]) <= 4 for i, j in product(range(4), repeat=2))
    assert all(table[i][4] == i + 5 for i in range(4))
    assert tuple(table[4]) == (5, -6, -7, -8, -1)
    negative_mass = sum(max(multiplicity - 2, 0) for multiplicity in mult)
    assert Q(2 * negative_mass, 25) == Q(18, 25)
    print("PASS trace 25, purity numerator 89, 625 parity entries, negativity bound 18/25")


def octonion_conjugate(x):
    return [x[0], *(scale(-1, z) for z in x[1:])]


def branch_gram(alice, bob):
    """Raw output Gram from columns with common denominator sqrt(2)."""
    matrices = []
    for columns in (alice, bob):
        rows = list(zip(*columns, strict=True))
        for part in (0, 1):
            matrices.append([tuple(entry[part] for entry in row) for row in rows])
    return [[scale(Q(1, 4), value) for value in row] for row in filtered_gram(*matrices)]


def trace(matrix):
    return sum(matrix[i][i][0] for i in range(len(matrix)))


def local_effect(columns):
    rows = [list(map(conj, row)) for row in zip(*columns)]
    return [[scale(Q(1, 2), v) for v in row] for row in gram(rows)]


def hermitian_pd(matrix):
    """Exact Schur elimination of an asserted Hermitian positive matrix."""
    a = [row[:] for row in matrix]
    n = len(a)
    for k in range(n):
        pivot, imag = a[k][k]
        assert imag == 0 and pivot > 0, (k, a[k][k])
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = add(a[i][j], scale(-1 / pivot, mul(a[i][k], a[k][j])))


def weight_four_plane(effect):
    return sum(effect[5*i+j][5*i+j][0] for i, j in product(range(4), repeat=2))


def weight_symmetric_one_fifth(effect):
    return sum((effect[5*i+4][5*i+4][0] + effect[20+i][20+i][0]
                + 2*effect[5*i+4][20+i][0]) / 2 for i in range(4))


def check_rank_two_leakage():
    cells = tuple(product(range(5), repeat=2))
    bob_signs = (1, -1, -1, -1, -1)
    rows = [
        {(i, j): bob_signs[j] * (int(OCTONION_TABLE[i][j] == k) - int(OCTONION_TABLE[i][j] == -k))
         for i, j in cells}
        for k in range(1, 9)
    ]

    def inner(left, right):
        return sum(left[cell] * right[cell] for cell in cells)

    assert all(rows[0][i, j] == (i == j) for i, j in cells)
    assert all(row[i, j] == -row[j, i] for row in rows[1:] for i, j in cells)
    assert all(not row[i, j] for row in rows[1:4] for i, j in cells if 4 in (i, j))
    assert all(not row[i, j] for row in rows[4:] for i, j in cells if (i < 4) == (j < 4))
    multiplicities = [inner(row, row) for row in rows]
    assert multiplicities == [5, 4, 4, 4, 2, 2, 2, 2]
    assert all(inner(left, right) == 0
               for i, left in enumerate(rows) for right in rows[i + 1:])

    four_plane = {(i, j): int(i == j and i < 4) for i, j in cells}
    for first, second in product(range(1, 4), repeat=2):
        assert all(sum(rows[first][i, k] * rows[second][k, j]
                       + rows[second][i, k] * rows[first][k, j] for k in range(5))
                   == -2 * int(first == second) * four_plane[i, j] for i, j in cells)
    # H + iJ has rank two by the idempotent relation and trace. Its symmetric
    # component attains the leakage bound q/4.
    leakage = {cell: four_plane[cell] - Q(4, 5) * rows[0][cell] for cell in cells}
    assert all(inner(leakage, row) == 0 for row in rows)
    assert inner(leakage, leakage) == Q(inner(four_plane, rows[0])**2, 4 * multiplicities[0])

    bell = {(0, 0): 0, (0, 1): 1, (1, 0): -1, (1, 1): 0}
    negative_vector = {cell: int(cell[0] == cell[1]) for cell in bell}
    assert all(sum(Q(bell[i, ell] * bell[k, j], 2) * negative_vector[k, ell] for k, ell in bell)
               == -Q(negative_vector[i, j], 2) for i, j in bell)
    negative_mass = [Q(multiplicity - 2, 25) for multiplicity in multiplicities[:4]]
    scalar_weight = negative_mass[0] - Q(1, 50)
    ceiling = 2 * (scalar_weight + sum(negative_mass[1:]))
    four_plane_ceiling = 2 * (scalar_weight * Q(4, 5) + sum(negative_mass[1:]))
    assert ceiling == Q(17, 25) and four_plane_ceiling == Q(16, 25)
    assert ceiling - Q(513, 800) == Q(31, 800)
    print(f"PASS exact skew rows, sharp scalar leakage, SEP ceiling {ceiling}, four-plane ceiling {four_plane_ceiling}")


def main():
    check_fixture()
    check_rank_two_leakage()
    epsilon = Q(1, 32)
    delta = 2 * epsilon**2
    x = [ONE, I, ZERO, ZERO, ZERO]
    y = [ZERO, ZERO, scale(-1, ONE), conj(I), ZERO]
    xp = list(map(conj, x))
    z = list(map(conj, y))
    z = list(map(lambda v: scale(-1, v), z))
    basis_branches = [(xp, z), (x, y)]
    eps_effect = [[ZERO] * 25 for _ in range(25)]

    def accumulate(effect, coefficient):
        for i, j in product(range(25), repeat=2):
            eps_effect[i][j] = add(eps_effect[i][j], scale(coefficient, effect[i][j]))

    raw_total = Q(0)
    for i, j in product(range(2), repeat=2):
        a, b = basis_branches[i], basis_branches[j]
        output = branch_gram(a, list(map(octonion_conjugate, b)))
        bell = (0, 1, -1, 0) if i == j else (1, 0, 0, -1)
        assert output == [[(2 * a * b, 0) for b in bell] for a in bell]
        weight = 1 - delta - (Q(1, 2) if (i, j) == (1, 1) else 0)
        assert weight > 0
        accumulate(kron(local_effect(a), local_effect(b)), weight)
        raw_total += weight * trace(output)

    for theta, sigma in product((1, -1), repeat=2):
        u = [add(v, mul((0, theta * epsilon), w)) for v, w in zip(y, z)]
        u[4] = scale(Q(sigma, 4), (1, theta))
        a = [x, u]
        output = branch_gram(a, list(map(octonion_conjugate, a)))
        raw_probability = 4 * (1 + epsilon)
        w = [0, 1, -1, 0]
        assert output == [[(raw_probability / 2 * i * j, 0) for j in w] for i in w]
        effect = kron(local_effect(a), local_effect(a))
        cost = weight_four_plane(effect)
        assert cost == (2 + epsilon**2)**2 < raw_probability
        assert cost + Q(2, 3) * weight_symmetric_one_fifth(effect) > raw_probability
        # The witness violation also has single-branch effect <= I25.
        single_residual = [[add((int(i == j), 0), scale(Q(-1, 4), effect[i][j]))
                            for j in range(25)] for i in range(25)]
        hermitian_pd(single_residual)
        accumulate(effect, Q(1, 8))
        raw_total += raw_probability / 8

    residual = [[add((int(i == j), 0), scale(-1, eps_effect[i][j]))
                 for j in range(25)] for i in range(25)]
    assert all(residual[i][j] == conj(residual[j][i]) for i, j in product(range(25), repeat=2))
    hermitian_pd(residual)

    e = [ZERO, ZERO, ZERO, ZERO, ONE]
    basis = [xp, x, y, z, e]
    pairs = list(product(range(5), repeat=2))
    product_basis = [[mul(left, right) for left, right in product(basis[i], basis[j])]
                     for i, j in pairs]
    h_count = [int(i != 4) + int(j != 4) for i, j in pairs]
    transformed = [[ZERO] * 25 for _ in range(25)]
    for a in range(25):
        for b in range(a, 25):
            left, right = product_basis[a], product_basis[b]
            source = [dot(list(map(conj, row)), right) for row in residual]
            value = dot(left, source)
            if value == ZERO:
                continue
            numerator_count = h_count[a] + h_count[b]
            assert numerator_count % 2 == 0
            coefficient = scale(Q(1, 2 ** (numerator_count//2)), value)
            transformed[a][b] = coefficient
            transformed[b][a] = conj(coefficient)

    # In the product basis (bar x, x, eta, zeta, e), specify diagonal weights
    # on the coherent pair and the two other corners of each product rectangle.
    rectangles = (
        ((2, 2), (3, 3), Q(1, 2048), (Q(3, 8192), Q(1, 1536), Q(1, 2048), Q(1, 2048))),
        ((2, 3), (3, 2), Q(-1, 2048), (Q(1, 2048), Q(1, 2048), Q(3, 8192), Q(1, 1536))),
        ((2, 3), (4, 4), Q(-1, 1024), (Q(1, 2048), Q(1, 512), Q(1, 1024), Q(1, 1024))),
        ((3, 2), (4, 4), Q(-1, 1024), (Q(1, 2048), Q(1, 512), Q(1, 1024), Q(1, 1024))),
        ((2, 4), (4, 2), Q(-1, 32), (Q(1, 32), Q(1, 32), Q(5, 4096), Q(4, 5))),
        ((3, 4), (4, 3), Q(-1, 32768), (Q(1, 32768),) * 4),
    )
    remainder = [row[:] for row in transformed]
    for (i, j), (k, l), coefficient, weights in rectangles:
        a, b, cross_a, cross_b = weights
        assert all(weight > 0 for weight in weights)
        assert a*b == cross_a*cross_b == coefficient**2
        for cell, weight in zip(((i, j), (k, l), (i, l), (k, j)), weights, strict=True):
            index = pairs.index(cell)
            remainder[index][index] = add(remainder[index][index], (-weight, 0))
        first, second = pairs.index((i, j)), pairs.index((k, l))
        for row, column in ((first, second), (second, first)):
            remainder[row][column] = add(remainder[row][column], (-coefficient, 0))
    for row, column in product(range(25), repeat=2):
        value = remainder[row][column]
        if row == column:
            assert value[0] >= 0 and value[1] == 0
        else:
            assert value == ZERO
    print("PASS six four-phase product rectangles and nonnegative diagonal separable remainder")
    transpose = [[residual[5*i+l][5*k+j] for k, l in product(range(5), repeat=2)]
                 for i, j in product(range(5), repeat=2)]
    hermitian_pd(transpose)
    print("PASS the remaining effect and its partial transpose are positive definite")
    assert raw_total / 25 == Q(513, 800) > Q(16, 25)

    # Coefficient identity in X, B, C and a after using a^2 = 4 B C.
    # Both sides have coefficients ordered as X^2, X, and the constant.
    # Use polynomial monomials (deg B, deg C, deg a).
    def polynomial_sum(*parts):
        result = Counter()
        for coefficient, monomial in parts:
            b, c, a = monomial
            while a >= 2:
                coefficient *= 4
                b, c, a = b + 1, c + 1, a - 2
            result[(b, c, a)] += coefficient
        return dict(result)

    assert polynomial_sum((1, (2, 0, 0)), (1, (0, 2, 0)), (2, (1, 1, 0)),
                          (Q(4, 3), (1, 0, 1)), (Q(4, 3), (0, 1, 1))) == polynomial_sum(
        (1, (2, 0, 0)), (1, (0, 2, 0)), (-2, (1, 1, 0)),
        (-Q(4, 3), (1, 0, 1)), (Q(4, 3), (0, 1, 1)),
        (Q(4, 9), (0, 0, 2)), (Q(5, 9), (0, 0, 2)), (Q(8, 3), (1, 0, 1)))
    assert (2, -2, -Q(4, 3)) == tuple(2 * v for v in (1, -1, -Q(2, 3)))
    assert Q(16) + Q(2, 3) * 4 == Q(56, 3)
    print(f"PASS single compressed violation raw={raw_probability} four-plane={cost}")
    print(f"PASS exact eight-branch residual is positive definite, p={raw_total / 25}")
    print("PASS rational dual coefficients, p <= 56/75 by analytic branch inequality")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    main()
