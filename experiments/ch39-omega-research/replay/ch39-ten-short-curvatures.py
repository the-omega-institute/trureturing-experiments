"""Exact certificate for the ten short curvatures and their Wilson readout."""

from fractions import Fraction as F
from itertools import combinations

SITES = tuple(range(1, 6))
PERIODS = SITES[:4]
EDGES = tuple(combinations(PERIODS, 2))
TRIPLES = tuple(combinations(SITES, 3))
READOUTS = tuple((triangle, t) for triangle in TRIPLES for t in SITES if t not in triangle)
COLUMNS = tuple((edge, t) for edge in EDGES for t in PERIODS)

# Row and column indices are zero-based. The row order is part of the certificate.
MINOR_ROWS = (1, 2, 0, 3, 6, 5, 8, 4, 7, 12, 9, 14, 11, 16, 10)
MINOR_COLUMNS = (0, 2, 3, 4, 5, 7, 9, 10, 12, 13, 15, 16, 18, 20, 21)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def matrix(rows, columns, entry):
    return tuple(tuple(entry(i, j) for j in range(columns)) for i in range(rows))


def transpose(a):
    return tuple(zip(*a))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def multiply(a, b):
    return tuple(tuple(dot(row, col) for col in transpose(b)) for row in a)


def determinant(a):
    rows = [list(map(F, row)) for row in a]
    result = F(1)
    for j in range(len(rows)):
        pivot = next((i for i in range(j, len(rows)) if rows[i][j]), None)
        if pivot is None:
            return F(0)
        if pivot != j:
            rows[j], rows[pivot] = rows[pivot], rows[j]
            result = -result
        result *= rows[j][j]
        for i in range(j + 1, len(rows)):
            ratio = rows[i][j] / rows[j][j]
            for k in range(j + 1, len(rows)):
                rows[i][k] -= ratio * rows[j][k]
    return result


def compound(a):
    return tuple(tuple(a[i-1][p-1] * a[j-1][q-1] - a[i-1][q-1] * a[j-1][p-1]
                       for p, q in EDGES) for i, j in EDGES)


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def charge(triangle, edge):
    i, j, k = triangle
    return int(edge == (i, j)) - int(edge == (i, k)) + int(edge == (j, k))


def period_coordinate(i, t):
    return -1 if t == 5 else int(i == t)


def readout():
    return tuple(tuple(charge(triangle, edge) * period_coordinate(i, t)
                       for edge, i in COLUMNS) for triangle, t in READOUTS)


def projected(angles, a=None):
    return tuple(dot(row, angles) % 1 for row in (readout() if a is None else a))


def half_turn(spin=(0, 0, 0, 0)):
    return tuple((F(t != j, 2) - spin[t-1]) % 1 for (_, j), t in COLUMNS)


def minor(a):
    return tuple(tuple(a[i][j] for j in MINOR_COLUMNS) for i in MINOR_ROWS)


def translated(x):
    return tuple(x[i-1] * int(t == j) - x[j-1] * int(t == i) for (i, j), t in COLUMNS)


def curvature_sum(gram, q):
    return sum(dot(row, moved) for row, moved in zip(q, multiply(q, compound(gram))))


def curvature_second_order(gram, generator, q):
    # Coefficients of the covector metric G0^-1 exp(-t H^T).
    linear = multiply(generator, gram)
    quadratic = multiply(generator, linear)

    def entry(i, j, p, r):
        return ((quadratic[i][p] * gram[j][r] + gram[i][p] * quadratic[j][r]) / 2
                + linear[i][p] * linear[j][r])

    coefficient = tuple(tuple(entry(i-1, j-1, p-1, r-1) - entry(i-1, j-1, r-1, p-1)
                              for p, r in EDGES) for i, j in EDGES)
    return 2 * sum(dot(row, moved) for row, moved in zip(q, multiply(q, coefficient)))


def check_shape(q):
    identity = matrix(4, 4, lambda i, j: int(i == j))
    gram = matrix(4, 4, lambda i, j: identity[i][j] + 1)
    dual = matrix(4, 4, lambda i, j: identity[i][j] - F(1, 5))
    gram_wedge = compound(gram)
    target = matrix(6, 6, lambda i, j: 5 * int(i == j))
    require(multiply(multiply(transpose(q), q), gram_wedge) == target, "exterior Gram")
    require(curvature_sum(gram, q) == 30, "reference energy")

    # Rational spanning set for all traceless self-adjoint period endomorphisms.
    generators = []
    for i in range(4):
        for j in range(i, 4):
            form = matrix(4, 4, lambda p, r: int((p, r) in ((i, j), (j, i))))
            raw = multiply(gram, form)
            generators.append(matrix(4, 4, lambda p, r: raw[p][r] - F(trace(raw), 4) * identity[p][r]))
    pairs = (matrix(4, 4, lambda i, j: left[i][j] + right[i][j])
             for left, right in combinations(generators, 2))
    for h in (*generators, *pairs):
        require(trace(h) == 0 and multiply(dual, h) == transpose(multiply(dual, h)), "shape tangent")
        require(curvature_second_order(gram, h, q) == 10 * trace(multiply(h, h)), "shape Hessian")

    pairs5 = tuple(combinations(SITES, 2))
    petersen = tuple(tuple(int(not set(e).intersection(f)) for f in pairs5) for e in pairs5)
    require(determinant(petersen) == 48, "Petersen weight determinant")


def check_angles(a):
    # For each t the four triangles in its complement form an oriented boundary.
    for t in SITES:
        square = tuple(site for site in SITES if site != t)
        boundary = [a[READOUTS.index((square[:j] + square[j+1:], t))] for j in range(4)]
        require(all(sum((-1)**j * row[i] for j, row in enumerate(boundary)) == 0
                    for i in range(24)), "tetrahedral relation")
    require(determinant(minor(a)) == 1, "unimodular rank witness")
    require(projected(half_turn(), a) == (F(1, 2),) * 20, "simultaneous half turn")
    for i in range(4):
        row = translated(tuple(int(j == i) for j in range(4)))
        require(all(dot(r, row) == 0 for r in a), "translation lies in kernel")
    generators = tuple(translated(tuple(int(i == j) for i in range(4))) for j in range(4))
    detector = tuple(COLUMNS.index(entry) for entry in (((1, 2), 2), ((1, 2), 1),
                                                        ((1, 3), 1), ((1, 4), 1)))
    require(determinant(tuple(tuple(row[j] for j in detector) for row in generators)) == -1,
            "primitive translation embedding")


def main():
    q = tuple(tuple(charge(triangle, edge) for edge in EDGES) for triangle in TRIPLES)
    require(tuple(q[TRIPLES.index((*edge, 5))] for edge in EDGES) ==
            matrix(6, 6, lambda i, j: int(i == j)), "six independent integral fluxes")
    require(all(sum(row) == 1 for row in q), "common spin response")
    check_shape(q)
    check_angles(readout())

    powers = {p: (p - 4) * (p - 12) for p in (4, 8, 12)}
    require(powers == {4: 0, 8: -16, 12: 0}, "radial elimination")
    print("flux rank 6, Q^T Q = 5 (wedge^2(I+J))^-1")
    print("shape: minimum 30, Hessian 10 tr(H^2), det(Petersen) = 48")
    print("readout 20 x 24, rank 15, unimodular minor +1, Smith (1 x 15)")
    print("20 half turns, connected kernel T^9, primitive translations T^4, quotient T^5")
    print("Einstein M^8 term: P(E8) = -16 E8")


if __name__ == "__main__":
    main()
