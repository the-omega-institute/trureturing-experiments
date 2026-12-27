"""Finite replay for correlated-table-collision.md.

A compatible table of depth L is a real symmetric positive semidefinite matrix of size n = 2^L and
trace one with A[x][y] unchanged under permutations of (x, y, x ^ y).  For a state tau of two
registers of size n the collision probability is the sum of the entries tau[ii, ii].

Exact rational arithmetic, standard library only.

Run:
    python3 experiments/quantum-geometry/klein64-path-sampling-notes/correlated-table-collision.py
"""

import sys
from fractions import Fraction as F


CHECKS = 0


def check(label, condition):
    """Count one check, print it and stop with a non-zero exit status if it fails."""
    global CHECKS
    CHECKS += 1
    if not condition:
        print("FAIL " + label)
        sys.exit(1)
    print("ok   " + label)


def compatible(A):
    n = len(A)
    return all(A[x][y] == A[y][x] == A[x][x ^ y] for x in range(n) for y in range(n))


def amplitude(n, t):
    """The n x n table C_t: zero diagonal, t where exactly one index is 0, and 1 elsewhere."""
    return [[0 if i == j else t if i == 0 or j == 0 else 1 for j in range(n)] for i in range(n)]


def mixture(n):
    """Terms (weight, C) of the unnormalised state (n-6) |C_1><C_1| + |C_2><C_2|."""
    terms = [(n - 6, amplitude(n, 1)), (1, amplitude(n, 2))]
    return terms, sum(w * sum(v * v for row in C for v in row) for w, C in terms)


def marginals(terms, total):
    n = len(terms[0][1])
    first = [[F(sum(w * sum(C[i][k] * C[j][k] for k in range(n)) for w, C in terms), total)
              for j in range(n)] for i in range(n)]
    second = [[F(sum(w * sum(C[k][i] * C[k][j] for k in range(n)) for w, C in terms), total)
               for j in range(n)] for i in range(n)]
    return first, second


# Part 1: a rational state of rank two without collisions ----------------------

terms, total = mixture(8)
first, second = marginals(terms, total)
check("depth 3: the normaliser is 210", total == 210)
check("depth 3: both marginals are compatible tables of trace one",
      compatible(first) and first == second and sum(first[i][i] for i in range(8)) == 1)
check("depth 3: their entries are 42/210 at the origin, 24/210 at (0,i) and (i,i), 21/210 elsewhere",
      all(first[i][j] == F(42 if i == j == 0 else 24 if i == 0 or j == 0 or i == j else 21, 210)
          for i in range(8) for j in range(8)))
check("depth 3: every collision amplitude vanishes", all(C[i][i] == 0 for _, C in terms for i in range(8)))
flat = [[v for row in C for v in row] for _, C in terms]
check("depth 3: the two vectors are independent, so the rank is 2",
      any(flat[0][s] * flat[1][t] != flat[0][t] * flat[1][s] for s in range(64) for t in range(64)))
# Partial transposition of the second register: entry (00, ii) becomes tau[0i, i0].
entry = F(sum(w * C[0][3] * C[3][0] for w, C in terms), total)
check("depth 3: the partial transpose has the block [[0, 1/35], [1/35, 0]] on |00>, |ii>", entry == F(1, 35))
for n in (16, 32):
    terms, total = mixture(n)
    first, second = marginals(terms, total)
    check("the same formula works for n = %d" % n, compatible(first) and compatible(second))

# Part 2: no such state at depths 1 and 2 ---------------------------------------


def moment(n):
    """The matrix S of the marginal condition tr(S A) = 1, twice its entries."""
    return [[2 if i == j == 0 else 1 if i == 0 or j == 0 else 0 for j in range(n)] for i in range(n)]


for n in (4, 8):
    S2 = moment(n)
    one = [(0, i) for i in range(1, n)] + [(i, 0) for i in range(1, n)]
    two = [(i, j) for i in range(1, n) for j in range(1, n) if i != j]

    def entry2(p, q):
        """Twice the entry of S x 1 + 1 x S."""
        return S2[p[0]][q[0]] * (p[1] == q[1]) + S2[p[1]][q[1]] * (p[0] == q[0])

    blocks = (all(entry2(p, q) == 2 * (p == q) for p in one for q in one)
              and all(entry2(p, q) == 0 for p in two for q in two))
    R = [[entry2(p, q) for q in two] for p in one]
    sums = {sum(row) for row in R} == {n - 2} and {sum(col) for col in zip(*R)} == {2}
    check("n = %d: on labels a != b the operator is [[1, R/2], [R^T/2, 0]] with row sums n-2 and "
          "column sums 2" % n, blocks and sums and {v for row in R for v in row} == {0, 1})
S2 = moment(2)
check("n = 2: the operator is the identity on |01>, |10>",
      [[S2[p[0]][q[0]] * (p[1] == q[1]) + S2[p[1]][q[1]] * (p[0] == q[0]) for q in ((0, 1), (1, 0))]
       for p in ((0, 1), (1, 0))] == [[2, 0], [0, 2]])
check("(1 + sqrt(2n-3))/2 < 2 exactly when 2n-3 < 9: true for n = 4, false for n = 8", 2 * 4 - 3 < 9 < 2 * 8 - 3)

# Part 3: rational separable states close to the PPT optimum --------------------


def seeds(x, y):
    """The 14 product rays: label j carries the second parameter, and both orders occur."""
    out = []
    for j in range(1, 8):
        u = [x[0] if i == 0 else x[1] if i == j else F(1) for i in range(8)]
        v = [y[0] if i == 0 else y[1] if i == j else F(1) for i in range(8)]
        out += [(u, v), (v, u)]
    return out


def average(pairs):
    """First marginal and collision probability of the equal mixture of normalised products."""
    A, q = [[F(0)] * 8 for _ in range(8)], F(0)
    for u, v in pairs:
        nu, nv = sum(s * s for s in u), sum(s * s for s in v)
        q += sum(u[i] ** 2 * v[i] ** 2 for i in range(8)) / (nu * nv) / len(pairs)
        for i in range(8):
            for j in range(8):
                A[i][j] += u[i] * u[j] / nu / len(pairs)
    return A, q


def three_valued(A):
    return (len({A[0][i] for i in range(1, 8)} | {A[i][0] for i in range(1, 8)}) == 1
            and len({A[i][i] for i in range(1, 8)}) == 1
            and len({A[i][j] for i in range(1, 8) for j in range(1, 8) if i != j}) == 1)


def repaired(x, y):
    """Mix in one of two rational product states so that the marginal becomes compatible."""
    A, q = average(seeds(x, y))
    f = sum(A[0])                                     # equals tr(S A)
    if f > 1:                                         # e_j x e_j with j uniform on 1, ..., 7
        B, qB = [[F(1, 7) if i == j > 0 else F(0) for j in range(8)] for i in range(8)], F(1)
    else:                                             # the ray (3, 1, ..., 1) in both registers
        ray = [F(3)] + [F(1)] * 7
        B, qB = average([(ray, ray)])
    fB = sum(B[0])
    w = (1 - f) / (fB - f) if f != 1 else F(0)
    M = [[(1 - w) * A[i][j] + w * B[i][j] for j in range(8)] for i in range(8)]
    return three_valued(A) and three_valued(B), fB, w, M, (1 - w) * q + w * qB


CENTRE = ["1.328797290908963841882499669870652391572674542", "12.992998428024536112660270431324273388193208000",
          "3.601332149078576440041111997986636615636535517", "0.137651618358231141090054595110549055395637298"]
LOW, HIGH = F("0.00957308561833103734717"), F("0.00957308561833103734718")
signs = set()
for digits in (3, 6, 12, 24):
    for shift in (0, 1):
        a, b, c, d = [F(round(F(v) * 10 ** digits) + shift * (k == 0), 10 ** digits) for k, v in enumerate(CENTRE)]
        shape, fB, w, M, q = repaired((a, b), (c, d))
        signs.add(fB)
        ok = shape and 0 <= w < F(20, 10 ** digits) and compatible(M) and sum(M[i][i] for i in range(8)) == 1
        check("%2d decimals%s: compatible rational separable state, 0 < q - q* < 10^-%d"
              % (digits, ", first one raised" if shift else "", digits - 2),
              ok and q > LOW and q - LOW < F(1, 10 ** (digits - 2)))
check("both corrections occur, with moments 0 and 30/16", signs == {F(0), F(30, 16)})

print("PASS %d checks" % CHECKS)
