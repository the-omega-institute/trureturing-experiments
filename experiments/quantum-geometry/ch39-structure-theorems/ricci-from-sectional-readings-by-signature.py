#!/usr/bin/env python3
"""Finite checks for the note ricci-from-sectional-readings-by-signature.md.

Setting.  Curv is the 20-dimensional space of algebraic curvature tensors on a
4-dimensional space with a nondegenerate form g, Ric the contraction and
W = ker Ric.  A plane span(v, w) with nonzero Gram determinant D has the
reading R(v, w, v, w) / D.  A list of planes recovers Ricci if vanishing of
all readings forces Ric(R) = 0, and r is the rank of the readings on W.  The
factor 1/D is nonzero and plays no role for ranks, so rows are not divided.
Theorem, lemma, equation and section numbers in the claims refer to the note.

Parts.
 1  Curvature tensors with four indices, the contraction, the bivector form of
    a reading, the block criteria for Ric = 0, and Theorem 1 on samples.
 2  Euclidean signature: the 18 planes of Theorem 3 and all their sublists
    with 13 to 18 planes, direct rank against the graph criterion.
 3  Lorentzian signature: the 15 planes of Theorem 4, the identities of its
    proof, and all lists obtained from its ten complementary pairs.
 4  Theorem 5: lists of 15 planes with 3, 4, 5 and 6 complementary pairs and
    with 3 to 12 timelike planes, built over a real number field of degree 8.
 5  Ingredients of the lower bound in Theorem 5 on explicit examples.
 6  Theorem 6: the 16 timelike planes and their complements.
 7  Theorem 7: signature (2,2) over Q(sqrt 149, sqrt 33).
 8  Dimension 3.

All arithmetic is exact.  Integer matrices use fraction-free elimination,
matrices over number fields use exact field arithmetic.  Floating point is
used only for the sign of a few exact real numbers of absolute value > 0.01.

Not covered: the lower bounds for arbitrary planes in Theorems 2, 4, 5, 6 and 7.
They rest on the written proofs.

Standard library only, deterministic, reads no files.
"""
import sys
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm

N_CHECKS = 0
N_FAIL = 0


def check(claim, got, expected):
    global N_CHECKS, N_FAIL
    N_CHECKS += 1
    if got == expected:
        print('ok   ' + claim)
    else:
        N_FAIL += 1
        print('FAIL %s: got %r, expected %r' % (claim, got, expected))


# ---------------------------------------------------------------------------
# exact linear algebra


def rank(rows):
    """Rank of an integer matrix by fraction-free (Bareiss) elimination."""
    m = [list(row) for row in rows if any(row)]
    r, previous, width = 0, 1, len(m[0]) if m else 0
    for c in range(width):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        top, a = m[r], m[r][c]
        for i in range(r + 1, len(m)):
            row, b = m[i], m[i][c]
            m[i] = [(a * row[j] - b * top[j]) // previous for j in range(width)]
        previous = a
        r += 1
    return r


def echelon(rows):
    """Reduced row echelon form over a field, as (nonzero rows, pivot columns)."""
    m = [list(row) for row in rows]
    r, pivots = 0, []
    for c in range(len(m[0])):
        p = next((i for i in range(r, len(m)) if m[i][c]), None)
        if p is None:
            continue
        m[r], m[p] = m[p], m[r]
        inverse = 1 / m[r][c]
        top = m[r] = [x * inverse if x else x for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                b = m[i][c]
                m[i] = [x - b * y if y else x for x, y in zip(m[i], top)]
        pivots.append(c)
        r += 1
    return m[:r], pivots


def field_rank(rows):
    return len(echelon(rows)[1])


def kernel(rows, zero, one):
    """Basis of the right kernel over the field of the entries."""
    m, pivots = echelon(rows)
    basis = []
    for free in (c for c in range(len(rows[0])) if c not in pivots):
        v = [zero] * len(rows[0])
        v[free] = one
        for row, c in zip(m, pivots):
            v[c] = zero - row[free]
        basis.append(v)
    return basis


def fractions(rows):
    return [[Fraction(x) for x in row] for row in rows]


def integer_kernel(rows):
    out = []
    for v in kernel(fractions(rows), Fraction(0), Fraction(1)):
        d = lcm(*(x.denominator for x in v))
        out.append([int(x * d) for x in v])
    return out


# ---------------------------------------------------------------------------
# number fields given by a multiplication table of a basis


class Field:
    """table[i][j] = {k: coefficient} for the product of basis elements i and j."""

    def __init__(self, table, embed):
        self.table = [[tuple(cell.items()) for cell in row] for row in table]
        self.embed = embed

    def __call__(self, *coefficients, den=1):
        return Num(self, coefficients + (0,) * (len(self.table) - len(coefficients)), den)


class Num:
    __slots__ = ('f', 'c', 'd')

    def __init__(self, f, c, d=1):
        g = gcd(d, *c)
        self.f, self.c, self.d = f, tuple(x // g for x in c), d // g

    def __add__(self, o):
        return Num(self.f, [a * o.d + b * self.d for a, b in zip(self.c, o.c)], self.d * o.d)

    def __sub__(self, o):
        return Num(self.f, [a * o.d - b * self.d for a, b in zip(self.c, o.c)], self.d * o.d)

    def __neg__(self):
        return Num(self.f, [-a for a in self.c], self.d)

    def __mul__(self, o):
        out = [0] * len(self.c)
        for a, row in zip(self.c, self.f.table):
            if a:
                for b, cell in zip(o.c, row):
                    if b:
                        for k, s in cell:
                            out[k] += a * b * s
        return Num(self.f, out, self.d * o.d)

    def __rtruediv__(self, other):
        """1 / self, by solving self * y = 1."""
        assert other == 1
        n = len(self.c)
        columns = [self * Num(self.f, [int(i == j) for i in range(n)]) for j in range(n)]
        rows, pivots = echelon([[Fraction(col.c[i], col.d) for col in columns]
                                + [Fraction(int(i == 0))] for i in range(n)])
        assert pivots == list(range(n)), 'element is not invertible'
        d = lcm(*(row[n].denominator for row in rows))
        return Num(self.f, [int(row[n] * d) for row in rows], d)

    def __eq__(self, o):
        return self.c == o.c and self.d == o.d

    def __bool__(self):
        return any(self.c)

    def sign(self):
        x = sum(a * e for a, e in zip(self.c, self.f.embed)) / self.d
        assert abs(x) > 0.01
        return 1 if x > 0 else -1


# ---------------------------------------------------------------------------
# curvature tensors and readings

PAIRS = [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]
SLOTS = [(i, j) for i in range(6) for j in range(i, 6) if (i, j) != (2, 5)]


def form_of(i, j):
    """Basis element as a symmetric 6x6 form on bivectors, with M03 + M14 + M25 = 0."""
    m = [[0] * 6 for _ in range(6)]
    m[i][j] = m[j][i] = 1
    if (i, j) in ((0, 3), (1, 4)):
        m[2][5] = m[5][2] = -1
    return m


def tensor(m, pairs):
    """Four-index tensor (dictionary of nonzero entries) of a symmetric form on bivectors."""
    t = {}
    for p, (a, b) in enumerate(pairs):
        for q, (c, d) in enumerate(pairs):
            if m[p][q]:
                t[a, b, c, d] = t[b, a, d, c] = m[p][q]
                t[b, a, c, d] = t[a, b, d, c] = -m[p][q]
    return t


FORMS = [form_of(*slot) for slot in SLOTS]
TENSORS = [tensor(m, PAIRS) for m in FORMS]


def wedge(v, w):
    return [v[a] * w[b] - v[b] * w[a] for a, b in PAIRS]


def row_from_definition(v, w):
    """R(v, w, v, w) for the 20 basis tensors, straight from the four indices."""
    return [sum(x * v[a] * w[b] * v[c] * w[d] for (a, b, c, d), x in t.items()) for t in TENSORS]


def row_from_bivector(b):
    """The same row computed as a quadratic form in the bivector, over any field."""
    last = b[2] * b[5] + b[2] * b[5]
    row = []
    for i, j in SLOTS:
        x = b[i] * b[j] if i == j else b[i] * b[j] + b[i] * b[j]
        row.append(x - last if (i, j) in ((0, 3), (1, 4)) else x)
    return row


def ricci_rows(g, tensors):
    """Rows Ric_bd = sum_a g_aa R_abad for b <= d, g diagonal with entries +-1."""
    n = len(g)
    return [[sum(g[a] * t.get((a, b, a, d), 0) for a in range(n)) for t in tensors]
            for b in range(n) for d in range(b, n)]


def dot(g, v, w):
    positive = [x * y for s, x, y in zip(g, v, w) if s == 1]
    negative = [x * y for s, x, y in zip(g, v, w) if s == -1]
    total = positive[0]
    for x in positive[1:]:
        total = total + x
    for x in negative:
        total = total - x
    return total


def gram(g, v, w):
    return dot(g, v, v) * dot(g, w, w) - dot(g, v, w) * dot(g, v, w)


def pairs_of(g, planes):
    """Index pairs of complementary planes."""
    return [(i, j) for i, j in combinations(range(len(planes)), 2)
            if not any(dot(g, v, w) for v in planes[i] for w in planes[j])]


class Signature:
    def __init__(self, g):
        self.g = g
        self.ric = ricci_rows(g, TENSORS)
        self.weyl = integer_kernel(self.ric)

    def recovers(self, rows):
        """Kernel inclusion, tested as: the Ricci rows lie in the row space."""
        return rank(rows + self.ric) == rank(rows)

    def weyl_rank(self, rows):
        return rank([[sum(a * b for a, b in zip(row, w)) for w in self.weyl] for row in rows])

    def data(self, planes):
        """(planes, timelike planes, complementary pairs, rank, r, recovery); None if a plane is null."""
        grams = [gram(self.g, *p) for p in planes]
        if not all(grams):
            return None
        rows = [row_from_definition(*p) for p in planes]
        return (len(planes), sum(x < 0 for x in grams), len(pairs_of(self.g, planes)),
                rank(rows), self.weyl_rank(rows), self.recovers(rows))


EUCLID = Signature((1, 1, 1, 1))
LORENTZ = Signature((-1, 1, 1, 1))
NEUTRAL = Signature((1, 1, -1, -1))
CYCLIC = [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
SIGNS = [(1, 1), (1, -1), (-1, 1), (-1, -1)]


def plane_of(b):
    """Two spanning vectors of the plane of a decomposable bivector b."""
    m = [[b[0] - b[0]] * 4 for _ in range(4)]
    for (i, j), x in zip(PAIRS, b):
        m[i][j], m[j][i] = x, -x
    k = next(k for k, x in enumerate(b) if x)
    v, w = ([row[c] for row in m] for c in PAIRS[k])
    assert wedge(v, w) == [b[k] * x for x in b], 'bivector is not decomposable'
    return tuple(v), tuple(w)


def dual(b):
    """Bivector (-q, p) of the orthogonal complement in signature (-,+,+,+)."""
    return tuple(-x for x in b[3:]) + tuple(b[:3])


STATE = 20240711


def rnd(n):
    """Small deterministic generator."""
    global STATE
    STATE = (1103515245 * STATE + 12345) % 2 ** 31
    return STATE // 65536 % n


# ---------------------------------------------------------------------------


def part1():
    index = list(product(range(4), repeat=4))
    symmetric = all(
        t.get((a, b, c, d), 0) == -t.get((b, a, c, d), 0) == -t.get((a, b, d, c), 0)
        == t.get((c, d, a, b), 0)
        and t.get((a, b, c, d), 0) + t.get((a, c, d, b), 0) + t.get((a, d, b, c), 0) == 0
        for t in TENSORS for a, b, c, d in index)
    check('the 20 basis tensors have the curvature symmetries, satisfy the first Bianchi '
          'identity and are independent',
          (symmetric, rank([[t.get(q, 0) for q in index] for t in TENSORS])), (True, 20))
    check('Ric has rank 10 and a 10-dimensional kernel in signatures (4,0), (1,3), (2,2)',
          [(rank(s.ric), len(s.weyl)) for s in (EUCLID, LORENTZ, NEUTRAL)], [(10, 10)] * 3)
    sample = [[[rnd(9) - 4 for _ in range(4)] for _ in range(2)] for _ in range(60)]
    check('R(v,w,v,w) is a quadratic form of the bivector v^w, 60 sampled pairs',
          all(row_from_definition(v, w) == row_from_bivector(wedge(v, w)) for v, w in sample), True)
    euclid, lorentz = [], []
    for m in FORMS:
        u, b, v = [[[m[i + s][j + t] for j in range(3)] for i in range(3)]
                   for s, t in ((0, 0), (0, 3), (3, 3))]
        tr_u, tr_v, tr_b = (sum(x[i][i] for i in range(3)) for x in (u, v, b))
        cells = list(product(range(3), repeat=2))
        euclid.append([u[i][j] - v[i][j] - b[i][j] + b[j][i] for i, j in cells]
                      + [tr_u + tr_v + 2 * tr_b, tr_u + tr_v - 2 * tr_b])
        lorentz.append([u[i][j] + v[i][j] for i, j in cells]
                       + [b[i][j] - b[j][i] for i, j in cells] + [tr_u])
    euclid, lorentz = ([list(row) for row in zip(*m)] for m in (euclid, lorentz))
    check('signature (4,0): Ric = 0 is equivalent to Z = 0, tr A = tr C = 0 (Section 4)',
          (rank(euclid), rank(euclid + EUCLID.ric)), (10, 10))
    check('signature (1,3): Ric = 0 is equivalent to U + V = 0, B = B^T, tr U = 0 (equation (5))',
          (rank(lorentz), rank(lorentz + LORENTZ.ric)), (10, 10))
    agree, outcomes = True, set()
    small = [[[rnd(5) - 2 for _ in range(4)] for _ in range(2)] for _ in range(60)]
    for s, pool in ((EUCLID, grid_planes()), (LORENTZ, sum(lorentz_pairs(), [])), (NEUTRAL, small)):
        for _ in range(60):
            rows = [row_from_definition(*pool[rnd(len(pool))]) for _ in range(13 + rnd(8))]
            recovers = s.recovers(rows)
            agree &= recovers == (rank(rows) == 10 + s.weyl_rank(rows))
            outcomes.add(recovers)
    check('Theorem 1 on 180 sampled lists in three signatures: recovery holds exactly when the '
          'rank is 10 + r, and both outcomes occur', (agree, outcomes), (True, {True, False}))


# ---------------------------------------------------------------------------
# Euclidean signature


def grid_planes():
    """Planes of u_a + s v_b, ordered by a, b, s = +1, -1, with sqrt(2) u_a = e0^ea + eb^ec."""
    planes = []
    for a, b, s in product(range(3), range(3), (1, -1)):
        bivector = [0] * 6
        for k, x in ((a, 1), (a + 3, 1), (b, s), (b + 3, -s)):
            bivector[k] += x
        planes.append(plane_of(bivector))
    return planes


def line_of(plane):
    """Bivector up to scale, as a canonical integer vector."""
    b = wedge(*plane)
    d = gcd(*b)
    b = tuple(x // d for x in b)
    return max(b, tuple(-x for x in b))


def connected(cells, doubled):
    """All nine cells present and the doubled cells a connected spanning subgraph of K_{3,3}."""
    part = list(range(6))
    for a, b in doubled:
        x, y = part[a], part[3 + b]
        part = [x if z == y else z for z in part]
    return len(cells) == 9 and len(set(part)) == 1


def part2():
    planes = grid_planes()
    cells = [(a, b) for a, b in product(range(3), repeat=2) for _ in range(2)]
    unit = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    printed = [(unit[i], unit[j]) for i, j in combinations(range(4), 2)]
    for a, b, c in CYCLIC:
        for s, t in SIGNS:
            printed.append((tuple(x + s * y for x, y in zip(unit[0], unit[c])),
                            tuple(x + t * y for x, y in zip(unit[a], unit[b]))))
    lines = {line_of(p) for p in planes}
    check('the 18 planes of the bivectors u_a +- v_b are distinct and are the six coordinate '
          'planes and the twelve planes of Theorem 3',
          (len(planes), len(lines), lines == {line_of(p) for p in printed}), (18, 18, True))
    check('the two planes of a cell are orthogonal complements, no other two of the 18 are',
          pairs_of(EUCLID.g, planes), [(2 * i, 2 * i + 1) for i in range(9)])
    check('all 18 planes: rank 14, r = 4, Ricci recovered', EUCLID.data(planes)[3:], (14, 4, True))
    rows = [row_from_definition(*p) for p in planes]
    pivots = echelon(fractions(rows))[1]                 # coordinates on the 14-dimensional row space
    short, ric = ([[row[c] for c in pivots] for row in m] for m in (rows, EUCLID.ric))
    every = set(cells)
    trees = sum(connected(every, edges) for edges in combinations(sorted(every), 5))
    check('K_{3,3} has 81 spanning trees, which gives 81 * 2^4 = 1296 lists', (trees, trees * 16),
          (81, 1296))
    expected = {13: 0, 14: 1296, 15: 624, 16: 144, 17: 18, 18: 1}
    for size in range(13, 19):
        agree, found, lists = True, 0, 0
        for selection in combinations(range(18), size):
            chosen = [short[i] for i in selection]
            k = rank(chosen)
            direct = k == 14 or rank(chosen + ric) == k
            met = {cells[i] for i in selection}
            doubled = [cells[i] for i in selection if i % 2 and i - 1 in selection]
            agree &= direct == connected(met, doubled)
            found += direct
            lists += 1
        check('all %d sublists of %d of the 18 planes: direct test and graph criterion agree, %d '
              'recover' % (lists, size, expected[size]), (agree, found), (True, expected[size]))


# ---------------------------------------------------------------------------
# Lorentzian signature, ten complementary pairs


def lorentz_points():
    """O_st and B_k^s as bivectors (p, q)."""
    points = [(1, s, t, 0, 0, 0) for s, t in SIGNS]
    for a, b, _ in CYCLIC:
        for s in (1, -1):
            v = [0] * 6
            v[a - 1], v[b - 1], v[a + 2], v[b + 2] = 2, 2 * s, 1, -s
            points.append(tuple(v))
    return points


def lorentz_pairs():
    return [plane_of(b) for b in lorentz_points()], [plane_of(dual(b)) for b in lorentz_points()]


PRINTED15 = [((1, 0, 0, 0), (0, 1, s, t)) for s, t in SIGNS] + [
    ((2, 0, 0, -1), (0, 1, 1, 0)), ((2, 0, 0, 1), (0, 1, -1, 0)),
    ((2, -1, 0, 0), (0, 0, 1, 1)), ((2, 1, 0, 0), (0, 0, 1, -1)),
    ((2, 0, -1, 0), (0, 1, 0, 1)), ((2, 0, 1, 0), (0, -1, 0, 1)),
    ((0, 1, -1, 0), (0, 1, 0, -1)), ((0, 1, -1, 0), (0, 1, 0, 1)), ((0, 1, 1, 0), (0, 1, 0, -1)),
    ((1, 0, 0, -2), (0, 1, -1, 0)), ((1, -2, 0, 0), (0, 0, 1, -1))]


def part3():
    timelike, spacelike = lorentz_pairs()
    check('the ten planes O_st, B_k^s are timelike, their complements spacelike; together rank 15, '
          'r = 5, Ricci recovered', (LORENTZ.data(timelike)[1], LORENTZ.data(timelike + spacelike)),
          (10, (20, 10, 10, 15, 5, True)))
    check('the printed list of Theorem 4 consists of these ten planes and the complements of O_++, '
          'O_+-, O_-+, B_1^+, B_2^+', [line_of(p) for p in PRINTED15],
          [line_of(p) for p in timelike + [spacelike[i] for i in (0, 1, 2, 4, 6)]])
    check('the printed list: 15 non-null planes, 10 timelike, 5 complementary pairs, rank 15, r = 5, '
          'Ricci recovered', LORENTZ.data(PRINTED15), (15, 10, 5, 15, 5, True))
    rows = [row_from_definition(*p) for p in PRINTED15]
    certificate = True
    for target in LORENTZ.ric:
        system = fractions([[row[j] for row in rows] + [target[j]] for j in range(20)])
        solution, pivots = echelon(system)
        c = [row[15] for row in solution]
        certificate &= pivots == list(range(15)) and target == [
            sum(c[i] * rows[i][j] for i in range(15)) for j in range(20)]
    check('a rational 10 x 15 matrix turns the 15 readings into the ten Ricci components',
          certificate, True)
    check('without any one of the 15 planes Ricci is not recovered',
          [LORENTZ.recovers(rows[:i] + rows[i + 1:]) for i in range(15)], [False] * 15)

    def outer(v, sign):
        """z z^T (sign 1) or z z^* (sign -1) as 9 entries, each a pair (real, imaginary)."""
        return [part for i in range(3) for j in range(3) for part in (
            v[i] * v[j] - sign * v[i + 3] * v[j + 3], sign * v[i] * v[j + 3] + v[i + 3] * v[j])]
    symmetric, hermitian = ([outer(v, s) for v in lorentz_points()] for s in (1, -1))

    def total(m, coefficients):
        return [sum(c * row[k] for c, row in zip(coefficients, m)) for k in range(18)]
    identity = [part for i in range(3) for j in range(3) for part in (int(i == j), 0)]
    first, second = [1] * 4 + [0] * 6, [0] * 4 + [1] * 6
    relations = [total(symmetric, first) == [4 * x for x in identity],
                 total(symmetric, second) == [12 * x for x in identity],
                 total(hermitian, first) == [4 * x for x in identity],
                 total(hermitian, second) == [20 * x for x in identity]]
    for k, sigma in enumerate((lambda s, t: s, lambda s, t: s * t, lambda s, t: t)):
        difference = [0] * 10
        difference[4 + 2 * k], difference[5 + 2 * k] = 2, -2
        relations.append(total(symmetric, difference)
                         == total(symmetric, [5 * sigma(s, t) for s, t in SIGNS] + [0] * 6))
    check('the seven matrix identities behind equation (6)', relations, [True] * 7)
    check('the ten z z^* span the 9-dimensional space of Hermitian matrices, the ten z z^T a real '
          '6-dimensional space that contains I',
          (rank(hermitian), rank(symmetric), rank(symmetric + [identity])), (9, 6, 6))
    time_rows, space_rows = ([row_from_definition(*p) for p in m] for m in (timelike, spacelike))
    check('of the 252 ways to add five complements to the ten timelike planes 162 recover Ricci',
          sum(LORENTZ.recovers(time_rows + [space_rows[i] for i in chosen])
              for chosen in combinations(range(10), 5)), 162)
    check('of the 1024 lists with one plane from each of the ten pairs none recovers Ricci',
          sum(LORENTZ.recovers([pair[s] for pair, s in zip(zip(time_rows, space_rows), choice)])
              for choice in product((0, 1), repeat=10)), 0)


# ---------------------------------------------------------------------------
# Lists with few complementary pairs, for a = b = 1 in Section 10.  They live over
# K = Q(r, c) with r = 2^(1/4), c = 2 cos(pi/8), r^4 = 2, c^2 = 2 + r^2; basis r^i c^j.


def make_k():
    table = [[{} for _ in range(8)] for _ in range(8)]
    for j1, i1, j2, i2 in product(range(2), range(4), range(2), range(4)):
        terms = [(i1 + i2, 1, j1 + j2)]
        if j1 + j2 == 2:
            terms = [(i1 + i2, 2, 0), (i1 + i2 + 2, 1, 0)]
        for i, x, j in terms:
            cell, k = table[4 * j1 + i1][4 * j2 + i2], 4 * j + i % 4
            cell[k] = cell.get(k, 0) + x * 2 ** (i // 4)
    return Field(table, [2 ** (i / 4) * (2 + 2 ** 0.5) ** (j / 2)
                         for j in range(2) for i in range(4)])


K = make_k()
SIX = [(1, 0, 0), (0, 1, 0), (1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]
OMEGA = [(1, 0, 1), (4, -3, 5), (3, -4, 5), (0, 1, 1), (4, 3, 5), (3, 4, 5)]


def cmul(x, y):
    """Product of complex numbers given as pairs (real part, imaginary part)."""
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def few_pairs_points():
    """The bivectors (p, q) with p + iq a positive multiple of G w / sqrt(S(w)).

    G = [[1,1,0],[0,zeta,0],[0,0,zeta]] with zeta^2 = i - 1 satisfies G^T G = S.  Twelve points:
    the six w of SIX and u_z = (1, i, z) with z = omega^2.  Returns also whether p.q = 0 and
    |p|^2 - |q|^2 is the positive number |S(w)|, and the signs of Im(gamma conj z).
    """
    one, zero, half, c = K(1), K(0), K(1, den=2), K(0, 0, 0, 0, 1)
    root2 = K(0, 0, 1)
    s = (root2 - one) * c                                             # 2 sin(pi/8)
    turn = {0: (one, zero), 1: (c * half, s * half), 2: (root2 * half, root2 * half),
            3: (s * half, c * half)}                                  # exp(i pi k / 8)
    zeta = cmul((K(0, 1), zero), turn[3])
    cases = [((1, 0, 0), turn[0], one), ((0, 1, 0), turn[2], one)]
    cases += [(w, turn[1] if w[1] == 1 else turn[3], root2 + root2) for w in SIX[2:]]
    cases = [([(K(x), zero) for x in w], phase, size) for w, phase, size in cases]
    side = []
    for a, b, n in OMEGA:
        omega = (K(a, den=n), K(b, den=n))
        z = cmul(omega, omega)
        im = z[0] - z[1]                                              # Im((1 + i) conj z)
        side.append(im.sign())
        phase = cmul(omega, turn[2] if side[-1] > 0 else (turn[2][0], -turn[2][1]))
        cases.append(([(one, zero), (zero, one), z], phase, im + im if side[-1] > 0 else -(im + im)))
    points, normal = [], []
    for w, (re, im), size in cases:                                   # S(w) = size * phase^2
        gw = [(w[0][0] + w[1][0], w[0][1] + w[1][1]), cmul(zeta, w[1]), cmul(zeta, w[2])]
        x = [cmul((re, -im), t) for t in gw]
        p, q = tuple(t[0] for t in x), tuple(t[1] for t in x)
        normal.append(not dot((1, 1, 1), p, q) and size.sign() > 0
                      and dot((1, 1, 1), p, p) - dot((1, 1, 1), q, q) == size)
        points.append(p + q)
    return points, normal, side


def part4():
    points, normal, side = few_pairs_points()
    check('the twelve points x = G w / sqrt(S(w)) for a = b = 1: p.q = 0 and |p|^2 - |q|^2 = |S(w)|, '
          'three circle points on each side', (normal, side), ([True] * 12, [1] * 3 + [-1] * 3))
    planes = [plane_of(b) for b in points] + [plane_of(dual(b)) for b in points]
    check('their planes are timelike, the planes of (-q,p) spacelike and complementary to them, '
          'and there are no other complementary pairs',
          ([gram(LORENTZ.g, *p).sign() for p in planes], pairs_of(LORENTZ.g, planes)),
          ([-1] * 12 + [1] * 12, [(i, i + 12) for i in range(12)]))
    rows = [row_from_bivector(wedge(*p)) for p in planes]
    pivots = echelon(rows)[1]
    with_ricci = field_rank(rows + [[K(x) for x in row] for row in LORENTZ.ric])
    check('all 24 planes: rank 15, and the ten Ricci rows lie in the row space, so r = 5',
          (len(pivots), with_ricci), (15, 15))
    short = [[row[c] for c in pivots] for row in rows]

    def data(selection):
        """(planes, timelike planes, complementary pairs, recovery) for indices into the 24 planes.
        A sublist of rank 15 has the row space of all 24 planes and recovers.  A sublist of rank
        at most 14 does not, since a recovering list has rank 10 + r >= 15 (Theorems 1 and 4)."""
        return (len(selection), sum(i < 12 for i in selection),
                sum(i + 12 in selection for i in selection),
                field_rank([short[i] for i in selection]) == 15)
    base = list(range(12))
    check('Section 10: the 12 timelike planes and the complements at (1,0,0), (0,1,0), (1,1,1) are 15 '
          'planes with 3 complementary pairs and recover Ricci', data(base + [12, 13, 14]),
          (15, 12, 3, True))
    outcome = {t: (data(base + [i + 12 for i in t])[3], rank([SIX[i] for i in t]) == 3)
               for t in combinations(range(6), 3)}
    check('three complements at points w complete the 12 timelike planes exactly when the three w '
          'are not collinear, 16 of 20 choices',
          (all(x == y for x, y in outcome.values()), sum(x for x, _ in outcome.values())), (True, 16))
    circle = list(range(6, 12)) + list(range(18, 24))
    check('with any 0, 1, 2 complements at points w (1, 6, 15 choices) the rank is 12, 13, 14, even '
          'with all twelve planes at the circle points',
          [{field_rank([short[i] for i in list(range(6)) + circle + [j + 12 for j in t]])
            for t in combinations(range(6), k)} for k in range(3)], [{12}, {13}, {14}])
    for t in (4, 5, 6):
        check('a recovering list of 15 planes with exactly %d complementary pairs' % t,
              data(list(range(15 - t)) + list(range(12, 12 + t))), (15, 15 - t, t, True))
    found = []
    for k in range(10):                      # replace k planes by their complements
        couples = max(0, k - 2) // 2         # circle points in couples, one from each side
        selection = [0, 1, 2, 12, 13, 14] + [3 + i + 12 * (i < k - 2 * couples) for i in range(3)]
        selection += [j + i + 12 * (i < couples) for j in (6, 9) for i in range(3)]
        found.append(data(selection))
    check('recovering lists of 15 planes with 3 complementary pairs and 12, 11, ..., 3 timelike '
          'planes', found, [(15, 12 - k, 3, True) for k in range(10)])


# ---------------------------------------------------------------------------
# Ingredients of the lower bound

QI = Field([[{0: 1}, {1: 1}], [{1: 1}, {0: -1}]], None)
UPPER = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]


def monomials(variables, degree):
    return [tuple(choice.count(i) for i in range(variables))
            for choice in combinations_with_replacement(range(variables), degree)]


def power(x, exponents, one):
    for t, k in zip(x, exponents):
        for _ in range(k):
            one = one * t
    return one


def outer3(v, w):
    return [[x * y for y in w] for x in v]


def phi(m):
    """The linear map of Section 10 on symmetric 3x3 matrices over Q(i)."""
    i = QI(0, 1)
    a, d, f, b, h, c = (m[p][q] for p, q in UPPER)
    return [[a - c + i * d, i * c, i * h], [i * c, c - b + i * d, i * f], [i * h, i * f, i * d]]


def minors_dimension(matrix):
    """dim J for M(x) = phi(x x^T), phi an integer 6x6 matrix.  The minors are quartic forms, and a
    quartic form vanishing at the 15 points of the triangle i + j + k = 4 is zero."""
    values = []
    for x in monomials(3, 4):
        square = [x[i] * x[j] for i, j in UPPER]
        a, d, f, b, h, c = (sum(s * t for s, t in zip(row, square)) for row in matrix)
        values.append([b * c - h * h, d * c - f * h, d * h - b * f, a * c - f * f, a * h - d * f,
                       a * b - d * d])
    return rank(values)


def part5():
    q, i_ = QI, QI(0, 1)

    def bar(x):
        return Num(QI, (x.c[0], -x.c[1]), x.d)

    def scaled(m, x):
        return [[x * y for y in row] for row in m]

    def add_up(terms):
        total = q(0)
        for t in terms:
            total = total + t
        return total
    results = []
    for a, b in ((1, 1), (2, -3), (-5, 7)):
        gamma = q(a, b)
        s = [[q(a), q(b), q(0)], [q(b), q(0, b), q(0)], [q(0), q(0), -bar(gamma)]]
        vectors = [([q(x) for x in w],) * 2 for w in SIX]
        for x, y, n in ((3, 4, 5), (-5, 12, 13), (0, -1, 1), (-15, -8, 17)):
            z = q(x, y, den=n)
            vectors.append(([q(1), i_, z], [q(1), -i_, bar(z)]))
        for w, wbar in vectors:
            k = 1 / add_up(w[i] * s[i][j] * w[j] for i in range(3) for j in range(3))
            results.append(phi(scaled(outer3(w, w), k)) == scaled(outer3(wbar, wbar), bar(k)))
        d = 1 / (s[0][0] * s[1][1] - s[0][1] * s[0][1])
        inverse = [[s[1][1] * d, -s[0][1] * d, q(0)], [-s[0][1] * d, s[0][0] * d, q(0)],
                   [q(0), q(0), 1 / s[2][2]]]
        results.append(phi(inverse) == [[bar(x) for x in row] for row in inverse])
    check('the map phi of Section 10 for (a,b) = (1,1), (2,-3), (-5,7): the identities at the six w, '
          'at four circle points and for the inverse of S', results, [True] * 33)

    # Section 9.7 for this phi: n = (1, i, 0), n' = (1, -i, 0), A = I
    n1, n2 = [q(1), i_, q(0)], [q(1), -i_, q(0)]
    apply = lambda m, v: [add_up(x * y for x, y in zip(row, v)) for row in m]
    basis = [[[q(int((p, r) in ((i, j), (j, i)))) for r in range(3)] for p in range(3)]
             for i, j in UPPER]
    check('Section 9.7 for this phi: phi(S) n\' = A(S n) with A = I, on a basis of all S',
          [apply(phi(m), n2) == apply(m, n1) for m in basis], [True] * 6)

    def cubic_values(w):
        m, square = phi(outer3(w, w)), outer3(w, w)
        a, b = add_up(x * y for x, y in zip(n2, w)), add_up(x * y for x, y in zip(n1, w))
        return [a * m[i][j] - b * square[i][j] for i, j in UPPER]
    grid = [[q(x) for x in w] for w in monomials(3, 3)]
    seven = [[q(x) for x in w] for w in SIX + [(0, 0, 1)]]
    conditions = [[power(x, e, q(1)) for e in monomials(3, 3)] for x in seven]
    check('the entries of a(w) M(w) - n(w) w w^T span the 3-dimensional space of all cubic forms '
          'through the six w and (0,0,1): the bound 7 of Lemma 6 for m = 3 is attained',
          (field_rank([cubic_values(w) for w in grid]), any(any(cubic_values(w)) for w in seven),
           10 - field_rank(conditions)), (3, False, 3))

    # Section 9.5 for the list of Theorem 4: quadrics x^T A x + y^T C y with (A, C) in L^perp
    rows, points = [], [[q(v[k], v[k + 3]) for k in range(3)] for v in lorentz_points()]
    for z in points:
        for_x, for_y = outer3(z, z), outer3([bar(x) for x in z], [bar(x) for x in z])
        rows.append([for_x[i][j] for i, j in UPPER] + [for_y[i][j] for i, j in UPPER])
    check('Section 9.5 for the list of Theorem 4: the ten matrices P_i span all symmetric matrices, and '
          'no three of the ten points [x_i] are on a line',
          (field_rank([row[:6] for row in rows]), {field_rank(t) for t in combinations(points, 3)}),
          (6, {3}))
    unit = [tuple(int(i == j) for j in range(6)) for i in range(6)]
    names = [tuple(x + y for x, y in zip(unit[i + s], unit[j + s])) for s in (0, 3) for i, j in UPPER]
    quadrics = kernel(rows, q(0), q(1))
    ranks = []
    for degree in (3, 4):
        place = {e: k for k, e in enumerate(monomials(6, degree))}
        matrix = []
        for quadric in quadrics:
            for shift in monomials(6, degree - 2):
                row = [q(0)] * len(place)
                for e, x in zip(names, quadric):
                    row[place[tuple(i + j for i, j in zip(e, shift))]] = x
                matrix.append(row)
        ranks.append((len(place), field_rank(matrix)))
    check('Section 9.5 for the list of Theorem 4: the six quadrics have no relation with linear '
          'coefficients (rank 36 in degree 3) and codimension 20 = 2 * 10 in degree 4',
          (len(quadrics), ranks), (6, [(56, 36), (126, 106)]))

    identity = [[int(i == j) for j in range(6)] for i in range(6)]
    rescaled = [[3 if i == j == 0 else x for j, x in enumerate(row)]
                for i, row in enumerate(identity)]
    check('span J of the minors of M: dimension 0 for the identity map, 3 for one rescaled diagonal '
          'entry (bound of Lemma 5 attained)',
          (minors_dimension(identity), minors_dimension(rescaled)), (0, 3))
    seen, count = set(), 0
    while count < 300:
        matrix = [row[:] for row in identity]
        for _ in range(1 + rnd(4)):
            matrix[rnd(6)][rnd(6)] += rnd(5) - 2
        if rank(matrix) == 6:
            seen.add(minors_dimension(matrix))
            count += 1
    check('span J for 300 sampled invertible maps never has dimension 1 or 2', seen & {1, 2}, set())


# ---------------------------------------------------------------------------
# only timelike or only spacelike planes

SIXTEEN = [(2, 9, 14, 8, 6, -5), (2, 9, -14, 8, 6, 5), (2, -9, 14, 8, -6, -5), (2, -9, -14, 8, -6, 5),
           (32, 81, 154, 128, 54, -55), (-48, -6, 15, 12, 9, 42), (-48, -6, -15, 12, 9, -42),
           (-48, 6, 15, 12, -9, 42), (-48, 6, -15, 12, -9, -42), (-312, -66, 105, 78, 99, 294),
           (24, -4, 0, 3, 18, 0), (24, 4, 0, 3, -18, 0), (24, 0, 6, -3, 0, 12), (24, 0, -6, -3, 0, -12),
           (0, 9, 6, 0, -2, 3), (0, 9, -6, 0, -2, -3)]


def part6():
    planes = [plane_of(b) for b in SIXTEEN]
    check('Theorem 6: the 16 planes of the Lean theorem are timelike without complementary '
          'pair, have rank 16 and r = 6 and recover Ricci', LORENTZ.data(planes),
          (16, 16, 0, 16, 6, True))
    check('their 16 complements are spacelike, have rank 16 and r = 6 and recover Ricci',
          LORENTZ.data([plane_of(dual(b)) for b in SIXTEEN]), (16, 0, 0, 16, 6, True))
    rows = [row_from_definition(*p) for p in planes]
    check('none of the 16 sublists of 15 of these timelike planes recovers Ricci',
          [LORENTZ.recovers(rows[:i] + rows[i + 1:]) for i in range(16)], [False] * 16)


# ---------------------------------------------------------------------------
# signature (2,2) over R = Q(r, s) with r^2 = 149, s^2 = 33, basis 1, r, s, rs


def part7():
    m, n = 149, 33
    field = Field([[{0: 1}, {1: 1}, {2: 1}, {3: 1}], [{1: 1}, {0: m}, {3: 1}, {2: m}],
                   [{2: 1}, {3: 1}, {0: n}, {1: n}], [{3: 1}, {2: m}, {1: n}, {0: m * n}]],
                  [1, m ** 0.5, n ** 0.5, (m * n) ** 0.5])
    k, r, s_ = field, field(0, 1), field(0, 0, 1)
    points = [((k(5), k(s), k(0)), (k(7), k(5 * s), k(0))) for s in (1, -1)]
    points += [((k(7), k(0), k(5 * s)), (k(5), k(0), k(s))) for s in (1, -1)]
    points += [((k(0), k(5), k(s) * s_), (k(0), s_, k(5 * s))) for s in (1, -1)]
    points += [((r, k(s), k(7 * t)), (r, k(7 * s), k(t))) for s, t in SIGNS]
    eta = (-1, 1, 1)
    check('signature (2,2): the ten pairs (x,y) of Theorem 7 have <x,x> = <y,y> = -24, -24, 58, -99',
          [(dot(eta, x, x), dot(eta, y, y)) for x, y in points],
          [(k(c), k(c)) for c in [-24] * 4 + [58] * 2 + [-99] * 4])
    planes = []
    for sign in (1, -1):
        for x, y in points:                  # E1 = 12 +- 34, E2 = 13 +- 24, E3 = 14 -+ 23
            y = y if sign == 1 else tuple(-t for t in y)
            u, v = [a + b for a, b in zip(x, y)], [a - b for a, b in zip(x, y)]
            planes.append(plane_of([u[0], u[1], u[2], v[0], -v[1], -v[2]]))
    check('they give 20 planes, 16 definite and 4 indefinite, with exactly the ten complementary '
          'pairs (x,y), (x,-y)', (sorted(gram(NEUTRAL.g, *p).sign() for p in planes),
                                  pairs_of(NEUTRAL.g, planes)),
          ([-1] * 4 + [1] * 16, [(i, i + 10) for i in range(10)]))
    rows = [row_from_bivector(wedge(*p)) for p in planes]
    ric = [[k(x) for x in row] for row in NEUTRAL.ric]
    fifteen = [rows[i] for i in list(range(10)) + [10, 11, 12, 14, 16]]
    check('the 20 readings and the 15 readings of Theorem 7 have rank 15 and determine Ricci, so '
          'r = 5', [field_rank(x) for x in (rows, rows + ric, fifteen, fifteen + ric)], [15] * 4)


# ---------------------------------------------------------------------------
# dimension 3


def part8():
    slots = [(i, j) for i in range(3) for j in range(i, 3)]
    tensors = [tensor([[int((p, q) in ((i, j), (j, i))) for q in range(3)] for p in range(3)],
                      [(0, 1), (0, 2), (1, 2)]) for i, j in slots]
    negative = [(1, 0, 0), (0, 1, 0), (1, 1, 0), (2, 0, 1), (2, 0, -1), (0, 2, 1)]
    positive = [(0, 0, 1), (1, 0, 2), (-1, 0, 2), (0, 1, 2), (0, -1, 2), (1, 1, 2)]
    result = []
    for g, bivectors in (((1, 1, 1), negative), ((-1, 1, 1), negative), ((-1, 1, 1), positive)):
        definite = {g[0] * g[1] * x * x + g[0] * g[2] * y * y + g[1] * g[2] * z * z > 0
                    for x, y, z in bivectors}
        rows = [[b[i] * b[j] * (1 if i == j else 2) for i, j in slots] for b in bivectors]
        result.append((rank(ricci_rows(g, tensors)), len(rows), rank(rows), definite))
    check('dimension 3: Ric is injective, and six planes in signature (3,0), six timelike planes and '
          'six spacelike planes in signature (1,2) determine the curvature', result,
          [(6, 6, 6, {True}), (6, 6, 6, {False}), (6, 6, 6, {True})])


def main():
    for part in (part1, part2, part3, part4, part5, part6, part7, part8):
        part()
    print('%d checks, %d failures' % (N_CHECKS, N_FAIL))
    sys.exit(1 if N_FAIL else 0)


if __name__ == '__main__':
    main()
