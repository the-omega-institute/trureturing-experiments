"""Finite replay for comparisons-that-identify-a-gate.md.

A quaternion x0 + x1 i + x2 j + x3 k is the tuple (x0, x1, x2, x3).  U_x is the rotation v -> x v x^(-1)
of the space of pure quaternions.  A gate I/4 - (3/4) L_a R_b with unit pure a, b is stored as the
matrix Z = a b^T, its reading at x is 1/4 + (3/4) <Z, U_x>.  A comparison (x, y) asks whether the
readings at x and y have the same absolute value.  Every comparison splits into two linear equations,
reading(x) = reading(y), sign "+", or reading(x) = -reading(y), sign "-".  A choice of signs is a branch.

  Part 1   readings, change of the reference
  Part 2   five comparisons: Theorem 2(c) for two explicit sets
  Part 3   four comparisons: Theorem 2(d), all equations, identities and matrices of Section 6
  Part 4   Theorem 3 in small cases
  Part 5   the gates p I - q L_a R_b with p = 0 or |p| >= |q|, and the 288 words

All numbers are integers or fractions.  Part 2 also uses ranks modulo the prime 2^31 - 1.  Such a rank
is at most the rank over the rational numbers, and it is used only as a lower bound for that rank.
Standard library only, no input, nothing random.

Run:
    python3 experiments/quantum-geometry/ch38-structure-theorems/comparisons-that-identify-a-gate.py
"""

import itertools
import sys
from fractions import Fraction as Fr
from math import comb, gcd

FAILURES = 0
CHECKS = 0
P = 2 ** 31 - 1


def check(label, got, expected):
    global FAILURES, CHECKS
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


# ---------------------------------------------------------------------------
# Quaternions, rotations, readings
# ---------------------------------------------------------------------------

ONE, QI, QJ, QK = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)


def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def conj(p):
    return (p[0], -p[1], -p[2], -p[3])


def norm2(p):
    return sum(v * v for v in p)


def primitive(v):
    """the integer vector without common factor on the ray of v, first nonzero entry kept in sign"""
    v = [Fr(c) for c in v]
    den = 1
    for c in v:
        den = den * c.denominator // gcd(den, c.denominator)
    v = [int(c * den) for c in v]
    g = gcd(*v)
    return tuple(c // g for c in v)


def rotation(x):
    """the 3x3 matrix of v -> x v x^(-1), as a list of nine fractions, row by row"""
    n = norm2(x)
    columns = [qmul(qmul(x, e), conj(x))[1:] for e in (QI, QJ, QK)]
    return [Fr(columns[j][i], n) for i in range(3) for j in range(3)]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def outer(a, b):
    return [Fr(p) * q for p in a for q in b]


def reading(z, x, p=Fr(1, 4), q=Fr(3, 4)):
    """reading of p I - q L_a R_b at x, for z = a b^T"""
    return p + q * dot(z, rotation(x))


NN = [Fr(1, 3)] * 9                      # n n^T with n = (i+j+k)/sqrt 3: the gate x -> u x u^(-1)
KK = [Fr(int(t == 8)) for t in range(9)]  # k k^T: the gate x -> k x k

# ---------------------------------------------------------------------------
# Linear algebra over the rational numbers and modulo P
# ---------------------------------------------------------------------------


def rref(rows, one=Fr(1)):
    m = [[one * v for v in r] for r in rows]
    piv, r = [], 0
    for c in range(len(m[0])):
        k = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if k is None:
            continue
        m[r], m[k] = m[k], m[r]
        m[r] = [v / m[r][c] for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[r])]
        piv.append(c)
        r += 1
        if r == len(m):
            break
    return m[:r], piv


def rank(rows):
    return len(rref(rows)[1])


def same_span(a, b):
    return rank(a) == rank(b) == rank(a + b)


def minors(m):
    """leading principal minors, as products of the Gauss pivots; stops at a zero minor"""
    m = [[Fr(v) for v in r] for r in m]
    out, d = [], Fr(1)
    for k in range(len(m)):
        d *= m[k][k]
        out.append(d)
        if m[k][k] == 0:
            break
        for i in range(k + 1, len(m)):
            f = m[i][k] / m[k][k]
            m[i] = [a - f * b for a, b in zip(m[i], m[k])]
    return out


def positive_definite(m):
    v = minors(m)
    return len(v) == len(m) and all(c > 0 for c in v)


def kernel_mod(rows, n):
    """rank r and a matrix K, n rows, n - r columns, with column space the kernel modulo P"""
    m = []
    for r in rows:
        den = 1
        for v in r:
            v = Fr(v)
            den = den * v.denominator // gcd(den, v.denominator)
        m.append([int(Fr(v) * den) % P for v in r])
    piv, r = [], 0
    for c in range(n):
        k = next((i for i in range(r, len(m)) if m[i][c]), None)
        if k is None:
            continue
        m[r], m[k] = m[k], m[r]
        inv = pow(m[r][c], P - 2, P)
        m[r] = [v * inv % P for v in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                f = m[i][c]
                m[i] = [(a - f * b) % P for a, b in zip(m[i], m[r])]
        piv.append(c)
        r += 1
        if r == len(m):
            break
    free = [c for c in range(n) if c not in piv]
    K = [[0] * len(free) for _ in range(n)]
    for j, c in enumerate(free):
        K[c][j] = 1
        for i, q in enumerate(piv):
            K[q][j] = -m[i][c] % P
    return r, K


def quotient_dimension(quadrics, n, d):
    """dimension of the degree d part of F_P[u_1..u_n] modulo the ideal of the quadrics, which are
    dictionaries (i, j) -> coefficient with i <= j"""
    index = {m: t for t, m in enumerate(itertools.combinations_with_replacement(range(n), d))}
    basis = {}
    for q in quadrics:
        for m in itertools.combinations_with_replacement(range(n), d - 2):
            row = [0] * len(index)
            for (i, j), c in q.items():
                t = index[tuple(sorted(m + (i, j)))]
                row[t] = (row[t] + c) % P
            for c in range(len(row)):
                if row[c]:
                    if c in basis:
                        f = row[c]
                        row = [(a - f * b) % P for a, b in zip(row, basis[c])]
                    else:
                        inv = pow(row[c], P - 2, P)
                        basis[c] = [v * inv % P for v in row]
                        break
            if len(basis) == len(index):
                return 0
    return len(index) - len(basis)


MINORS = [(3 * i + j, 3 * k + l, 3 * i + l, 3 * k + j)
          for i, k in ((0, 1), (0, 2), (1, 2)) for j, l in ((0, 1), (0, 2), (1, 2))]


def branch_dimension(rows, with_norm, d):
    """rank of the linear forms and the degree d quotient dimension of the ideal generated by them, the
    nine 2x2 minors of Z and, if with_norm, |Z|^2 - s^2.  Coordinates: nine entries of Z, then s."""
    n = 10 if with_norm else 9
    r, K = kernel_mod([row[:n] for row in rows], n)
    m = n - r

    def product(a, b, c, into):
        for i in range(m):
            for j in range(m):
                key = (min(i, j), max(i, j))
                into[key] = (into.get(key, 0) + c * K[a][i] * K[b][j]) % P

    quadrics = []
    for a, b, c, e in MINORS:
        q = {}
        product(a, b, 1, q)
        product(c, e, -1, q)
        quadrics.append(q)
    if with_norm:
        q = {}
        for t in range(9):
            product(t, t, 1, q)
        product(9, 9, -1, q)
        quadrics.append(q)
    return r, quotient_dimension(quadrics, m, d)


def branch_rows(pairs, signs, p, q):
    """linear forms in (Z, s) for reading(x) = sign * reading(y), reading = p s + q <Z, U_x>"""
    out = []
    for (x, y), e in zip(pairs, signs):
        u, v = rotation(x), rotation(y)
        out.append([q * (a - e * b) for a, b in zip(u, v)] + [p * (1 - e)])
    return out


def signs_at(z, pairs, p, q):
    """the signs e with reading(x) = e * reading(y) at the reference; None if a reading is 0 or the
    comparison fails"""
    out = []
    for x, y in pairs:
        a, b = reading(z, x, p, q), reading(z, y, p, q)
        if a == 0 or abs(a) != abs(b):
            return None
        out.append(1 if a == b else -1)
    return tuple(out)


def tangent(a, b):
    """tangent vectors of the orbit at a b^T, for integer vectors a, b"""
    def perp(v):
        w = [c for c in ((0, v[2], -v[1]), (-v[2], 0, v[0]), (v[1], -v[0], 0)) if any(c)]
        return w[:2]
    return [outer(c, b) for c in perp(a)] + [outer(a, c) for c in perp(b)]


def differential_rank(pairs, signs, a, b, q):
    rows = branch_rows(pairs, signs, Fr(0), q)
    return rank([[dot(r[:9], t) for t in tangent(a, b)] for r in rows])


# ---------------------------------------------------------------------------
# Part 1.  Readings and change of the reference
# ---------------------------------------------------------------------------

samples = [x for x in itertools.product((-2, 0, 1, 3), repeat=4) if any(x)]
u = (1, 1, 1, 1)
check("<x, u x u^(-1)>/<x, x> = 1/4 + (3/4)<n n^T, U_x> for u = (1+i+j+k)/2 and 255 integer vectors x",
      all(Fr(dot(x, qmul(qmul(u, x), conj(u))), 4 * norm2(x)) == reading(NN, x) for x in samples), True)
a, b = (Fr(3, 5), Fr(4, 5), Fr(0)), (Fr(2, 7), Fr(-3, 7), Fr(6, 7))
z = outer(a, b)
check("<x, (I/4 - (3/4) L_a R_b) x>/<x, x> = 1/4 + (3/4)<a b^T, U_x> for a = (3,4,0)/5, b = (2,-3,6)/7 and the same x",
      all(Fr(1, 4) - Fr(3, 4) * dot(x, qmul(qmul((0,) + a, x), (0,) + b)) / norm2(x) == reading(z, x)
          for x in samples), True)
w = (0, 1, -1, 0)
check("-U_w exchanges the first two coordinates for w = i-j", [-v for v in rotation(w)], [0, 1, 0, 1, 0, 0, 0, 0, 1])
bb = (b[1], b[0], b[2])
check("the reading of a b^T at x(i-j) is 1/4 - (3/4) a.U_x b' with b' = (b2, b1, b3)",
      all(reading(z, qmul(x, w)) == Fr(1, 4) - Fr(3, 4) * dot(outer(a, bb), rotation(x)) for x in samples), True)

# ---------------------------------------------------------------------------
# Part 2.  Five comparisons
# ---------------------------------------------------------------------------


def verify_set(name, pairs, a, b, p, q, degree):
    """all branches of a set of pairs at the reference proportional to a b^T"""
    n = Fr(1, dot(a, a)) if a == b else None
    z = [n * v for v in outer(a, b)]
    s0 = signs_at(z, pairs, p, q)
    check(name + ": the reference satisfies all pairs, every reading is nonzero", s0 is not None, True)
    empty, one = 0, None
    for s in itertools.product((1, -1), repeat=len(pairs)):
        if s == s0:
            one = branch_dimension(branch_rows(pairs, s, p, q), p != 0, 3)
        else:
            r, h = branch_dimension(branch_rows(pairs, s, p, q), p != 0, degree)
            empty += h == 0
    check(name + ": %d of the %d branches have no solution, not even a complex one (degree %d)"
          % (2 ** len(pairs) - 1, 2 ** len(pairs), degree), empty, 2 ** len(pairs) - 1)
    check(name + ": the branch of the reference has independent equations and one projective solution (degree 3)",
          one, (len(pairs), 1))
    check(name + ": the differential at the reference has rank 4",
          s0 and differential_rank(pairs, s0, a, b, q), 4)


n1, k1 = (1, 1, 1), (0, 0, 1)
STAR = [((0, 1, 1, 0), w), ((1, 2, 0, 1), w), ((2, 1, -1, 0), w), ((2, -1, 1, 0), w), ((1, 1, 0, 0), w)]
check("at the reference the reading is -1/2 at i-j and 1/2 at i+j, 1+2i+k, 2+i-j, 2-i+j, 1+i",
      [reading(NN, x) for x in [w] + [x for x, y in STAR]],
      [Fr(-1, 2)] + [Fr(1, 2)] * 5)
verify_set("five vectors against i-j", STAR, n1, n1, Fr(1, 4), Fr(3, 4), 4)

PARAMETERS = [("-4/11", "0", "-1/2", "-1/5"), ("-1", "0", "4", "1/12"), ("-5/4", "-7/10", "-7/12", "1/6"),
              ("2/9", "4/5", "5/12", "4/3"), ("4/3", "3/10", "9/4", "1/3")]


def turn(t, x, y):
    c, d = (1 - 3 * t * t) / (1 + 3 * t * t), 2 * t / (1 + 3 * t * t)
    return c * x - 3 * d * y, d * x + c * y


def ray(t1, t2, v):
    """coordinates in the basis 1, i+j+k, i-j, i+j-2k"""
    (e0, e1), (e2, e3) = turn(Fr(t1), v[0], v[1]), turn(Fr(t2), v[2], v[3])
    return primitive((e0, e1 + e2 + e3, e1 - e2 + e3, e1 - 2 * e3))


BOOK = [(ray(t[0], t[1], (Fr(0), Fr(1), Fr(-1, 2), Fr(1, 2))),
         ray(t[2], t[3], (Fr(0), Fr(-1, 3), Fr(3, 2), Fr(-1, 6)))) for t in PARAMETERS]
check("the five pairs of Section 38.12.6 as integer vectors, from the printed parameters", BOOK,
      [((264, 73, 242, -96), (-4, 2, -12, 9)), ((3, -1, 1, -3), (24, 283, -164, 22)),
       ((2280, 839, -2430, -1772), (-728, 2203, -1386, -804)), ((-2628, -801, 2206, 3632), (760, -243, 2020, -2214)),
       ((-3048, -3931, 876, -1898), (216, 1522, -32, -809))])
check("the five pairs of Section 38.12.6 have the readings 2/5 and -2/5",
      [(reading(NN, x), reading(NN, y)) for x, y in BOOK], [(Fr(2, 5), Fr(-2, 5))] * 5)
verify_set("the five pairs of Section 38.12.6", BOOK, n1, n1, Fr(1, 4), Fr(3, 4), 4)

# ---------------------------------------------------------------------------
# Part 3.  Four comparisons
# ---------------------------------------------------------------------------

FOUR0 = [((5, 1, 0, 0), (1, -5, 0, 0)), ((5, 0, 1, 0), (1, 0, -5, 0)), ((5, 0, 0, 1), (1, 0, 0, -5)),
         ((2, -1, -1, -1), (5, -1, -1, -1))]
FOUR = [((-1, 5, -5, -1), (5, 1, -1, 5)), ((1, 5, -5, -1), (-5, 1, -1, 5)), ((0, 3, -2, 0), (0, 2, 3, 0)),
        ((0, 1, -3, 2), (0, 2, -3, 1))]


def same_ray(x, y):
    return rank([x, y]) == 1


check("the four pairs of Theorem 2(d) are the pairs (5+e, 1-5e), e = i, j, k, and (2-i-j-k, 5-i-j-k), multiplied by i-j",
      all(same_ray(qmul(x0, w), x) and same_ray(qmul(y0, w), y) for (x0, y0), (x, y) in zip(FOUR0, FOUR)), True)
check("their readings at the reference",
      [(reading(NN, x), reading(NN, y)) for x, y in FOUR],
      [(Fr(-6, 13), Fr(6, 13))] * 3 + [(Fr(-1, 2), Fr(-1, 2))])

# From here on: reading 1/4 - (3/4) a.U_x b, pairs FOUR0, reference a = b = n.
# Linear forms on the 10 coordinates (Z_11, Z_12, ..., Z_33, s).


def form(*terms):
    v = [Fr(0)] * 10
    for i, j, c in terms:
        v[3 * (i % 3) + j % 3] += Fr(c)
    return v


def add(*terms):
    """linear combination of linear forms: pairs (coefficient, form)"""
    return [sum((Fr(c) * f[t] for c, f in terms), Fr(0)) for t in range(len(terms[0][1]))]


d = [form((i, i, 1)) for i in range(3)]
g = [form((k + 1, k + 2, Fr(1, 2)), (k + 2, k + 1, Fr(1, 2))) for k in range(3)]
n = [form((k + 1, k + 2, 1), (k + 2, k + 1, -1)) for k in range(3)]
s1 = [Fr(0)] * 9 + [Fr(1)]
c_ = add(*[(1, v) for v in d])
G_ = add(*[(1, v) for v in g])
N_ = add(*[(1, v) for v in n])


def product(f1, f2, c=1):
    """symmetric matrix of the quadratic form c f1 f2"""
    c = Fr(c) / 2
    return [[c * (f1[i] * f2[j] + f1[j] * f2[i]) for j in range(len(f1))] for i in range(len(f1))]


def madd(*terms):
    m = len(terms[0][1])
    return [[sum(Fr(c) * f[i][j] for c, f in terms) for j in range(m)] for i in range(m)]


def relation_I(k):
    i, j = (k + 1) % 3, (k + 2) % 3
    return madd((1, product(d[i], d[j])), (-1, product(g[k], g[k])), (Fr(1, 4), product(n[k], n[k])))


def relation_II(k):
    i, j = (k + 1) % 3, (k + 2) % 3
    return madd((1, product(g[i], g[j])), (-1, product(d[k], g[k])), (Fr(1, 4), product(n[i], n[j])))


def relation_III(k):
    i, j = (k + 1) % 3, (k + 2) % 3
    return madd((1, product(d[k], n[k])), (1, product(g[j], n[i])), (1, product(g[i], n[j])))


R1, R2, R3 = [[f(k) for k in range(3)] for f in (relation_I, relation_II, relation_III)]
RN = madd((1, product(c_, c_)), *[(1, product(v, v)) for v in n], (-1, product(s1, s1)))


def on_rank_one(q):
    """the polynomial q(a b^T, s) as a dictionary of monomials"""
    out = {}
    for t in range(10):
        for r in range(10):
            if q[t][r]:
                if t == 9 and r == 9:
                    key = "s^2"
                else:
                    key = (tuple(sorted((t // 3, r // 3))), tuple(sorted((t % 3, r % 3))))
                out[key] = out.get(key, 0) + q[t][r]
    return {key: v for key, v in out.items() if v}


check("I_k, II_k, III_k vanish identically on matrices a b^T", [on_rank_one(q) for q in R1 + R2 + R3], [{}] * 9)
check("IV is |a|^2 |b|^2 - s^2 on matrices a b^T", on_rank_one(RN),
      dict([(((i, i), (j, j)), 1) for i in range(3) for j in range(3)] + [("s^2", -1)]))

rows_plus = branch_rows(FOUR0, (1,) * 4, Fr(1, 4), Fr(-3, 4))
rows_minus = branch_rows(FOUR0, (-1,) * 4, Fr(1, 4), Fr(-3, 4))
kappa = Fr(12, 5)
A = [add((1, n[i]), (-kappa, c_), (kappa, d[i])) for i in range(3)] + [add((2, c_), (-2, G_), (-1, N_))]
B = [add((3, d[i]), (-1, s1)) for i in range(3)] + [add((54, c_), (30, G_), (39, N_), (-28, s1))]
check("reading(x) = reading(y) for the four pairs is A_1, A_2, A_3, A_4",
      [same_span([r], [f]) for r, f in zip(rows_plus, A)], [True] * 4)
check("reading(x) = -reading(y) for the four pairs is B_1, B_2, B_3, B_4",
      [same_span([r], [f]) for r, f in zip(rows_minus, B)], [True] * 4)


def shift(f):
    """the form after the cyclic permutation 1 -> 2 -> 3 -> 1 of the coordinates of a and of b"""
    v = [Fr(0)] * 10
    v[9] = f[9]
    for i in range(3):
        for j in range(3):
            v[3 * ((i + 1) % 3) + (j + 1) % 3] = f[3 * i + j]
    return v


check("the cyclic permutation of the coordinates takes A_1, A_2, A_3 and B_1, B_2, B_3 to one another and fixes A_4, B_4",
      [shift(f) for f in A + B], [A[1], A[2], A[0], A[3], B[1], B[2], B[0], B[3]])

# (i) three B's
points = []
for e in itertools.product((1, -1), repeat=3):
    v = [Fr(p * q, 3) for p in e for q in e] + [Fr(1)]
    points.append((dot(A[3], v) == 0, dot(B[3], v) == 0, len(set(e)) == 1))
check("three B's: among the 8 vectors a = b = (+-1,+-1,+-1)/sqrt 3 only a = +-n satisfies A_4, and none satisfies B_4",
      all(p == r and not q for p, q, r in points), True)
# (ii) two B's
check("two B's: |a'|^2 |b'|^2 = (2/3)^2 + (12/5 * 2/3)^2 = 676/225 > 1",
      (Fr(2, 3) ** 2 + (kappa * Fr(2, 3)) ** 2, Fr(676, 225) > 1), (Fr(676, 225), True))


def entries(dd, gg, nn, one):
    """the ten coordinates of Z in terms of d, g, n, given as linear forms in new parameters"""
    out = [None] * 9 + [one]
    for i in range(3):
        out[4 * i] = dd[i]
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        out[3 * i + j] = add((1, gg[k]), (Fr(1, 2), nn[k]))
        out[3 * j + i] = add((1, gg[k]), (Fr(-1, 2), nn[k]))
    return out


def pull_back(q, z):
    """matrix of the quadratic form q in the new parameters"""
    m = len(z[0])
    qz = [[sum(q[i][t] * z[t][c] for t in range(10)) for c in range(m)] for i in range(10)]
    return [[sum(z[i][r] * qz[i][c] for i in range(10)) for c in range(m)] for r in range(m)]


def parametrizes(z, equations):
    """the map given by z is injective, and its image is the whole solution space of the equations"""
    m = len(z[0])
    solves = all(sum(f[t] * z[t][c] for t in range(10)) == 0 for f in equations for c in range(m))
    return solves and rank(z) == m and rank(equations) == 10 - m


def unit(k, m=6):
    return [Fr(int(t == k)) for t in range(m)]


def block(m1, m2):
    k = len(m1)
    size = k + len(m2)
    return [[Fr(m1[i][j]) if i < k and j < k else Fr(m2[i - k][j - k]) if i >= k and j >= k else Fr(0)
             for j in range(size)] for i in range(size)]


# (iii) no B among the first three; parameters 1, c, d'_1, d'_2, g'_1, g'_2
one, cc, p1, p2, q1, q2 = [unit(k) for k in range(6)]
dp = [p1, p2, add((-1, p1), (-1, p2))]
gp = [q1, q2, add((-1, q1), (-1, q2))]
T = madd(*[(1, product(v, v)) for v in dp])
W = madd(*[(1, product(v, x)) for v, x in zip(dp, gp)])
R = madd(*[(1, product(v, v)) for v in gp])


def case_iii(fourth, G0, G1, l1, l2, l3, ln, poly):
    dd = [add((Fr(1, 3), cc), (1, v)) for v in dp]
    gg = [add((G0 / 3, one), (G1 / 3, cc), (1, v)) for v in gp]
    nn = [add((kappa, cc), (-kappa, v)) for v in dd]
    z = entries(dd, gg, nn, one)
    q = pull_back(madd((l1, madd(*[(1, r) for r in R1])), (l2, madd(*[(1, r) for r in R2])),
                       (l3, madd(*[(1, r) for r in R3])), (ln, RN)), z)
    c2, c1, c0, t, x, r = poly
    printed = madd((c2, product(cc, cc)), (c1, product(cc, one)), (c0, product(one, one)), (t, T), (x, W), (r, R))
    return parametrizes(z, A[:3] + [fourth]), q == printed


polyA = (Fr(28, 25), 0, 0, Fr(229, 50), Fr(-19, 5), Fr(3, 2))
polyB = (Fr(8543, 1875), Fr(742, 375), Fr(283, 675), Fr(133, 50), Fr(-21, 5), Fr(5, 2))
check("no B, A_4: the parameters describe all solutions of the four equations and identity (7) holds",
      case_iii(A[3], Fr(0), Fr(-7, 5), -1, -1, -2, 0, polyA), (True, True))
check("no B, B_4: the parameters describe all solutions of the four equations and identity (8) holds",
      case_iii(B[3], Fr(14, 15), Fr(-201, 25), -1, -3, -3, -1, polyB), (True, True))
check("the binary forms in (7) and (8) are positive definite, and the quadratic polynomial in c has negative discriminant",
      [4 * polyA[3] * polyA[5] > polyA[4] ** 2, 4 * polyB[3] * polyB[5] > polyB[4] ** 2,
       4 * polyB[0] * polyB[2] > polyB[1] ** 2], [True] * 3)

# (iv) B_3, A_1, A_2; parameters 1, D, E, mu, delta, gamma
one, D, E, mu, delta, gamma = [unit(k) for k in range(6)]
MA = [[52, 78, 50, 45], [78, 192, 0, 180], [50, 0, 675, -150], [45, 180, -150, 300]]
MB = [[15068, 42762, 14940, 6165], [42762, 123408, 44685, 17010], [14940, 44685, 32625, 2025], [6165, 17010, 2025, 4500]]
SA, SB = [[252, -360], [-360, 525]], [[1620, -4725], [-4725, 25875]]


def case_iv(fourth, g3, l1, l2, l3, ln, factor, big, small):
    dd = [add((Fr(1, 2), D), (Fr(1, 2), delta)), add((Fr(1, 2), D), (Fr(-1, 2), delta)), add((Fr(1, 3), one))]
    gg = [add((Fr(1, 2), E), (Fr(1, 2), gamma)), add((Fr(1, 2), E), (Fr(-1, 2), gamma)), add(*g3)]
    nn = [add((kappa, dd[1]), (kappa, dd[2])), add((kappa, dd[0]), (kappa, dd[2])), mu]
    z = entries(dd, gg, nn, one)
    q = pull_back(madd(*[(l1[k], R1[k]) for k in range(3)], *[(l2[k], R2[k]) for k in range(3)],
                       *[(l3[k], R3[k]) for k in range(3)], (ln, RN)), z)
    return parametrizes(z, [A[0], A[1], B[2], fourth]), [[factor * v for v in r] for r in q] == block(big, small)


check("one B, A_4: the parameters describe all solutions of the four equations and identity (9) holds",
      case_iv(A[3], [(Fr(-7, 15), one), (Fr(-1, 5), D), (-1, E), (Fr(-1, 2), mu)],
              (-4, -4, 0), (0, 0, 1), (-1, -1, -2), 1, 300, MA, SA), (True, True))
check("one B, B_4: the parameters describe all solutions of the four equations and identity (10) holds",
      case_iv(B[3], [(Fr(-131, 75), one), (Fr(-123, 25), D), (-1, E), (Fr(-13, 10), mu)],
              (-10, -10, 0), (-3, -3, -3), (-3, -3, -3), 1, 4500, MB, SB), (True, True))
check("leading minors of M_A", minors(MA), [52, 3900, 2152500, 173250000])
check("leading minors of M_B", minors(MB), [15068, 30923100, 472039650000, 490307459765625])
check("the two binary forms in (9) and (10) are positive definite", [positive_definite(SA), positive_definite(SB)],
      [True, True])
s0 = signs_at(NN, FOUR, Fr(1, 4), Fr(3, 4))
check("the differential of the four comparisons has rank 2 at the reference",
      (s0, s0 and differential_rank(FOUR, s0, n1, n1, Fr(3, 4))), ((-1, -1, -1, 1), 2))

# ---------------------------------------------------------------------------
# Part 4.  Small cases of Theorem 3
# ---------------------------------------------------------------------------



def quad3(m, x):
    return sum(m[i][j] * x[i] * x[j] for i in range(3) for j in range(3)) / Fr(dot(x, x))


# H = diag(-1, -1, 2) = 3 v v^T - 1 with v = e_3.  The orbit is a projective plane.
RP2 = [((0, -1, 1), (1, 0, 1)), ((-1, 0, 1), (1, 0, 1)), ((-2, -1, 1), (-2, 1, 1))]
H0 = [[-1, 0, 0], [0, -1, 0], [0, 0, 2]]
check("H = diag(-1,-1,2): the readings of three pairs", [(quad3(H0, x), quad3(H0, y)) for x, y in RP2],
      [(Fr(1, 2), Fr(1, 2))] * 2 + [(Fr(-1, 2), Fr(-1, 2))])
dims = []
for signs in itertools.product((1, -1), repeat=3):
    quadrics = []
    for (x, y), e in zip(RP2, signs):
        nx, ny = dot(x, x), dot(y, y)
        q = {}
        for i in range(3):
            for j in range(i, 3):
                v = (3 * (x[i] * x[j] * ny - e * y[i] * y[j] * nx)) * (2 if i < j else 1)
                if i == j:
                    v -= (1 - e) * nx * ny
                q[i, j] = v % P
        quadrics.append(q)
    dims.append(quotient_dimension(quadrics, 3, 4))
check("H = diag(-1,-1,2): in one of the 8 branches there is one projective solution v, in the others none",
      dims, [1] + [0] * 7)
J = [[2 * Fr(x[2] * x[i], dot(x, x)) - 2 * Fr(y[2] * y[i], dot(y, y)) for i in range(2)] for x, y in RP2]
check("H = diag(-1,-1,2): the differential has rank 2 = dim of the orbit", rank(J), 2)

# spectrum (m-d, m, m+d), readings of K = diag(1, 0, -1)
R3P = [((1, 1, 0), (1, -1, 0)), ((0, 1, 1), (0, 1, -1)), ((1, 0, -1), (1, -4, 1))]
SYM = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def sym_form(x):
    n2 = dot(x, x)
    return [Fr(x[i] * x[j] * (1 if i == j else 2), n2) for i, j in SYM]


equations = [[p - q for p, q in zip(sym_form(x), sym_form(y))] for x, y in R3P] + [[1, 1, 1, 0, 0, 0]]
wanted = [[0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 1], [0, Fr(6, 5), 0, 0, 1, 0], [1, 1, 1, 0, 0, 0]]
check("spectrum (m-d,m,m+d): the three pairs and trace 0 mean K12 = K23 = 0, K13 = -(6/5) K22, K11+K22+K33 = 0",
      same_span(equations, wanted), True)
check("spectrum (m-d,m,m+d): the readings of diag(1,0,-1) at the three pairs",
      [tuple(sym_form(v)[0] - sym_form(v)[2] for v in pair) for pair in R3P],
      [(Fr(1, 2), Fr(1, 2)), (Fr(-1, 2), Fr(-1, 2)), (Fr(0), Fr(0))])
check("spectrum (m-d,m,m+d): the three forms are independent on symmetric matrices with zero diagonal",
      rank([r[3:] for r in equations[:3]]), 3)

# one qubit


def bloch(x1, x2):
    """Bloch vector of (x1, x2); a Gaussian integer s + t i is the pair (s, t)"""
    (s1, t1), (s2, t2) = x1, x2
    n1, n2 = s1 * s1 + t1 * t1, s2 * s2 + t2 * t2
    return [Fr(2 * (s1 * s2 + t1 * t2), n1 + n2), Fr(2 * (s1 * t2 - t1 * s2), n1 + n2), Fr(n1 - n2, n1 + n2)]


b1, b2, b3 = bloch((1, 0), (1, 0)), bloch((1, 0), (0, 1)), bloch((5, 0), (3, 4))
check("one qubit: the Bloch vectors of (1,1), (1,i), (5,3+4i)", [b1, b2, b3],
      [[1, 0, 0], [0, 1, 0], [Fr(3, 5), Fr(4, 5), 0]])
# v1^2 = v2^2 and v1^2 = (3 v1 + 4 v2)^2 / 25 force v1 v2 = 0: rows are the forms on (v1^2, v1 v2, v2^2)
f1, f2 = [Fr(1), Fr(0), Fr(-1)], [1 - b3[0] ** 2, -2 * b3[0] * b3[1], -b3[1] ** 2]
check("one qubit, trace 0: the two comparisons imply v1 v2 = 0 and v1^2 = v2^2",
      same_span([f1, f2], [[1, 0, -1], [0, 1, 0]]), True)

# ---------------------------------------------------------------------------
# Part 5.  Other gates of the same kind on R^4
# ---------------------------------------------------------------------------

base = (1, 0, -1, -1)
FIVE_K = [(x, base) for x in ((1, 1, -1, 0), (1, 1, 0, 1), (2, -1, -1, 0), (2, 3, 1, -1), (3, -1, -2, -1))]
verify_set("p = 0, reference x -> k x k, five vectors against 1-j-k", FIVE_K, k1, k1, Fr(0), Fr(1), 3)

UNITS = (ONE, QI, QJ, QK)
FOUR_K = [(qmul(qmul(q, (5, 1, 0, 0)), conj(q)), qmul(qmul(q, (11, 2, -1, -2)), conj(q))) for q in UNITS]
check("the conjugates of (5+i, 11+2i-j-2k) by 1, i, j, k", FOUR_K,
      [((5, 1, 0, 0), (11, 2, -1, -2)), ((5, 1, 0, 0), (11, 2, 1, 2)), ((5, -1, 0, 0), (11, -2, -1, 2)),
       ((5, -1, 0, 0), (11, -2, 1, -2))])
check("their readings <k k^T, U_x>", [(dot(KK, rotation(x)), dot(KK, rotation(y))) for x, y in FOUR_K],
      [(Fr(12, 13), Fr(12, 13))] * 4)
PHI = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
X0, Y0 = rotation((5, 1, 0, 0)), rotation((11, 2, -1, -2))
M = [65 * (p - q) for p, q in zip(X0, Y0)]
Mplus = [65 * (p + q) for p, q in zip(X0, Y0)]
check("the matrix M = 65 (U_x - U_y)", M, [5, -20, 15, 24, 3, -5, -7, 1, 0])


def twisted(m, f):
    return [f[i] * f[j] * m[3 * i + j] for i in range(3) for j in range(3)]


check("the equations of the four pairs are those of the first one with Phi_q M Phi_q in place of M",
      all([65 * (p - e * q) for p, q in zip(rotation(x), rotation(y))] == twisted(M if e == 1 else Mplus, f)
          for (x, y), f in zip(FOUR_K, PHI) for e in (1, -1)), True)
m_ = lambda i, j: M[3 * i + j - 4]
check("M12 M23 M31 + M21 M13 M32 = -340 and M11 M22 M12 M21 = -7200",
      (m_(1, 2) * m_(2, 3) * m_(3, 1) + m_(2, 1) * m_(1, 3) * m_(3, 2), m_(1, 1) * m_(2, 2) * m_(1, 2) * m_(2, 1)),
      (-340, -7200))


def trace(m):
    return m[0] + m[4] + m[8]


def gram(eps):
    """(2 tr(N_q N_r) - tr N_q tr N_r)/4 for the four matrices N_q of the branch eps"""
    ns = [twisted(Mplus if e else M, f) for e, f in zip(eps, PHI)]
    return [[(2 * sum(p[3 * i + j] * q[3 * j + i] for i in range(3) for j in range(3)) - trace(p) * trace(q)) / 4
             for q in ns] for p in ns]


TABLE = {(0, 0): (-589, 581, 381, -369), (1, 1): (-13694, -12524, -8324, -9074), (0, 1): (None, -966, -466, 284)}
patterns = [e for e in itertools.product((0, 1), repeat=4) if any(e)]
check("the Gram matrices of the 15 mixed branches have the entries of the table in Section 9",
      all(gram(e)[q][r] == TABLE[tuple(sorted((e[q], e[r])))][q ^ r] for e in patterns for q in range(4) for r in range(4)),
      True)
check("the six leading-minor sequences in Section 9",
      [minors(gram(e)) for e in ((1, 0, 0, 0), (1, 1, 0, 0), (1, 0, 1, 0), (1, 0, 0, 1), (0, 1, 1, 1), (1, 1, 1, 1))],
      [[-13694, 7132610, -2540828800, 29228688000], [-13694, 30675060, -10674420300, 142426368000],
       [-13694, 7132610, -51190972300, 15003550368000], [-13694, 7132610, -2540828800, 15144922368000],
       [-589, 7132610, -54372884800, 68416111728000], [-13694, 30675060, -235616572800, 310216531968000]])
check("the 15 Gram matrices are negative definite",
      all(positive_definite([[-v for v in r] for r in gram(e)]) for e in patterns), True)


def power(k):
    """(x+y)^k in F_2[x,y]/(x^3,y^3)"""
    return {(i, k - i) for i in range(k + 1) if i <= 2 and k - i <= 2 and comb(k, i) % 2}


check("(x+y)^3 = x^2 y + x y^2 and (x+y)^4 = 0 in F_2[x,y]/(x^3,y^3)", (power(3), power(4)), ({(1, 2), (2, 1)}, set()))

# the 288 words; units are stored doubled
units = ([tuple(2 * s if t == i else 0 for t in range(4)) for i in range(4) for s in (1, -1)]
         + list(itertools.product((1, -1), repeat=4)))
letters = [v for v in units if v[0] == 1]


def times(p, q):
    return tuple(v // 2 for v in qmul(p, q))


def word(p, q):
    return max((p, q), (tuple(-v for v in p), tuple(-v for v in q)))


seen = {word((2, 0, 0, 0), (2, 0, 0, 0))}
new = list(seen)
while new and len(seen) < 1000:         # the bound only stops a faulty product, the true number is 288
    grown = {word(times(p, a), times(b, q)) for a, b in new for p in letters for q in letters}
    new = list(grown - seen)
    seen |= grown
classes = {}
for p, q in seen:
    key = tuple(sorted((abs(p[0]), abs(q[0]))))
    classes[key] = classes.get(key, 0) + 1
check("the 64 letters x -> gxh generate 288 maps; numbers by (2|Re g|, 2|Re h|)", (len(letters) ** 2, len(seen), classes),
      (64, 288, {(1, 1): 128, (0, 1): 96, (0, 0): 18, (1, 2): 32, (0, 2): 12, (2, 2): 2}))


def matrix(p, q):
    columns = [qmul(qmul(p, e), q) for e in UNITS]
    return [[columns[j][i] for j in range(4)] for i in range(4)]


def symmetric_part_is_right(p, q):
    m, k = matrix(p, q), matrix((0,) + p[1:], (0,) + q[1:])
    return all(m[i][j] + m[j][i] == 2 * (p[0] * q[0] * (i == j) + k[i][j]) for i in range(4) for j in range(4))


check("the symmetric part of x -> gxh is (Re g)(Re h) I + L_(Im g) R_(Im h) for all 288 maps",
      all(symmetric_part_is_right(p, q) for p, q in seen), True)

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
