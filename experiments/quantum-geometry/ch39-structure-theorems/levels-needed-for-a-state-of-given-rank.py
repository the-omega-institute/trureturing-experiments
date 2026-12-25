#!/usr/bin/env python3
"""Replay of the finite evidence for levels-needed-for-a-state-of-given-rank.md.

Notation of the note
  u_i, H, g       unit vectors, their Gram matrix and its rank
  u_ij            (u_i + u_j)/|u_i + u_j|, the pair settings
  D(g,k)          least number d of levels for a state of rank k
  (m,k,d)-system  m complex d x k matrices S_a with S_a* S_b + S_b* S_a = 2 delta_ab; here m = g + 1
  normal form     S_0 = i(1;0), S_a = (M_a; N_a) with M_a of size k x k and N_a of size c x k, c = d - k
  M(t), N(t)      sum of t_a M_a and sum of t_a N_a

Sections
  A  the building blocks are systems
  B  minimal systems: one for every entry of the tables of Theorems 2 and 3, k <= 24
  C  sequential measurements computed from the definition, all compared pairs, both orders
  D  the lemmas on scrambled examples in normal form
  E  arithmetic of the bounds
  F  the table for eight and nine independent directions
  G  the examples of the note and negative controls

Arithmetic.  Every number is an element of Q(i, sqrt 2), stored exactly.  A matrix consists of integer
matrices for the parts 1, i, sqrt 2, i sqrt 2 and one common denominator.  Nothing is rounded.
Test data come from a fixed linear congruential generator.  Standard library only, no input files.

The program checks finitely many cases.  The lower bounds for all systems rest on the written proofs.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/levels-needed-for-a-state-of-given-rank.py
"""

import sys
from fractions import Fraction as Fr
from functools import reduce
from itertools import combinations, product
from math import comb, gcd, isqrt
from operator import mul as times

CHECKS = FAILS = 0


def check(claim, got, expected=True):
    global CHECKS, FAILS
    CHECKS += 1
    if got == expected:
        print("ok   " + claim, flush=True)
    else:
        FAILS += 1
        print("FAIL %s: got %s, expected %s" % (claim, got, expected), flush=True)


# ---------------------------------------------------------------- scalars of Q(i, sqrt 2)
# a scalar is a tuple of four Fractions: coefficients of 1, i, s, i s with s = sqrt 2
ZERO, UNIT = (Fr(0),) * 4, (Fr(1), Fr(0), Fr(0), Fr(0))
PARTS = [(i, s) for s in (0, 1) for i in (0, 1)]            # part number 2 s + i


def smul(x, y):
    z = [Fr(0)] * 4
    for p, a in enumerate(x):
        if a:
            for q, b in enumerate(y):
                if b:
                    v = a * b
                    if p & q & 1:
                        v = -v
                    if p & q & 2:
                        v = 2 * v
                    z[p ^ q] += v
    return tuple(z)


def sinv(x):
    """Inverse: multiply by the conjugates under i -> -i and s -> -s."""
    a = (x[0], -x[1], x[2], -x[3])
    n = smul(x, a)                                          # in Q(s)
    b = (n[0], Fr(0), -n[2], Fr(0))
    q = smul(n, b)[0]
    return tuple(v / q for v in smul(a, b))


# ---------------------------------------------------------------- matrices
def int_mul(a, b):
    cols = list(zip(*b))
    return [[sum(map(times, r, c)) for c in cols] for r in a]


class Mat:
    """Matrix over Q(i, sqrt 2): integer matrices for the nonzero parts and a common denominator."""

    def __init__(self, rows, cols, parts, den=1):
        self.rows, self.cols = rows, cols
        parts = {p: m for p, m in parts.items() if any(map(any, m))}
        g = den
        for m in parts.values():
            for r in m:
                if g == 1:
                    break
                g = gcd(g, *r)
        if g > 1:
            parts = {p: [[v // g for v in r] for r in m] for p, m in parts.items()}
            den //= g
        self.parts, self.den = parts, den

    def __matmul__(self, o):
        out = {}
        for p, a in self.parts.items():
            for q, b in o.parts.items():
                f = (-1 if p & q & 1 else 1) * (2 if p & q & 2 else 1)
                m = int_mul(a, b)
                if f != 1:
                    m = [[f * v for v in r] for r in m]
                key = p ^ q
                out[key] = m if key not in out else [list(map(int.__add__, r, w)) for r, w in zip(out[key], m)]
        return Mat(self.rows, o.cols, out, self.den * o.den)

    def __add__(self, o):
        den = self.den * o.den // gcd(self.den, o.den)
        f, h = den // self.den, den // o.den
        out = {p: [[f * v for v in r] for r in m] for p, m in self.parts.items()}
        for p, m in o.parts.items():
            m = [[h * v for v in r] for r in m]
            out[p] = m if p not in out else [list(map(int.__add__, r, w)) for r, w in zip(out[p], m)]
        return Mat(self.rows, self.cols, out, den)

    def scale(self, x):
        """Multiply by a rational number or by a scalar tuple."""
        if not isinstance(x, tuple):
            x = Fr(x)
            return Mat(self.rows, self.cols, {p: [[x.numerator * v for v in r] for r in m]
                                             for p, m in self.parts.items()}, self.den * x.denominator)
        out = zeros(self.rows, self.cols)
        for q, c in enumerate(x):
            if c:
                out = out + Mat(self.rows, self.cols, {
                    p ^ q: [[(-1 if p & q & 1 else 1) * (2 if p & q & 2 else 1) * c.numerator * v for v in r] for r in m]
                    for p, m in self.parts.items()}, self.den * c.denominator)
        return out

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self, o):
        return self + (-o)

    @property
    def adj(self):
        return Mat(self.cols, self.rows, {p: [[(-v if p & 1 else v) for v in c] for c in zip(*m)]
                                         for p, m in self.parts.items()}, self.den)

    def __eq__(self, o):
        return not (self - o).parts

    def entry(self, i, j):
        return tuple(Fr(self.parts[p][i][j], self.den) if p in self.parts else Fr(0) for p in range(4))

    def block(self, r0, r1, c0, c1):
        return Mat(r1 - r0, c1 - c0, {p: [r[c0:c1] for r in m[r0:r1]] for p, m in self.parts.items()}, self.den)

    def trace(self):
        return tuple(Fr(sum(self.parts[p][i][i] for i in range(self.rows)), self.den) if p in self.parts else Fr(0)
                     for p in range(4))


def zeros(r, c):
    return Mat(r, c, {})


def one(n):
    return Mat(n, n, {0: [[int(i == j) for j in range(n)] for i in range(n)]})


def from_entries(rows, cols, f):
    """Matrix from a function (i, j) -> pair (real part, imaginary part) of integers or None."""
    re, im = [[0] * cols for _ in range(rows)], [[0] * cols for _ in range(rows)]
    for i in range(rows):
        for j in range(cols):
            v = f(i, j)
            if v:
                re[i][j], im[i][j] = v
    return Mat(rows, cols, {0: re, 1: im})


def trace_of_product(a, b):
    out = [0] * 4
    for p, m in a.parts.items():
        for q, w in b.parts.items():
            f = (-1 if p & q & 1 else 1) * (2 if p & q & 2 else 1)
            out[p ^ q] += f * sum(sum(map(times, r, c)) for r, c in zip(m, zip(*w)))
    return tuple(Fr(v, a.den * b.den) for v in out)


def hstack(a, b):
    den = a.den * b.den
    out = {}
    for p in set(a.parts) | set(b.parts):
        x = a.parts.get(p) or [[0] * a.cols for _ in range(a.rows)]
        y = b.parts.get(p) or [[0] * b.cols for _ in range(a.rows)]
        out[p] = [[b.den * v for v in r] + [a.den * v for v in w] for r, w in zip(x, y)]
    return Mat(a.rows, a.cols + b.cols, out, den)


def vstack(a, b):
    return hstack(a.adj, b.adj).adj


def dsum(a, b):
    return vstack(hstack(a, zeros(a.rows, b.cols)), hstack(zeros(b.rows, a.cols), b))


def echelon(m):
    """Row reduction over the field: (pivot columns, reduced rows, determinant if square)."""
    a = [[m.entry(i, j) for j in range(m.cols)] for i in range(m.rows)]
    piv, r, det = [], 0, UNIT
    for c in range(m.cols):
        p = next((i for i in range(r, m.rows) if a[i][c] != ZERO), None)
        if p is None:
            det = ZERO
            continue
        if p != r:
            a[p], a[r] = a[r], a[p]
            det = tuple(-v for v in det)
        det = smul(det, a[r][c])
        w = sinv(a[r][c])
        a[r] = [smul(w, v) if v != ZERO else ZERO for v in a[r]]
        for i in range(m.rows):
            f = a[i][c]
            if i != r and f != ZERO:
                a[i] = [v if z == ZERO else tuple(x - y for x, y in zip(v, smul(f, z))) for v, z in zip(a[i], a[r])]
        piv.append(c)
        r += 1
    return piv, a, det


def rank(m):
    return len(echelon(m)[0]) if m.rows and m.cols else 0


def det(m):
    return echelon(m)[2] if m.rows else UNIT


def from_scalars(a, rows, cols):
    den = reduce(lambda x, y: x * y // gcd(x, y), (v.denominator for r in a for e in r for v in e), 1)
    return Mat(rows, cols, {p: [[int(e[p] * den) for e in r] for r in a] for p in range(4)}, den)


def inverse(m):
    _, a, _ = echelon(hstack(m, one(m.rows)))
    return from_scalars([r[m.rows:] for r in a], m.rows, m.rows)


def columns(m, js):
    return Mat(m.rows, len(js), {p: [[r[j] for j in js] for r in w] for p, w in m.parts.items()}, m.den)


def image_basis(m):
    return columns(m, echelon(m)[0])


def projection(m):
    """Orthogonal projection onto the column space of m."""
    b = image_basis(m)
    return b @ inverse(b.adj @ b) @ b.adj if b.cols else zeros(m.rows, m.rows)


# ---------------------------------------------------------------- systems
def is_system(s):
    k = s[0].cols
    for a in range(len(s)):
        for b in range(a, len(s)):
            if s[a].adj @ s[b] + s[b].adj @ s[a] != (one(k).scale(2) if a == b else zeros(k, k)):
                return False
    return True


X = from_entries(2, 2, lambda i, j: (int(i != j), 0))
Y = from_entries(2, 2, lambda i, j: (0, i - j))
Z = from_entries(2, 2, lambda i, j: (int(i == j) * (1 - 2 * i), 0))
IMAG = (Fr(0), Fr(1), Fr(0), Fr(0))
HALF_ROOT = (Fr(0), Fr(0), Fr(1, 2), Fr(0))                 # 1/sqrt 2


def kron(a, b):
    out = {}
    for p, m in a.parts.items():
        for q, w in b.parts.items():
            f = (-1 if p & q & 1 else 1) * (2 if p & q & 2 else 1)
            t = [[f * x * y for x in r for y in v] for r in m for v in w]
            key = p ^ q
            out[key] = t if key not in out else [list(map(int.__add__, r, v)) for r, v in zip(out[key], t)]
    return Mat(a.rows * b.rows, a.cols * b.cols, out, a.den * b.den)


def clifford(r):
    """2r + 1 anticommuting Hermitian involutions of size 2^r, preceded by i times the identity."""
    g = [one(1)]
    for _ in range(r):
        n = g[0].rows
        g = [kron(X, a) for a in g] + [kron(Y, one(n)), kron(Z, one(n))]
    return [one(g[0].rows).scale(IMAG)] + g


def pure(q):
    """R^(2q) = C^q as a (2q, 1, q)-system."""
    return [from_entries(q, 1, lambda i, _: ((0, 1), (1, 0))[b] if i == j else None) for j in range(q) for b in (0, 1)]


def quaternions(q):
    """Left multiplications x -> (h_1 x, ..., h_q x) as a (4q, 2, 2q)-system."""
    out = []
    for j in range(q):
        for h in (one(2), X.scale(IMAG), Y.scale(IMAG), Z.scale(IMAG)):
            out.append(vstack(vstack(zeros(2 * j, 2), h), zeros(2 * (q - 1 - j), 2)))
    return out


def exterior(n):
    """v -> (z ^ v, <z, v>) for z, v in C^n, a (2n, n, n(n-1)/2 + 1)-system."""
    pairs = list(combinations(range(n), 2))
    out = []
    for j in range(n):
        for re, im in ((1, 0), (0, 1)):
            def f(row, col):
                if row == len(pairs):
                    return (re, -im) if col == j else None
                u, w = pairs[row]
                return (re, im) if (u, w) == (j, col) else (-re, -im) if (u, w) == (col, j) else None
            out.append(from_entries(len(pairs) + 1, n, f))
    return out


def fock(n, degrees):
    """The Clifford system on the exterior algebra of C^n, restricted to the given degrees."""
    size = lambda s: bin(s).count("1")
    src = [s for s in range(1 << n) if size(s) in degrees]
    tgt = [s for s in range(1 << n) if {size(s) - 1, size(s), size(s) + 1} & set(degrees)]
    out = [from_entries(len(tgt), len(src), lambda i, j: (0, 1) if tgt[i] == src[j] else None),
           from_entries(len(tgt), len(src), lambda i, j: ((-1) ** size(src[j]), 0) if tgt[i] == src[j] else None)]
    for a in range(n):
        for re, im in ((1, 0), (0, 1)):
            def f(i, j):
                s = src[j]
                if tgt[i] != s ^ (1 << a):
                    return None
                sign = (-1) ** size(s & ((1 << a) - 1))
                return (sign * re, sign * im) if not s >> a & 1 else (sign * re, -sign * im)
            out.append(from_entries(len(tgt), len(src), f))
    return out


def restrict(s, k):
    return [a.block(0, a.rows, 0, k) for a in s]


def add_systems(parts):
    m = min(map(len, parts))
    return [reduce(dsum, (p[a] for p in parts)) for a in range(m)]


for r in range(5):
    s = clifford(r)
    check("A: Clifford block, %d directions, is a (%d,%d,%d)-system" % (2 * r + 1, 2 * r + 2, 2 ** r, 2 ** r),
          (len(s), s[0].cols, s[0].rows, is_system(s)), (2 * r + 2, 2 ** r, 2 ** r, True))
GAMMA = [kron(X, one(2)), kron(Y, one(2)), kron(Z, X), kron(Z, Y), kron(Z, Z)]
check("A: the five two-qubit matrices of Section 39.2 with i times the identity are a (6,4,4)-system",
      is_system([one(4).scale(IMAG)] + GAMMA))
check("A: pure-state blocks (2q,1,q), q = 1..7", all(len(pure(q)) == 2 * q and is_system(pure(q)) for q in range(1, 8)))
check("A: quaternion blocks (4q,2,2q), q = 1..5",
      all(len(quaternions(q)) == 4 * q and quaternions(q)[0].rows == 2 * q and is_system(quaternions(q)) for q in range(1, 6)))
s = exterior(4)
check("A: exterior block (z ^ v, <z,v>) is an (8,4,7)-system",
      (len(s), s[0].cols, s[0].rows, is_system(s)), (8, 4, 7, True))
check("A: the Clifford system on the exterior algebra of C^n, n = 1..4, in all degrees is a (2n+2, 2^n, 2^n)-system",
      all(len(s) == 2 * n + 2 and s[0].rows == s[0].cols == 2 ** n and is_system(s)
          for n in range(1, 5) for s in [fock(n, set(range(n + 1)))]))
check("A: restrictions to low degrees: n = 2, degree 0 is (6,1,3); n = 3, degree 0 is (8,1,4); n = 3, degrees 0, 1 is (8,4,7)",
      [(len(s), s[0].cols, s[0].rows, is_system(s)) for s in (fock(2, {0}), fock(3, {0}), fock(3, {0, 1}))],
      [(6, 1, 3, True), (8, 1, 4, True), (8, 4, 7, True)])


# ---------------------------------------------------------------- the tables
def excess(g, k):
    """D(g,k) - k from Theorems 2 and 3, g <= 7."""
    if g == 1:
        return 0
    if g <= 3:
        return k % 2
    if g <= 5:
        return (0, 2, 2, 1)[k % 4]
    return (0, 3, 2, 4, 3, 3, 2, 1)[k % 8]


def minimal_system(g, k):
    """The (g+1, k, D(g,k))-system of Section 5."""
    r = g // 2
    q, s = divmod(k, 2 ** r)
    parts = [clifford(r)] * q
    if s:
        if g in (4, 5) and s == 1:
            parts.append(pure(3))
        elif g in (6, 7) and s <= 4:
            parts.append({1: pure(4), 2: quaternions(2)}.get(s) or restrict(exterior(4), s))
        else:
            parts.append(restrict(clifford(r), s))
    return add_systems(parts)[:g + 1]


for g in range(1, 8):
    ok = True
    for k in range(1, 25):
        s = minimal_system(g, k)
        ok = ok and len(s) == g + 1 and s[0].cols == k and s[0].rows == k + excess(g, k) and is_system(s)
    check("B: %d independent directions: explicit system in D(%d,k) levels, k = 1..24" % (g, g), ok)
check("B: D(g,k) is nondecreasing in k and in g, g <= 7, k <= 200",
      all(k + excess(g, k) <= k + 1 + excess(g, k + 1) and (g == 7 or excess(g, k) <= excess(g + 1, k))
          for g in range(1, 8) for k in range(1, 201)))


# ---------------------------------------------------------------- deterministic test data
class Lcg:
    def __init__(self, seed):
        self.x = seed

    def below(self, n):
        self.x = (self.x * 6364136223846793005 + 1442695040888963407) % 2 ** 64
        return (self.x >> 33) % n

    def small(self, b):
        return self.below(2 * b + 1) - b


rng = Lcg(39)


def random_unitary(n, reflections=2, bound=1):
    """Product of reflections 1 - 2 v v*/|v|^2 with Gaussian integer vectors v."""
    u = one(n)
    for _ in range(reflections):
        while True:
            v = [(rng.small(bound), rng.small(bound)) for _ in range(n)]
            q = sum(a * a + b * b for a, b in v)
            if q:
                break
        w = from_entries(n, 1, lambda i, _: v[i])
        u = u @ (one(n) - (w @ w.adj).scale(Fr(2, q)))
    return u


def random_rotation(m):
    """Rational orthogonal m x m matrix as a list of rows of Fractions."""
    while True:
        v = [rng.small(2) for _ in range(m)]
        q = sum(a * a for a in v)
        if q:
            return [[Fr(i == j) - Fr(2 * v[i] * v[j], q) for j in range(m)] for i in range(m)]


def random_state(k):
    """Positive definite k x k matrix G G* of trace 1."""
    while True:
        g = from_entries(k, k, lambda i, j: (rng.small(2), rng.small(2)))
        if rank(g) == k:
            r = g @ g.adj
            return r.scale(1 / r.trace()[0])


def combine(coeffs, mats):
    out = zeros(mats[0].rows, mats[0].cols)
    for c, m in zip(coeffs, mats):
        if c:
            out = out + m.scale(c)
    return out


# ---------------------------------------------------------------- C  sequential measurements
# rational unit vectors spanning R^g, no two opposite, with every |u_i + u_j| rational: (integer vector, denominator)
VECTORS = {
    1: [((1,), 1)] * 5,
    2: [((1, 0), 1), ((7, 24), 25), ((7, -24), 25), ((-119, 120), 169), ((-119, -120), 169)],
    3: [((2, -2, -1), 3), ((2, 2, 1), 3), ((-2, -2, 1), 3), ((-2, 2, -1), 3), ((2, 2, 1), 3)],
    4: [((0, 1, 2, -2), 3), ((-3, -1, -5, -1), 6), ((0, 1, -2, 2), 3), ((-5, -1, 1, -3), 6), ((5, -1, 3, -1), 6)],
    5: [((1, -3, 2, 1, -1), 4), ((1, 0, 1, -1, 1), 2), ((0, 0, -1, 0, 0), 1), ((0, 0, 7, -4, -4), 9),
        ((-3, -1, 2, -1, 1), 4)],
    6: [((-1, 2, 0, -1, 3, -1), 4), ((-1, 0, -1, 1, 0, -1), 2), ((0, -3, -1, -1, 2, -1), 4),
        ((1, 0, 1, -1, 0, -1), 2), ((-1, 0, 2, 1, -3, -1), 4), ((2, 1, -3, -1, 0, -1), 4)],
}
VECTORS[7] = [(v + (0,), q) for v, q in VECTORS[6]] + [((2, 5, 4, 1, 0, 3, 3), 8)]


def root(x):
    """Square root of a positive rational number, None if irrational."""
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    return Fr(a, b) if a * a == x.numerator and b * b == x.denominator else None


def dot(u, w):
    return sum(a * b for a, b in zip(u, w))


for g in range(1, 8):
    us = [[Fr(a, q) for a in v] for v, q in VECTORS[g]]
    gram = from_scalars([[(dot(u, w), Fr(0), Fr(0), Fr(0)) for w in us] for u in us], len(us), len(us))
    check("C: test vectors for g = %d: %d unit vectors, Gram rank %d, all |u_i + u_j| rational and nonzero" % (g, len(us), g),
          (all(dot(u, u) == 1 for u in us), rank(gram), all(root(2 + 2 * dot(u, w)) for u, w in combinations(us, 2))),
          (True, g, True))


def involution(j, t):
    """Lemma 3: A = 1 - 2P, P the projection onto the image of J - T, satisfies A J = T."""
    return one(j.rows) - projection(j - t).scale(2)


def equal_outcome_table(rho, settings):
    """Function (x, y) -> probability of equal outcomes, first x then y, by the projection rule."""
    branches = []
    for a in settings:
        n = one(a.rows)
        plus, minus = (n + a).scale(Fr(1, 2)), (n - a).scale(Fr(1, 2))
        branches.append((plus, minus, plus @ rho @ plus, minus @ rho @ minus))

    def prob(x, y):
        p = trace_of_product(branches[y][0], branches[x][2])
        q = trace_of_product(branches[y][1], branches[x][3])
        return tuple(a + b for a, b in zip(p, q))
    return prob


def table_case(g, k, orthonormal=False, extra=0):
    """Build a realisation of rank k in D(g,k) + extra levels; return (d, number of exact readings, all right)."""
    s = [vstack(a, zeros(extra, k)) if extra else a for a in minimal_system(g, k)]
    d = s[0].rows
    j, ts = s[0].scale((Fr(0), Fr(-1), Fr(0), Fr(0))), s[1:]
    if orthonormal:
        us = [[Fr(a == b) for b in range(5)] for a in range(5)]
    else:
        us = [[Fr(a, q) for a in v] for v, q in VECTORS[g]]
    n = len(us)
    pairs = list(combinations(range(n), 2))
    t = [combine(u, ts) for u in us]
    products = {}
    for i, l in pairs:
        h = dot(us[i], us[l])
        c = HALF_ROOT if orthonormal else 1 / root(2 + 2 * h)
        t.append((t[i] + t[l]).scale(c))
        products[(i, l)] = (h, Fr(0), Fr(0), Fr(0))
        # <u_i, u_il> = (1 + H)/c = c/2, and 1/c = sqrt(2)/2 for orthonormal vectors
        half = HALF_ROOT if orthonormal else ((1 + h) * c, Fr(0), Fr(0), Fr(0))
        products[(i, len(t) - 1)] = products[(l, len(t) - 1)] = half
    u = random_unitary(d)
    a = []
    right = True
    for x in t:
        m = involution(j, x)
        right = right and m == m.adj and m @ m == one(d) and m @ j == x
        a.append(u @ m @ u.adj)
    done = 0
    for state in (one(k).scale(Fr(1, k)), random_state(k)):
        rho = u @ j @ state @ j.adj @ u.adj
        right = right and rho.trace() == UNIT and rank(state) == k
        prob = equal_outcome_table(rho, a)
        for (x, y), v in products.items():
            want = tuple((o + w) / 2 for o, w in zip(UNIT, v))
            right = right and prob(x, y) == want and prob(y, x) == want
            done += 2
    return d, done, right


for k in range(1, 10):
    check("C: orthonormal table of five settings, state of rank %d in %d levels: 30 comparisons, both orders, two states"
          % (k, k + excess(5, k)), table_case(5, k, orthonormal=True), (k + excess(5, k), 120, True))
for g in range(1, 8):
    n = len(VECTORS[g])
    for k in range(1, 7 if g <= 5 else 9):
        extra = 1 if k == 2 else 0
        check("C: Gram matrix of rank %d, state of rank %d in %d levels: %d comparisons, both orders, two states"
              % (g, k, k + excess(g, k) + extra, 3 * comb(n, 2)), table_case(g, k, extra=extra),
              (k + excess(g, k) + extra, 12 * comb(n, 2), True))


# ---------------------------------------------------------------- D  lemmas on examples in normal form
def normal_form(s):
    """Unitary W with W J = (1;0) for J = -i S_0, built from maps x -> x - d <d,x>/<d,u>, d = u - e; returns M, N."""
    d, k = s[0].rows, s[0].cols
    j = s[0].scale((Fr(0), Fr(-1), Fr(0), Fr(0)))
    w = one(d)
    for c in range(k):
        u = columns(w @ j, [c])
        e = from_entries(d, 1, lambda i, _: (1, 0) if i == c else None)
        v = u - e
        if v.parts:
            w = w - (v @ v.adj @ w).scale(sinv((v.adj @ u).entry(0, 0)))
    good = w @ w.adj == one(d) and w @ j == vstack(one(k), zeros(d - k, k))
    t = [w @ a for a in s[1:]]
    return good, [a.block(0, k, 0, k) for a in t], [a.block(k, d, 0, k) for a in t]


def scramble(s):
    m, d, k = len(s), s[0].rows, s[0].cols
    o, u, v = random_rotation(m), random_unitary(d), random_unitary(k)
    return [u @ combine(o[a], s) @ v for a in range(m)]


C2, C3 = clifford(2), clifford(3)
EXAMPLES = {
    "(6,3,4)": restrict(C2, 3), "(6,2,4)": restrict(C2, 2), "(6,1,3)": pure(3), "(6,5,7)": minimal_system(5, 5),
    "(6,7,8)": minimal_system(5, 7), "(8,2,4)": quaternions(2), "(8,4,7)": exterior(4), "(8,3,7)": restrict(exterior(4), 3),
    "(8,5,8)": restrict(C3, 5), "(8,6,8)": restrict(C3, 6), "(8,7,8)": restrict(C3, 7), "(8,1,4)": pure(4),
    "(5,1,3)": pure(3)[:5], "(4,1,2)": pure(2), "(8,4,8)": add_systems([quaternions(2)] * 2),
    "(6,6,8)": add_systems([restrict(C2, 3)] * 2), "(10,5,11)": fock(4, {0, 1}),
}
SEVEN = [(2, 1, 1, 1), (1, 2, 1, -1), (1, -1, 2, 1), (-1, 1, 2, -1)]
expected_delta = {"(6,3,4)": 1, "(6,2,4)": 2, "(6,1,3)": 1, "(6,5,7)": 1, "(6,7,8)": 1, "(8,2,4)": 2, "(8,4,7)": 2, "(8,3,7)": 3,
                  "(8,5,8)": 3, "(8,6,8)": 2, "(8,7,8)": 1, "(8,1,4)": 1, "(5,1,3)": 1, "(4,1,2)": 1, "(8,4,8)": 4,
                  "(6,6,8)": 2, "(10,5,11)": 3}
delta_found, full = {}, {}
form_ok = parity_ok = border_ok = disc_ok = True
bordered = disc_cases = 0
for name, s in EXAMPLES.items():
    g, d, k = len(s) - 1, s[0].rows, s[0].cols
    c = d - k
    good, ms, ns = normal_form(scramble(s))
    form_ok = form_ok and good and all(m == m.adj for m in ms) and all(
        ms[a] @ ms[b] + ms[b] @ ms[a] + ns[a].adj @ ns[b] + ns[b].adj @ ns[a] == (one(k).scale(2) if a == b else zeros(k, k))
        for a in range(g) for b in range(a, g))
    seen = []
    for t in SEVEN:
        t = (t + (0,) * g)[:g]                              # |t|^2 = 7, or 6 for g = 3
        p = dot(t, t)
        mt, nt = combine(map(Fr, t), ms), combine(map(Fr, t), ns)
        b = image_basis(nt.adj)                             # columns span W' = image of N(t)*
        delta = b.cols
        seen.append(delta)
        pw = projection(nt.adj)
        w = one(k) - pw                                     # projection onto W = ker N(t)
        parity_ok = parity_ok and delta <= c and (k - delta) % 2 == 0 and mt @ w == w @ mt \
            and mt @ mt @ w == w.scale(p) and trace_of_product(mt, w) == ZERO
        if delta == c:
            gram = b.adj @ b
            mb = inverse(gram) @ b.adj @ mt @ b             # matrix of M(t) on W'
            f, power = [UNIT], one(c)                       # characteristic polynomial by Faddeev-LeVerrier
            for n in range(1, c + 1):
                am = mb @ power
                f.append(tuple(-v / n for v in am.trace()))
                power = am + one(c).scale(f[-1])
            real = all(v[1] == v[2] == v[3] == 0 for v in f)
            q = [v[0] for v in reversed(f)]                 # q[n] = coefficient of x^n
            even = sum(q[n] * p ** (n // 2) for n in range(0, c + 1, 2))
            odd = sum(q[n] * p ** (n // 2) for n in range(1, c + 1, 2))
            dq = det(one(c).scale(p) - mb @ mb)
            nb = det(nt @ b)
            norm = smul(nb, (nb[0], -nb[1], nb[2], -nb[3]))
            disc_ok = disc_ok and real and dq == ((-1) ** c * (even ** 2 - p * odd ** 2), Fr(0), Fr(0), Fr(0)) \
                and smul(det(gram), dq) == norm and norm != ZERO
            disc_cases += 1
    delta_found[name] = max(seen)
    full[name] = (g, max(seen) == c, d % 4 == 0)
    if c == 1 and k % 2:                                    # Lemma 6(b): bordered matrices
        square = [one(k + 1).scale(IMAG)]
        for m, n in zip(ms, ns):
            tr = m.trace()
            square.append(vstack(hstack(m, n.adj), hstack(n, one(1).scale(tuple(-v for v in tr)))))
        border_ok = border_ok and is_system(square)
        bordered += 1
check("D: normal form of 17 scrambled systems: M_a Hermitian, {M_a,M_b} + N_a* N_b + N_b* N_a = 2 delta_ab", form_ok)
check("D: Lemma 5 at integer points t with |t|^2 = 7 (6 for g = 3): M(t) preserves ker N(t), squares to |t|^2 and has "
      "trace 0 there, the rank of N(t) is at most c and has the parity of k", parity_ok)
check("D: rank of N(t) at these points", delta_found, expected_delta)
check("D: Lemma 6(b): the bordered matrices of 4 scrambled systems with excess 1 form square systems", (bordered, border_ok), (4, True))
check("D: Lemma 9: at |t|^2 = p, disc(W') det(p - M'^2) = |det(N B)|^2 and det(p - M'^2) = (-1)^c (A^2 - p B^2) with "
      "A, B rational, for 10 systems with leakage of full rank at 4 points t each", (disc_ok, disc_cases), (True, 40))
check("D: every example with g >= 4 and leakage of full rank has 4 | d; there are 9 of them",
      (all(q for g, f, q in full.values() if g >= 4 and f), sum(g >= 4 and f for g, f, _ in full.values())), (True, 9))
check("D: both hypotheses are needed: (4,1,2) has g = 3 and full rank, (6,1,3) has g = 5 and not full rank, 4 does not divide d",
      (full["(4,1,2)"], full["(6,1,3)"]), ((3, True, False), (5, False, False)))
check("D: 7 is not a sum of three rational squares: x^2 + y^2 + z^2 = 7 w^2 modulo 8 forces all four to be even",
      all(not any(v % 2 for v in w) for w in product(range(8), repeat=4)
          if (w[0] ** 2 + w[1] ** 2 + w[2] ** 2 - 7 * w[3] ** 2) % 8 == 0))


# ---------------------------------------------------------------- E  arithmetic of the bounds
def topological(g, k):
    """Theorem 4, item 2: largest j <= r with 2^(r-j+1) not dividing C(k+j-1, j)."""
    r = g // 2
    return max([0] + [j for j in range(1, r + 1) if comb(k + j - 1, j) % 2 ** (r - j + 1)])


def algebraic(g, k):
    """Lower bound for the excess from Lemmas 4, 5, 6, 9, 10: least c with an admissible generic rank delta."""
    r = g // 2
    m = 2 ** r
    c = 0
    while True:
        for delta in range(c + 1):
            if (delta - k) % 2 or (delta == 0 and k % m) or (g >= 4 and delta == c and (k + c) % 4) or (c == 1 and k % m and (k + 1) % m):
                continue
            if delta == 1 and k % m and (k + 1) % m and not ((k - 1) % m == 0 and g <= 2 * c + 1):
                continue
            return c
        c += 1


def hopf_excess(g, k):
    """Least d - k allowed by Hopf's condition: C(2d, j) even for 2(d-k) < j < g + 1."""
    c = 0
    while any(comb(2 * (k + c), j) % 2 for j in range(2 * c + 1, g + 1)):
        c += 1
    return c


for g in range(2, 6):
    check("E: g = %d: the algebraic bound, the topological bound and Hopf's condition all give the table, k <= 1024" % g,
          all(algebraic(g, k) == topological(g, k) == hopf_excess(g, k) == excess(g, k) for k in range(1, 1025)))
for g in (6, 7):
    check("E: g = %d: the algebraic bound gives the table, k <= 1024" % g,
          all(algebraic(g, k) == excess(g, k) for k in range(1, 1025)))
    check("E: g = %d: the topological bound gives the table except for k = 3, 4 modulo 8, where it gives excess 2; "
          "Hopf's condition gives excess 1 and 0 there, k <= 1024" % g,
          all((topological(g, k), hopf_excess(g, k)) == {3: (2, 1), 4: (2, 0)}.get(k % 8, (excess(g, k), hopf_excess(g, k)))
              and hopf_excess(g, k) <= topological(g, k) for k in range(1, 1025)))
check("E: g = 6, 7: Hopf's condition gives the table for all other k", all(
    hopf_excess(g, k) == excess(g, k) for g in (6, 7) for k in range(1, 1025) if k % 8 not in (3, 4)))
check("E: largest rank in d levels for g = 4, 5 is 4 floor(d/4) + [d = 3 mod 4], d <= 400",
      all(max([0] + [k for k in range(1, d + 1) if k + excess(5, k) <= d]) == 4 * (d // 4) + (d % 4 == 3) for d in range(1, 401)))
check("E: ranks 1 and 2: the topological bound equals ceil((g+1)/2) and 2 ceil((g+1)/4), g <= 200",
      all(1 + topological(g, 1) == (g + 2) // 2 and 2 + topological(g, 2) == 2 * ((g + 4) // 4) for g in range(1, 201)))
check("E: excess 0 exactly for 2^r | k and at least 2 unless 2^r divides k or k + 1, g = 2..13, k <= 512",
      all((algebraic(g, k) == 0) == (k % 2 ** (g // 2) == 0) and (algebraic(g, k) == 1) == ((k + 1) % 2 ** (g // 2) == 0)
          for g in range(2, 14) for k in range(1, 513)))


def six_or_more(g, k):
    """Theorem 3: lower bound for the excess when g >= 6."""
    m = 2 ** (g // 2)
    if k % m == 0 or (k + 1) % m == 0:
        return int(k % m != 0)
    return (3, 3, 2, 4)[k % 4]


check("E: Theorem 3: lower bound 3, 3, 2, 4 for k = 0, 1, 2, 3 modulo 4 when 2^r divides neither k nor k + 1, g = 6..13, k <= 512",
      all(algebraic(g, k) == six_or_more(g, k) for g in range(6, 14) for k in range(1, 513)))


def gamma_series(k, length):
    """Coefficients a_j with (1 + x t)^(-k) = 1 + sum a_j x t^j in Z[x]/(x^2 + 2x), by repeated division by 1 + x t."""
    row = [0] * (length + 1)                                # row[j] = a_j; the constant 1 is kept apart
    for _ in range(k):
        new = [0] * (length + 1)
        for j in range(1, length + 1):                      # new_j = row_j - x new_(j-1), and x * x = -2 x
            new[j] = row[j] - (1 if j == 1 else -2 * new[j - 1])
        row = new
    return row


check("E: gamma operations: the coefficient of t^j in (1 + x t)^(-k) with x^2 = -2x is -2^(j-1) C(k+j-1, j) x, j <= 12, k <= 64",
      all(gamma_series(k, 12)[j] == -2 ** (j - 1) * comb(k + j - 1, j) for k in range(1, 65) for j in range(1, 13)))
# classes a + b x with b modulo 8 in K(RP^7) are pairs (a, b); L = 1 + x
line = (1, 1)
tautological = (2 * line[0], 2 * line[1])                   # pullback of E_1 is 2L
bundle = (2, 2 * tautological[1])                           # E - 2 = 2 (E_1 - 2)
check("E: Proposition 11: 4L plus the pullback of E has class 6 + 0x modulo 8x, and (1 + x t)^4 has degree 2 in t modulo 8, "
      "as the class 2 + 4x of a bundle of rank 2 requires",
      ((4 * line[0] + bundle[0], (4 * line[1] + bundle[1]) % 8), [comb(4, j) * (-2) ** (j - 1) % 8 for j in range(1, 5)]),
      ((6, 0), [4, 4, 0, 0]))


# ---------------------------------------------------------------- F  eight and nine directions
def lower(g, k):
    """Best bound for D(g,k) from Theorems 3 and 4 and monotonicity in g and k."""
    return max(j + max(algebraic(h, j), topological(h, j)) for h in range(2, g + 1) for j in range(1, k + 1))


blocks = {1: 5, 2: 6}                                       # pure and quaternion blocks for ten real variables
shapes_ok = True
for mask in range(1, 32):
    degrees = {i for i in range(5) if mask >> i & 1}
    s = fock(4, degrees)
    d, k = s[0].rows, s[0].cols
    shapes_ok = shapes_ok and len(s) == 10 and is_system(s) and k == sum(comb(4, i) for i in degrees)
    for j in range(1, k + 1):
        blocks[j] = min(blocks.get(j, 99), d)
check("F: the 31 restrictions of the Clifford system on the exterior algebra of C^4 to sets of degrees are systems", shapes_ok)
upper = [0]
for k in range(1, 17):
    upper.append(min(upper[k - j] + blocks[j] for j in blocks if j <= k))
for k in range(15, 0, -1):
    upper[k] = min(upper[k], upper[k + 1])
want = [(5, 5), (6, 6), (7, 11), (8, 11), (8, 11), (8, 14), (11, 15), (11, 15), (13, 15), (14, 15), (15, 15)] + [(16, 16)] * 5
for g in (8, 9):
    check("F: g = %d: lower and upper bounds for D(%d,k), k = 1..16" % (g, g), [(lower(g, k), upper[k]) for k in range(1, 17)], want)

# ---------------------------------------------------------------- G  examples of the note and controls
units = [[int(a == b) for b in range(5)] for a in range(5)]
chapter = [GAMMA[i] for i in range(5)] + [(GAMMA[i] + GAMMA[j]).scale(HALF_ROOT) for i, j in combinations(range(5), 2)]
prob = equal_outcome_table(one(4).scale(Fr(1, 4)), chapter)
good = 0
for n, (i, j) in enumerate(combinations(range(5), 2)):
    pair = (Fr(1, 2), Fr(0), Fr(1, 4), Fr(0))               # (1 + 1/sqrt 2)/2
    good += (prob(i, j) == (Fr(1, 2), 0, 0, 0)) + (prob(i, 5 + n) == pair) + (prob(j, 5 + n) == pair)
check("G: the two-qubit realisation of Section 39.2 from the state I/4: 30 readings 1/2 and (1 + 1/sqrt 2)/2", good, 30)


def pure_setting(u):
    """The setting of the example in Section 3: exchanges e_1 and a(u) = (u_1, u_2 + i u_3, u_4 + i u_5)."""
    a = from_scalars([[(u[0], Fr(0), Fr(0), Fr(0))], [(u[1], u[2], Fr(0), Fr(0))], [(u[3], u[4], Fr(0), Fr(0))]], 3, 1)
    v = from_entries(3, 1, lambda i, _: (1, 0) if i == 0 else None) - a
    return one(3) - (v @ v.adj).scale(1 / (1 - u[0])) if u[0] != 1 else one(3)


us = [[Fr(a, q) for a in v] for v, q in VECTORS[5]]
us += [[(a + b) / root(2 + 2 * dot(u, w)) for a, b in zip(u, w)] for u, w in combinations(us, 2)]
us += [[Fr(int(a == b)) for b in range(5)] for a in range(5)] + [[Fr(a, 5) for a in (3, 0, 0, 4, 0)]]
settings = [pure_setting(u) for u in us]
top = from_entries(3, 3, lambda i, j: (1, 0) if i == j == 0 else None)
prob = equal_outcome_table(top, settings)
check("G: three levels, pure state e_1: 21 explicit settings are involutions and all 441 ordered pairs read (1 + <u,w>)/2",
      (all(a == a.adj and a @ a == one(3) for a in settings),
       sum(prob(x, y) == ((1 + dot(u, w)) / 2, 0, 0, 0) for x, u in enumerate(us) for y, w in enumerate(us))), (True, 441))
prob = equal_outcome_table(one(3).scale(Fr(1, 3)), settings)
check("G: control: the same settings from the state I/3 of rank 3 miss readings, as D(5,3) = 4 requires",
      any(prob(x, y) != ((1 + dot(us[x], us[y])) / 2, 0, 0, 0) for x in range(5) for y in range(5)))
bad = clifford(2)
bad[3] = bad[3].scale(-1) + from_entries(4, 4, lambda i, j: (1, 0) if i == j == 0 else None)
check("G: control: one changed entry is detected", is_system(bad), False)
s = minimal_system(5, 5)
check("G: control: deleting a row of the (6,5,7)-system destroys it",
      [is_system([a.block(0, 6, 0, 5) for a in s]), is_system([a.block(1, 7, 0, 5) for a in s])], [False, False])
check("G: first values of the table for five independent settings: 3, 4, 4, 4, 7, 8, 8, 8, 11, 12, 12, 12",
      [k + excess(5, k) for k in range(1, 13)], [3, 4, 4, 4, 7, 8, 8, 8, 11, 12, 12, 12])
check("G: first values of the table for six and seven independent settings: 4, 4, 7, 7, 8, 8, 8, 8, 12, 12, 15, 15",
      [k + excess(7, k) for k in range(1, 13)], [4, 4, 7, 7, 8, 8, 8, 8, 12, 12, 15, 15])

print("%d checks, %d failures" % (CHECKS, FAILS))
sys.exit(1 if FAILS else 0)
