#!/usr/bin/env python3
"""Finite checks for order-free sums of Gram-Schmidt innovations (section
38.13 of Geometric Intuition for Quantum Computing).

A seed o and a list x_1, ..., x_n of nonzero vectors in a space with a positive
definite form q give the innovations t_i = q(r_i)/q(x_i), where r_i is the
residual of x_i against span(o, x_1, ..., x_{i-1}).  A clock f with f(0) = 0
gives T_f = f(t_1) + ... + f(t_n).  The note order-free-innovation-sums.md
determines when T_f does not depend on the order of the list.

The program tests the statements of the note on random and exhaustive finite
families.  All arithmetic is exact: Fraction for the rationals and a small
class for Q(sqrt 2) with an exact sign.  Random choices use a fixed seed.

Run from the repository root:
    python3 experiments/quantum-geometry/ch38-structure-theorems/order-free-innovation-sums.py
"""
import itertools
import random
import sys
from fractions import Fraction as Fr
from math import gcd, isqrt

CHECKS = 0
FAILURES = 0
RNG = random.Random(20261223)


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label, flush=True)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected), flush=True)


# ---------------------------------------------------------------------------
# The field Q(sqrt 2) with the order of the real numbers
# ---------------------------------------------------------------------------

class R2:
    """a + b*sqrt(2) with rational a, b."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, R2) else R2(x)

    def __add__(self, o):
        o = R2.of(o)
        return R2(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return R2(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-R2.of(o))

    def __rsub__(self, o):
        return R2.of(o) - self

    def __mul__(self, o):
        o = R2.of(o)
        return R2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = R2.of(o)
        n = o.a * o.a - 2 * o.b * o.b
        return self * R2(o.a / n, -o.b / n)

    def __rtruediv__(self, o):
        return R2.of(o) / self

    def __eq__(self, o):
        o = R2.of(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def conj(self):
        """the automorphism sigma: sqrt 2 -> -sqrt 2"""
        return R2(self.a, -self.b)

    def sign(self):
        """exact sign in the order with sqrt 2 > 0"""
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return 0 if a == 0 and b == 0 else 1
        if a <= 0 and b <= 0:
            return -1
        d = a * a - 2 * b * b          # never 0, because sqrt 2 is irrational
        if a > 0:
            return 1 if d > 0 else -1
        return 1 if d < 0 else -1

    def __repr__(self):
        return "%s+%s*sqrt2" % (self.a, self.b)


# ---------------------------------------------------------------------------
# Forms, residuals, innovations
# ---------------------------------------------------------------------------

def dot(x, y):
    s = 0
    for a, b in zip(x, y):
        s = s + a * b
    return s


def diag_form(g):
    def b(x, y):
        s = 0
        for c, u, v in zip(g, x, y):
            s = s + c * u * v
        return s
    return b


def gram_form(G):
    n = range(len(G))
    return lambda x, y: sum((x[i] * G[i][j] * y[j] for i in n for j in n), Fr(0))


def vec(*a):
    return tuple(Fr(x) for x in a)


def unit(n, i):
    return vec(*[1 if j == i else 0 for j in range(n)])


def add(x, y):
    return tuple(a + c for a, c in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def is_zero(x):
    return all(a == 0 for a in x)


def residual(b, basis, x):
    """residual of x against the span of a pairwise orthogonal list"""
    r = x
    for u in basis:
        c = b(x, u) / b(u, u)
        r = tuple(ri - c * ui for ri, ui in zip(r, u))
    return r


def ortho(b, vs):
    """pairwise orthogonal basis of span(vs), by Gram-Schmidt"""
    out = []
    for v in vs:
        r = residual(b, out, v)
        if not is_zero(r):
            out.append(r)
    return out


def t_of(b, U, x):
    """the innovation t(x | span U)"""
    r = residual(b, ortho(b, U), x)
    return b(r, r) / b(x, x)


def innovations(b, o, xs):
    basis, out = [o], []
    for x in xs:
        r = residual(b, basis, x)
        q = b(r, r)
        out.append(q / b(x, x))
        if not q == 0:
            basis.append(r)
    return out


def residual_normal(b, W, x):
    """residual of x against span(W), W independent, from the normal
    equations (an independent route, no Gram-Schmidt)"""
    k = len(W)
    A = [[b(W[i], W[j]) for j in range(k)] + [b(W[i], x)] for i in range(k)]
    for c in range(k):
        p = next(r for r in range(c, k) if not A[r][c] == 0)
        A[c], A[p] = A[p], A[c]
        pv = A[c][c]
        A[c] = [v / pv for v in A[c]]
        for r in range(k):
            if r != c and not A[r][c] == 0:
                m = A[r][c]
                A[r] = [u - m * v for u, v in zip(A[r], A[c])]
    return tuple(x[i] - sum((A[j][k] * W[j][i] for j in range(k)), Fr(0)) for i in range(len(x)))


def det(m):
    m = [list(row) for row in m]
    n, d = len(m), Fr(1)
    for i in range(n):
        p = next((k for k in range(i, n) if not m[k][i] == 0), None)
        if p is None:
            return Fr(0)
        if p != i:
            m[i], m[p] = m[p], m[i]
            d = -d
        d = d * m[i][i]
        for k in range(i + 1, n):
            c = m[k][i] / m[i][i]
            m[k] = [u - c * v for u, v in zip(m[k], m[i])]
    return d


def norm_gram(b, o, xs):
    vs = [o] + list(xs)
    d = det([[b(u, v) for v in vs] for u in vs])
    for v in vs:
        d = d / b(v, v)
    return d


def rank(vs):
    rows = [list(v) for v in vs]
    r = 0
    for c in range(len(rows[0]) if rows else 0):
        p = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            m = rows[i][c] / rows[r][c]
            rows[i] = [u - m * v for u, v in zip(rows[i], rows[r])]
        r += 1
    return r


def prod(it):
    p = Fr(1)
    for x in it:
        p = p * x
    return p


def val(p, t):
    """p-adic valuation of a nonzero rational"""
    t = Fr(t)
    n, d, v = abs(t.numerator), t.denominator, 0
    while n % p == 0:
        n //= p
        v += 1
    while d % p == 0:
        d //= p
        v -= 1
    return v


def rand_vec(n, R=3):
    while True:
        v = vec(*[RNG.randint(-R, R) for _ in range(n)])
        if not is_zero(v):
            return v


def rand_form(n):
    """a random positive definite rational form P^T diag(d) P, P invertible"""
    while True:
        P = [[Fr(RNG.randint(-2, 2)) for _ in range(n)] for _ in range(n)]
        if det(P) != 0:
            break
    d = [Fr(RNG.randint(1, 4)) for _ in range(n)]
    G = [[sum(P[k][i] * d[k] * P[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    return gram_form(G)


def admissible(b, o, xs):
    return norm_gram(b, o, xs) != 0


def primitive_box(n, R):
    out = []
    for v in itertools.product(range(-R, R + 1), repeat=n):
        if any(v) and next(c for c in v if c) > 0:
            g = 0
            for c in v:
                g = gcd(g, c)
            if g == 1:
                out.append(vec(*v))
    return out


def rat_sqrt(c):
    """square root of a nonnegative rational that is a square, else None"""
    c = Fr(c)
    n, d = isqrt(c.numerator), isqrt(c.denominator)
    return Fr(n, d) if Fr(n * n, d * d) == c else None


def four_squares(m):
    """(a, b, c, d) with a^2 + b^2 + c^2 + d^2 = m, for an integer m >= 0"""
    a = 0
    while a * a <= m:
        b = 0
        while a * a + b * b <= m:
            c = 0
            while a * a + b * b + c * c <= m:
                d = isqrt(m - a * a - b * b - c * c)
                if a * a + b * b + c * c + d * d == m:
                    return (a, b, c, d)
                c += 1
            b += 1
        a += 1
    return None


def rational_four_squares(c):
    """(a, b, c, d) rational with sum of squares c, for a rational c > 0"""
    c = Fr(c)
    w = four_squares(c.numerator * c.denominator)
    return tuple(Fr(x, c.denominator) for x in w)


def three_squares_rep(m):
    """(a, b, c) with a^2 + b^2 + c^2 = m, for an integer m >= 0, else None"""
    a = 0
    while a * a <= m:
        b = a
        while a * a + b * b <= m:
            c = isqrt(m - a * a - b * b)
            if a * a + b * b + c * c == m:
                return (a, b, c)
            b += 1
        a += 1
    return None


def three_squares(m):
    return three_squares_rep(m) is not None


def legendre_three(m):
    """Legendre: m >= 0 is a sum of three squares unless m = 4^a (8b + 7)"""
    while m and m % 4 == 0:
        m //= 4
    return m % 8 != 7


# ---------------------------------------------------------------------------
# Linear algebra for unknown clocks: rows are dicts {index: coefficient}
# ---------------------------------------------------------------------------

def echelon(rows, P):
    """echelon form with pivot = largest index; P = 0 means over Q"""
    piv = {}
    for row in rows:
        if P:
            r = {k: v % P for k, v in row.items() if v % P}
        else:
            r = {k: Fr(v) for k, v in row.items() if v}
        while r:
            t = max(r)
            if t in piv:
                c = r[t]
                for k, v in piv[t].items():
                    n = r.get(k, 0) - c * v
                    if P:
                        n %= P
                    if n:
                        r[k] = n
                    else:
                        r.pop(k, None)
            else:
                inv = pow(r[t], -1, P) if P else 1 / r[t]
                piv[t] = {k: (v * inv % P if P else v * inv) for k, v in r.items()}
                break
    return piv


class Unknowns:
    """one unknown f(t) per nonzero value t; f(0) = 0"""

    def __init__(self):
        self.idx = {}
        self.rows = []

    def ix(self, t):
        return self.idx.setdefault(t, len(self.idx))

    def equation(self, terms):
        r = {}
        for t, c in terms:
            if t != 0:
                i = self.ix(t)
                r[i] = r.get(i, 0) + c
        self.rows.append({i: c for i, c in r.items() if c})

    def solution_dim(self, P):
        return len(self.idx) - len(echelon(self.rows, P))


# ===========================================================================
# Section 3: the lemmas
# ===========================================================================

def lemmas():
    bad = {"range": 0, "zero": 0, "one": 0, "res": 0, "L1": 0, "L2": 0, "L3": 0, "adm": 0}
    lists = dependent = 0
    while lists < 600:
        n = RNG.randint(2, 5)
        b = rand_form(n)
        o = rand_vec(n)
        xs = [rand_vec(n, 2) for _ in range(RNG.randint(1, min(n + 1, 5)))]
        lists += 1
        t = innovations(b, o, xs)
        W = [o]
        for x, ti in zip(xs, t):
            bad["range"] += not (0 <= ti <= 1)
            inside = rank(W + [x]) == rank(W)
            bad["zero"] += (ti == 0) != inside
            orth = all(b(x, w) == 0 for w in W)
            bad["one"] += (ti == 1) != orth
            if not inside:
                Wi = [w for w in ortho(b, W)]
                r1 = residual(b, Wi, x)
                Wind = [W[0]]
                for w in W[1:]:
                    if rank(Wind + [w]) > len(Wind):
                        Wind.append(w)
                bad["res"] += r1 != residual_normal(b, Wind, x)
            W.append(x)
        D = norm_gram(b, o, xs)
        bad["L3"] += prod(t) != D
        adm = rank([o] + xs) == len(xs) + 1
        dependent += not adm
        bad["adm"] += (D > 0) != adm
    check("Lemma 0: every innovation lies in [0,1] (%d random lists, non-diagonal forms)" % lists, bad["range"], 0)
    check("Lemma 0: t_i = 0 exactly when x_i lies in W_(i-1)", bad["zero"], 0)
    check("Lemma 0: t_i = 1 exactly when x_i is orthogonal to W_(i-1)", bad["one"], 0)
    check("residual by Gram-Schmidt equals residual from the normal equations", bad["res"], 0)
    check("Lemma 3: product of the innovations = D(L), from an independent Gram determinant", bad["L3"], 0)
    check("Lemma 3: D(L) > 0 exactly for admissible lists (%d of the lists are dependent)" % dependent,
          (bad["adm"], dependent > 100), (0, True))

    done = 0
    while done < 400:
        n = RNG.randint(3, 5)
        b = rand_form(n)
        o = rand_vec(n)
        ys = [rand_vec(n) for _ in range(RNG.randint(0, n - 3))]
        x, z = rand_vec(n), rand_vec(n)
        if not admissible(b, o, ys + [x, z]):
            continue
        U = [o] + ys
        r = residual(b, ortho(b, U), x)
        bad["L1"] += t_of(b, U + [z], x) != t_of(b, U, x) * t_of(b, U + [z], r)
        p = residual(b, ortho(b, U), z)
        s1, s2 = t_of(b, U + [r], p), t_of(b, U + [p], r)
        bad["L2"] += not (s1 == s2 == 1 - b(p, r) ** 2 / (b(p, p) * b(r, r)))
        done += 1
    check("Lemma 1: t(x|U') = t(x|U) t(res_U x|U') (400 random configurations)", bad["L1"], 0)
    check("Lemma 2: t(p|U+Kr) = t(r|U+Kp) = 1 - B(p,r)^2/(q(p)q(r)) for p, r in U^perp", bad["L2"], 0)

    bad4 = done = 0
    while done < 400:
        n = RNG.randint(3, 5)
        b = rand_form(n)
        o = rand_vec(n)
        ys = [rand_vec(n) for _ in range(RNG.randint(0, n - 3))]
        x, z = rand_vec(n), rand_vec(n)
        U = [o] + ys
        if rank(U) < len(U) or rank(U + [x]) == len(U):
            continue
        p = residual(b, ortho(b, U), z)
        if rank(U + [x, p]) < len(U) + 2:
            continue
        a, s = t_of(b, U, x), t_of(b, U + [x], p)
        bad4 += t_of(b, U + [p], x) != a * s or rank(U + [p, x]) < len(U) + 2
        done += 1
    check("Lemma 4: a linked triple (U,x,p) gives t(x|U+Kp) = a s and x not in U+Kp (400 triples)", bad4, 0)


# ===========================================================================
# Section 4: the clock f(t) = t depends on the order
# ===========================================================================

def examples():
    o = unit(4, 0)
    x, y, z = vec(1, 1, 0, 0), vec(1, 1, 1, 0), vec(1, 1, 1, 1)
    check("Example 1: (x,y) gives innovations 1/2, 1/3", innovations(dot, o, [x, y]), [Fr(1, 2), Fr(1, 3)])
    check("Example 1: (y,x) gives innovations 2/3, 1/4", innovations(dot, o, [y, x]), [Fr(2, 3), Fr(1, 4)])
    check("Example 1: sums 5/6 and 11/12, D = 1/6 in both orders",
          (sum(innovations(dot, o, [x, y])), sum(innovations(dot, o, [y, x])),
           norm_gram(dot, o, [x, y]), norm_gram(dot, o, [y, x])),
          (Fr(5, 6), Fr(11, 12), Fr(1, 6), Fr(1, 6)))
    h1, g120 = vec(1, 1, 0, 0), vec(1, 1, 1, 1)
    check("Example 2: (h1,g120) gives 1/2, 1/2 and (g120,h1) gives 3/4, 1/3",
          (innovations(dot, o, [h1, g120]), innovations(dot, o, [g120, h1])),
          ([Fr(1, 2), Fr(1, 2)], [Fr(3, 4), Fr(1, 3)]))
    sums, prods = [], set()
    for p in itertools.permutations([x, y, z]):
        t = innovations(dot, o, p)
        sums.append(sum(t))
        prods.add(prod(t))
    check("Example 3: the six orders of x, y, z give sums 13/12, 7/6, 7/6, 7/6, 5/4, 11/9",
          sorted(sums), sorted([Fr(13, 12), Fr(7, 6), Fr(7, 6), Fr(7, 6), Fr(5, 4), Fr(11, 9)]))
    check("Example 3: the product of the innovations is 1/24 = D in all six orders",
          (prods, norm_gram(dot, o, [x, y, z])), ({Fr(1, 24)}, Fr(1, 24)))


# ===========================================================================
# Section 5: Theorem A
# ===========================================================================

def theorem_a():
    bad = [0, 0, 0]
    done = 0
    while done < 400:
        n = RNG.randint(2, 5)
        b = rand_form(n)
        o = rand_vec(n)
        ys = [rand_vec(n) for _ in range(RNG.randint(0, n - 2))]
        x = rand_vec(n)
        if not admissible(b, o, ys + [x]):
            continue
        r = residual(b, ortho(b, [o] + ys), x)
        a = innovations(b, o, ys + [x])[-1]
        bad[0] += innovations(b, o, ys + [x, r])[-2:] != [a, 0]
        bad[1] += innovations(b, o, ys + [r, x])[-2:] != [1, 0]
        bad[2] += not (admissible(b, o, ys + [r]) and rank([o] + ys + [x]) == rank([o] + ys + [x, r])
                       and innovations(b, o, ys + [r])[-1] == 1)
        done += 1
    check("Theorem A, (2) implies (4): (y,x,r) ends with innovations (a,0) (400 cases)", bad[0], 0)
    check("Theorem A, (2) implies (4): (y,r,x) ends with innovations (1,0)", bad[1], 0)
    check("Theorem A, (3) implies (4): (y,r) is admissible, spans W_n(y,x) and ends with 1", bad[2], 0)

    o = unit(3, 0)
    box = [vec(*v) for v in itertools.product((-1, 0, 1), repeat=3) if any(v)]
    count = bad = 0
    for k in (1, 2, 3):
        for xs in itertools.product(box, repeat=k):
            t = innovations(dot, o, xs)
            bad += sum(1 for s in t if s != 0) != rank([o] + list(xs)) - 1
            count += 1
    check("Theorem A formula: #{i: t_i != 0} = dim W_n - 1 for all %d lists of length 1 to 3 "
          "from {-1,0,1}^3 in Q^3" % count, bad, 0)

    # Remark A.1: rescaled repeats of the seed and of earlier vectors change nothing
    f = odd_v(3)
    bad = done = 0
    while done < 200:
        x, z = rand_vec(3, 4), rand_vec(3, 4)
        if not admissible(dot, o, [x, z]):
            continue
        want = sum(map(f, innovations(dot, o, [x, z])))
        xs = [x, z, scale(Fr(RNG.randint(1, 5), 2), x), scale(Fr(-RNG.randint(1, 5), 3), z), o]
        for p in itertools.permutations(xs):
            bad += sum(map(f, innovations(dot, o, p))) != want
        done += 1
    check("Remark A.1: the clock of B4 has the same total in all 120 orders of x, z, two rescaled repeats "
          "and the seed (200 cases)", bad, 0)

    # unknown clock f, one equation per swap of a pair, dependent pairs included
    dims = []
    for n, R in ((2, 4), (3, 2)):
        o = unit(n, 0)
        vs = primitive_box(n, R)
        U = Unknowns()
        for x, y in itertools.product(vs, repeat=2):
            t1, t2 = innovations(dot, o, [x, y]), innovations(dot, o, [y, x])
            U.equation([(t, 1) for t in t1] + [(t, -1) for t in t2])
        dims.append(U.solution_dim(1000003))
    check("Theorem A in a box: the swap equations of all pairs from {-4..4}^2 in Q^2 and from "
          "{-2..2}^3 in Q^3 leave only f constant on the attained values (dimension 1, mod 1000003)",
          dims, [1, 1])


# ===========================================================================
# Section 6: Theorem B1 and Corollary B2
# ===========================================================================

def theorem_b1():
    bad = [0, 0]
    done = 0
    while done < 400:
        n = RNG.randint(3, 5)
        b = rand_form(n)
        o = rand_vec(n)
        ys = [rand_vec(n) for _ in range(RNG.randint(0, n - 3))]
        x, z = rand_vec(n), rand_vec(n)
        if not admissible(b, o, ys + [x, z]):
            continue
        U = [o] + ys
        r = residual(b, ortho(b, U), x)
        p = residual(b, ortho(b, U), z)
        a, bb = t_of(b, U, x), t_of(b, U, z)
        s = t_of(b, U + [r], p)
        bad[0] += not (innovations(b, o, ys + [x, z])[-2:] == [a, bb * s]
                       and innovations(b, o, ys + [z, x])[-2:] == [bb, a * s])
        bad[1] += not (admissible(b, o, ys + [x, p]) and innovations(b, o, ys + [x, p])[-2:] == [a, s]
                       and admissible(b, o, ys + [z, r]) and innovations(b, o, ys + [z, r])[-2:] == [bb, s])
        done += 1
    check("Theorem B1: (y,x,z) ends with (a, bs) and (y,z,x) with (b, as) (400 cases)", bad[0], 0)
    check("Theorem B1: (U,x,p) and (U,z,r) are linked with pairs (a,s) and (b,s)", bad[1], 0)

    # swap equations versus linked equations on admissible pairs in a box of Q^3
    o = unit(3, 0)
    vs = primitive_box(3, 3)
    swap, link = Unknowns(), Unknowns()
    for i, x in enumerate(vs):
        for y in vs[i + 1:]:
            if rank([o, x, y]) < 3:
                continue
            t1, t2 = innovations(dot, o, [x, y]), innovations(dot, o, [y, x])
            swap.equation([(t1[0], 1), (t1[1], 1), (t2[0], -1), (t2[1], -1)])
            if t2[0] == 1 or t1[0] == 1:           # y or x orthogonal to o: a linked pair
                link.equation([(t1[0], 1), (t1[1], 1), (t2[0], -1), (t2[1], -1)])
    for t in swap.idx:
        link.ix(t)
    check("Theorem B1 in a box: on admissible pairs from {-3..3}^3, the swap equations and the "
          "linked equations among them have the same solutions (dimensions, mod 1000003)",
          (len(swap.idx), swap.solution_dim(1000003), link.solution_dim(1000003)), (197, 15, 15))

    bad = done = 0
    while done < 150:
        n = RNG.randint(3, 5)
        b = rand_form(n)
        o = rand_vec(n)
        xs = [rand_vec(n) for _ in range(RNG.randint(1, n - 1))]
        if not admissible(b, o, xs):
            continue
        D = norm_gram(b, o, xs)
        want = 5 * len(xs) + 3 * val(2, D) - val(5, D)
        for p in itertools.permutations(xs):
            bad += sum(5 + 3 * val(2, t) - val(5, t) for t in innovations(b, o, p)) != want
        done += 1
    check("Corollary B2: f = 5 + 3 v_2 - v_5 gives T = 5n + 3 v_2(D) - v_5(D) in every order "
          "(150 admissible lists)", bad, 0)


# ===========================================================================
# Section 7: exotic clocks, Examples B4 and B5
# ===========================================================================

def odd_v(p):
    return lambda t: 1 if t != 0 and val(p, t) % 2 else 0


def example_b4():
    bad = 0
    for u in range(-60, 61):
        for v in range(-60, 61):
            if u or v:
                bad += val(3, u * u + v * v) % 2
    check("Lemma B4.1: v_3(u^2+v^2) is even for all (u,v) in [-60,60]^2 except 0", bad, 0)

    o = unit(3, 0)
    f = odd_v(3)
    box = [vec(*v) for v in itertools.product(range(-2, 3), repeat=3) if any(v)]
    bad = pairs = 0
    for x, y in itertools.permutations(box, 2):
        if rank([o, x, y]) < 3:
            continue
        cnt = sum(val(3, dot(w, w)) % 2 for w in (x, y))
        t1, t2 = innovations(dot, o, [x, y]), innovations(dot, o, [y, x])
        bad += not (sum(map(f, t1)) == sum(map(f, t2)) == cnt)
        pairs += 1
    check("Example B4: T = #{i: v_3 q(x_i) odd} in both orders for all %d ordered admissible pairs "
          "from {-2..2}^3" % pairs, bad, 0)
    bad = done = 0
    while done < 3000:
        xs = [rand_vec(3, 9) for _ in range(RNG.randint(1, 2))]
        if not admissible(dot, o, xs):
            continue
        cnt = sum(val(3, dot(w, w)) % 2 for w in xs)
        bad += sum(map(f, innovations(dot, o, xs))) != cnt
        done += 1
    check("Example B4: the same on 3000 random admissible lists from {-9..9}^3", bad, 0)

    L1 = [vec(1, 1, 1), vec(1, 1, -1)]
    L2 = [vec(0, 1, 0), vec(2, 1, 2)]
    t1, t2 = innovations(dot, o, L1), innovations(dot, o, L2)
    check("Example B4: L1 has innovations (2/3, 2/3), L2 has (1, 4/9)", (t1, t2),
          ([Fr(2, 3), Fr(2, 3)], [Fr(1), Fr(4, 9)]))
    check("Example B4: D(L1) = D(L2) = 4/9 while T(L1) = 2 and T(L2) = 0",
          (norm_gram(dot, o, L1), norm_gram(dot, o, L2), sum(map(f, t1)), sum(map(f, t2))),
          (Fr(4, 9), Fr(4, 9), 2, 0))
    chi = lambda t: f(t) - f(Fr(1))
    check("Example B4: chi(2/3) + chi(2/3) = 2 but chi(4/9) = 0",
          (chi(Fr(2, 3)) + chi(Fr(2, 3)), chi(Fr(4, 9))), (2, 0))
    x = vec(1, 1, 1)
    t = innovations(dot, o, [x, x])
    check("Example B4 needs admissible lists: (x,x) with x = (1,1,1) has innovations (2/3, 0), "
          "T = 1, count 2", (t, sum(map(f, t)), 2 * (val(3, dot(x, x)) % 2)), ([Fr(2, 3), Fr(0)], 1, 2))
    o2, x, y = vec(1, 1, 0), vec(1, 0, 1), vec(1, 0, 0)
    t1, t2 = innovations(dot, o2, [x, y]), innovations(dot, o2, [y, x])
    check("Example B4 needs the seed e_0: seed (1,1,0), lists ((1,0,1),(1,0,0)) and reversed give "
          "innovations (3/4,1/3) and (1/2,1/2), T = 2 and 0",
          (t1, t2, sum(map(f, t1)), sum(map(f, t2))),
          ([Fr(3, 4), Fr(1, 3)], [Fr(1, 2), Fr(1, 2)], 2, 0))

    # Remark B4.2: the same works with any prime p = 3 mod 4, here p = 7
    f7 = odd_v(7)
    bad = done = 0
    while done < 2000:
        xs = [rand_vec(3, 9) for _ in range(RNG.randint(1, 2))]
        if not admissible(dot, o, xs):
            continue
        cnt = sum(val(7, dot(w, w)) % 2 for w in xs)
        for p in itertools.permutations(xs):
            bad += sum(map(f7, innovations(dot, o, p))) != cnt
        done += 1
    check("Remark B4.2: with p = 7, T = #{i: v_7 q(x_i) odd} in every order (2000 admissible lists)", bad, 0)


def example_b5():
    r2 = R2(0, 1)

    def f(t):
        return 1 if not t == 0 and t.conj().sign() < 0 else 0

    small = [R2(a, c) for a in (-1, 0, 1, 2) for c in (-1, 0, 1)]
    for n in (3, 4, 5):
        b = diag_form((R2(1),) + (r2,) * (n - 1))
        o = tuple(R2(1 if i == 0 else 0) for i in range(n))
        bad_range = bad = tested = 0
        while tested < 80:
            xs = [tuple(RNG.choice(small) for _ in range(n)) for _ in range(RNG.randint(1, n - 1))]
            if any(all(c == 0 for c in x) for x in xs):
                continue
            t = innovations(b, o, xs)
            if any(s == 0 for s in t):
                continue
            tested += 1
            bad_range += not all(s.sign() > 0 and (1 - s).sign() >= 0 for s in t)
            cnt = sum(1 for x in xs if b(x, x).conj().sign() > 0)
            for p in itertools.permutations(xs):
                bad += sum(map(f, innovations(b, o, p))) != cnt
        check("Example B5, N = %d: innovations lie in (0,1] for the order of R (80 admissible lists)" % n,
              bad_range, 0)
        check("Example B5, N = %d: T = #{i: sigma q(x_i) > 0} in every order" % n, bad, 0)
        e = [tuple(R2(1 if i == j else 0) for i in range(n)) for j in range(n)]

        def comb(*cs):
            return tuple(sum((c * v[i] for c, v in cs), R2(0)) for i in range(n))
        L1 = [comb((2, e[0]), (1, e[1])), comb((2, e[0]), (1, e[2]))]
        L2 = [e[2], comb((2 * r2, e[0]), (1, e[1]), (2 * r2, e[2]))]
        t1, t2 = innovations(b, o, L1), innovations(b, o, L2)
        a = r2 / (4 + r2)
        check("Example B5, N = %d: L1 has innovations (a, a), a = sqrt2/(4+sqrt2); "
              "L2 has (1, a^2), a^2 = 1/(9+4 sqrt2)" % n,
              (t1 == [a, a], t2 == [R2(1), a * a], a * a == 1 / (9 + 4 * r2)), (True, True, True))
        check("Example B5, N = %d: D(L1) = D(L2) = a^2 while T(L1) = 2 and T(L2) = 0" % n,
              (norm_gram(b, o, L1) == a * a, norm_gram(b, o, L2) == a * a,
               sum(map(f, t1)), sum(map(f, t2))), (True, True, 2, 0))
    a = r2 / (4 + r2)
    check("Example B5: chi(a) + chi(a) = 2 but chi(a^2) = 0", (2 * f(a) - 2 * f(R2(1)), f(a * a) - f(R2(1))), (2, 0))


# ===========================================================================
# Section 8: Euclidean fields
# ===========================================================================

def theorem_b6():
    bad = 0
    for _ in range(300):
        n = RNG.randint(3, 5)
        g = tuple(Fr(RNG.randint(1, 5)) for _ in range(n))
        b = diag_form(g)
        o = unit(n, 0)
        lam = Fr(RNG.randint(0, 6), RNG.randint(1, 4))
        alpha = Fr(RNG.randint(0, 6), RNG.randint(1, 4))
        r, p0 = unit(n, 1), unit(n, 2)
        x = add(scale(lam, o), r)
        p = add(scale(alpha, r), p0)
        a = b(r, r) / (lam * lam * b(o, o) + b(r, r))
        s = b(p0, p0) / (alpha * alpha * b(r, r) + b(p0, p0))
        bad += not (admissible(b, o, [x, p]) and innovations(b, o, [x, p]) == [a, s]
                    and innovations(b, o, [p, x]) == [1, a * s])
    check("Theorem B6: (Ko, lambda o + r, alpha r + p0) is linked with the pair (a, s) of the proof "
          "(300 cases, rational lambda and alpha)", bad, 0)


# ===========================================================================
# Section 9: quaternion algebras and rational spaces
# ===========================================================================

def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def four_space():
    bad = 0
    for v in itertools.product(range(-8, 9), repeat=4):
        g = 0
        for c in v:
            g = gcd(g, c)
        if g == 1:
            bad += val(2, sum(c * c for c in v)) > 2
    check("Proposition B8: v_2(a^2+b^2+c^2+d^2) <= 2 for every primitive integer vector in [-8,8]^4", bad, 0)

    o = unit(4, 0)
    box = [vec(*v) for v in itertools.product((-2, -1, 0, 1, 2), repeat=4) if any(v)]
    bad_id = bad_class = cases = 0
    for _ in range(2000):
        ys = RNG.sample(box, RNG.randint(0, 2))
        x = RNG.choice(box)
        if not admissible(dot, o, ys + [x]):
            continue
        cases += 1
        U = ortho(dot, [o] + ys)
        r = residual(dot, U, x)
        w = tuple(xi - ri for xi, ri in zip(x, r))
        t = dot(r, r) / dot(x, x)
        rbar = (r[0], -r[1], -r[2], -r[3])
        gam = tuple(c / dot(r, r) for c in qmul(w, rbar))
        one_g = (1 + gam[0],) + gam[1:]
        bad_id += not (gam[0] == 0 and dot(one_g, one_g) == 1 / t)
        c = 1 / t - 1
        bad_class += not three_squares(c.numerator * c.denominator)
    check("Lemma B8.1: with seed 1, 1/t = N(1 + gamma) for a pure quaternion gamma (%d cases)" % cases, bad_id, 0)
    check("Lemma B8.1: 1/t - 1 is a sum of three rational squares in the same cases", bad_class, 0)

    bad = fam = 0
    least = 0
    while fam < 400:
        o = rand_vec(4, 3)
        xs = [rand_vec(4, 5) for _ in range(RNG.randint(1, 3))]
        if not admissible(dot, o, xs):
            continue
        fam += 1
        D = norm_gram(dot, o, xs)
        for p in itertools.permutations(xs):
            t = innovations(dot, o, p)
            least = min(least, min(val(2, s) for s in t))
            bad += sum(2 + val(2, s) for s in t) != 2 * len(xs) + val(2, D)
    check("Proposition B8: random seeds in Q^4, T = 2n + v_2(D) in every order (400 admissible lists)", bad, 0)
    check("Proposition B8: least v_2(t) over these lists is -2", least, -2)
    o = unit(4, 0)
    ticks = [2 + val(2, innovations(dot, o, [v])[0]) for v in (vec(1, 1, 1, 1), vec(0, 1, 0, 0))]
    check("Proposition B8: (1,1,1,1) gives t = 3/4 and 0 ticks, e_1 gives 2 ticks",
          (innovations(dot, o, [vec(1, 1, 1, 1)]), ticks), ([Fr(3, 4)], [0, 2]))
    e1 = unit(4, 1)
    t = innovations(dot, o, [e1, e1])
    check("Proposition B8 needs admissible lists: (e_1, e_1) has innovations (1, 0), T = 2, D = 0",
          (t, sum(0 if s == 0 else 2 + val(2, s) for s in t), norm_gram(dot, o, [e1, e1])),
          ([Fr(1), Fr(0)], 2, Fr(0)))
    t = innovations(dot, unit(5, 0), [vec(7, 2, 1, 1, 1)])
    check("Proposition B8 is special to Q^4: in Q^5, x = (7,2,1,1,1) has t = 1/8, v_2 = -3", (t, val(2, t[0])),
          ([Fr(1, 8)], -3))

    primes = [p for p in range(2, 2000) if all(p % d for d in range(2, isqrt(p) + 1))]
    check("Remark B7: a prime p < 2000 is a sum of three squares exactly when p != 7 mod 8 (%d primes)"
          % len(primes), sum(three_squares(p) != (p % 8 != 7) for p in primes), 0)
    check("Remark B7: for every prime p < 2000, p or 2p is a sum of three squares",
          sum(not (three_squares(p) or three_squares(2 * p)) for p in primes), 0)


def minus(x, y):
    return add(x, scale(Fr(-1), y))


def qinv(x):
    n = dot(x, x)
    return (x[0] / n, -x[1] / n, -x[2] / n, -x[3] / n)


def formal(terms):
    """an element of the free abelian group on the values t, as a dict"""
    c = {}
    for t, k in terms:
        c[t] = c.get(t, 0) + k
    return {t: k for t, k in c.items() if k}


def swap_relation(b, u, x, z):
    """[t_1] + [t_2] for the list (x, z) with seed u, minus the same for (z, x)"""
    t1, t2 = innovations(b, u, [x, z]), innovations(b, u, [z, x])
    return [(t1[0], 1), (t1[1], 1), (t2[0], -1), (t2[1], -1)]


def triangle(b, y, y1, y2, move=lambda u, v: (u, v)):
    """The six swap relations of step 2 of the proof of Theorem B10 for the
    triangle (y, y1, y2), with signs.  move may carry a seed u and a vector v
    to another seed by a similitude."""
    out = []
    for z, z1, third, sign in ((y, y1, y2, 1), (y1, y2, y, 1), (y, y2, y1, -1)):
        u, v = minus(z, z1), minus(z, third)
        seed, v0 = move(u, v)
        for w, k in ((z, -sign), (z1, sign)):
            out += [(t, k * m) for t, m in swap_relation(b, seed, v0, move(u, w)[1])]
    return out


def cocycle(b, y, y1):
    """[t(y | Kx)] - [t(y1 | Kx)] with x = y - y1"""
    x = minus(y, y1)
    return [(t_of(b, [x], y), 1), (t_of(b, [x], y1), -1)]


def theorem_b10():
    bad = done = 0
    while done < 200:
        n = RNG.randint(3, 5)
        b = rand_form(n)
        y, y1, y2 = rand_vec(n), rand_vec(n), rand_vec(n)
        if rank([y, y1, y2]) < 3:
            continue
        want = cocycle(b, y, y1) + cocycle(b, y1, y2) + [(t, -k) for t, k in cocycle(b, y, y2)]
        bad += formal(triangle(b, y, y1, y2)) != formal(want)
        done += 1
    check("Theorem B10, step 2: c(y,y') + c(y',y'') - c(y,y'') is the signed sum of six swap relations "
          "(200 triples, random forms, Q^3 to Q^5)", bad, 0)

    # For t1, t2, t1 t2 in S the relation [t1] + [t2] - [t1 t2] - [1] is written as a signed sum of
    # 36 swap relations for the seed e_0 of Q^4, following the proof.
    one = unit(4, 0)

    def to_one(u, v):                          # right multiplication by u^(-1) carries the seed u to 1
        return one, qmul(v, qinv(u))

    def pair_for(t):                           # orthogonal split y = w + r with q(r)/q(y) = t, w != 0
        c = 1 / t - 1
        m = three_squares_rep(c.numerator * c.denominator)
        r = vec(0, *[Fr(x, c.denominator) for x in m])
        g = rand_vec(4)
        return qmul(add(scale(c, one), r), g), qmul(r, g)

    values = [Fr(v, u) for u in range(2, 16) for v in range(1, u)
              if gcd(u, v) == 1 and legendre_three((u - v) * v)]
    bad = done = 0
    while done < 40:
        t1, t2 = (RNG.choice(values), RNG.choice(values)) if done else (Fr(2, 3), Fr(2, 3))
        c = 1 / (t1 * t2) - 1
        if not legendre_three(c.numerator * c.denominator):
            continue
        y3, r3 = pair_for(t1 * t2)
        path, norm = [], dot(y3, y3)
        for t in (t1, t2):
            y, r = pair_for(t)
            g = rational_four_squares(norm / dot(y, y))
            path += [qmul(g, y), qmul(g, r)]
            norm = norm * t
        path += [r3, y3]
        w = rand_vec(4)
        edges = [(path[i], path[(i + 1) % 6]) for i in range(6)]
        if any(rank([y, y1, w]) < 3 for y, y1 in edges):
            continue
        total = [term for y, y1 in edges for term in triangle(dot, y, y1, w, to_one)]
        bad += formal(total) != formal([(t1, 1), (t2, 1), (t1 * t2, -1), (Fr(1), -1)])
        done += 1
    check("Theorem B10 in Q^4: f(t1) + f(t2) = f(t1 t2) + f(1) is a signed sum of 36 swap relations "
          "with seed e_0 (40 pairs, the first is t1 = t2 = 2/3)", bad, 0)


def rational_spaces():
    primes = [p for p in range(2, 2000) if all(p % d for d in range(2, isqrt(p) + 1))]
    check("Lemma B9.1: for every prime p < 2000, p - 1 or 2p - 1 is a sum of three squares",
          sum(not (three_squares(p - 1) or three_squares(2 * p - 1)) for p in primes), 0)
    o5 = unit(5, 0)
    bad = 0
    for _ in range(200):
        a = Fr(RNG.randint(1, 60), RNG.randint(61, 120))
        w = rational_four_squares(1 / (1 / a - 1))
        x = vec(1, *w)
        bad += innovations(dot, o5, [x])[0] != a
    check("Proposition B9: in Q^5 every rational a in (0,1) is an innovation t(o + r | Ko) (200 values)", bad, 0)
    bad = 0
    for k in range(240):
        a = Fr(1) if k % 12 == 0 else Fr(RNG.randint(1, 60), RNG.randint(61, 120))
        if a == 1:
            r, lam = unit(4, 0), Fr(0)
        else:
            r, lam = rational_four_squares(1 / (1 / a - 1)), Fr(1)
        if k % 12 == 6:
            s, p = Fr(1), qmul(r, unit(4, 1))
        else:
            mu = (Fr(0),) + tuple(Fr(RNG.randint(-6, 6), RNG.randint(1, 5)) for _ in range(3))
            c = dot(mu, mu)
            if c == 0:
                mu, c = unit(4, 2), Fr(1)
            s = 1 / (1 + c)
            p = add(r, scale(1 / c, qmul(r, mu)))
        x5, p5 = (lam,) + tuple(r), (Fr(0),) + tuple(p)
        bad += not (admissible(dot, o5, [x5, p5]) and innovations(dot, o5, [x5, p5]) == [a, s]
                    and innovations(dot, o5, [p5, x5]) == [1, a * s])
    check("Proposition B9: in Q^5 the pairs (a, 1/(1+c)) with c a sum of three rational squares are linked, "
          "with p = r + r mu / c (240 pairs)", bad, 0)


def squarefree(n):
    d = 2
    while d * d <= n:
        while n % (d * d) == 0:
            n //= d * d
        d += 1
    return n


def prime_set(n):
    s, p = set(), 2
    while p * p <= n:
        while n % p == 0:
            s.add(p)
            n //= p
        p += 1
    if n > 1:
        s.add(n)
    return s


def cross(x, y):
    return (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])


def linked_law_box():
    """The linked law on a box of values in Q^4, solved for an unknown clock
    without the proof of Theorem B10.  A reciprocal 1/t = u/v is stored as the
    pair (u, v).  Lemma B8.2: for orthogonal nonzero integer vectors
    A, B in Z^3, every pair (a, s) with 1/a - 1 in q(A) Q^2 and 1/s - 1 in
    q(B) Q^2 is linked."""
    R, H1, H2, H = 12, 2000, 6000, 300
    vs = [v for v in itertools.product(range(-R, R + 1), repeat=3)
          if any(v) and next(c for c in v if c) > 0 and gcd(gcd(v[0], v[1]), v[2]) == 1]
    norm_class = {v: squarefree(sum(c * c for c in v)) for v in vs}
    witness = {}
    for A in vs:
        if not A[0] >= A[1] >= A[2] >= 0:
            continue
        for B in vs:
            if A[0] * B[0] + A[1] * B[1] + A[2] * B[2] == 0:
                witness.setdefault((norm_class[A], norm_class[B]), (A, B))
                witness.setdefault((norm_class[B], norm_class[A]), (B, A))

    def three(n):
        while n % 4 == 0:
            n //= 4
        return n % 8 != 7
    recips = [(u, v) for u in range(2, H1 + 1) for v in range(1, min(u, H1 // u + 1))
              if gcd(u, v) == 1 and three((u - v) * v)]
    by_class = {}
    for u, v in recips:
        by_class.setdefault(squarefree((u - v) * v), []).append((u, v))
    rel = set()
    for (A, B) in witness:
        for u, v in by_class.get(A, ()):
            for s, t in by_class.get(B, ()):
                g, h = gcd(u, t), gcd(s, v)
                pu, pv = (u // g) * (s // h), (v // h) * (t // g)
                if pu * pv <= H2:
                    rel.add(((u, v), (s, t), (pu, pv)))

    # verify a sample of the relations with explicit vectors in Q^4, seed e_0
    o = unit(4, 0)
    sample = sorted(rel)[::max(1, len(rel) // 300)]
    bad = 0
    for (u, v), (s, t), (pu, pv) in sample:
        A, B = None, None
        for (cA, cB), (wa, wb) in witness.items():
            if cA == squarefree((u - v) * v) and cB == squarefree((s - t) * t):
                A, B = wa, wb
                break
        a_, s_ = Fr(v, u), Fr(t, s)
        qa, qb = sum(c * c for c in A), sum(c * c for c in B)
        k = rat_sqrt((1 / a_ - 1) / qa)
        c = rat_sqrt((1 / s_ - 1) / qb)
        rr = cross(A, B)
        vv = cross(A, rr)
        r4 = vec(0, *rr)
        x = add(scale(k, vec(0, *vv)), r4)
        p = add(r4, scale(1 / c, vec(0, *A)))
        U = [o, vec(0, *vv)]
        ok = (k is not None and c is not None and rank(U + [x, p]) == 4
              and t_of(dot, U, x) == a_ and t_of(dot, U + [x], p) == s_
              and t_of(dot, U + [p], x) == a_ * s_ and Fr(pv, pu) == a_ * s_)
        bad += not ok
    check("Lemma B8.2: %d sampled relations of the Q^4 box are linked pairs, verified with explicit "
          "vectors" % len(sample), bad, 0)

    ht = lambda c: (c[0] * c[1], c)
    small = sorted({c for c in recips if c[0] * c[1] <= H}, key=ht)
    nums = sorted(set(small) | {c for r in rel for c in r}, key=ht)
    idx = {c: i for i, c in enumerate(nums)}
    rows = []
    for r in sorted(rel):
        row = {}
        for c, e in zip(r, (1, 1, -1)):
            row[idx[c]] = row.get(idx[c], 0) + e
        rows.append(row)
    k = len(small)
    ps = sorted(set().union(*[prime_set(u * v) for u, v in small]))
    vrows = [{i: val(p, Fr(u, v)) for i, p in enumerate(ps) if val(p, Fr(u, v))} for u, v in small]
    got = []
    for P in (2, 3, 0):
        piv = echelon(rows, P)
        got.append((k - sum(1 for t in piv if t < k), len(echelon(vrows, P))))
    check("Linked law in Q^4: on the %d values t != 1 of height <= %d, the %d linked relations of the "
          "box among %d values leave exactly the restrictions of characters (dimensions over GF(2), GF(3), Q)"
          % (k, H, len(rows), len(nums)), (k, len(ps), got), (546, 60, [(60, 60)] * 3))


# ===========================================================================
# Section 10: Theorem C
# ===========================================================================

def theorem_c():
    bad = [0, 0, 0, 0]
    fam = 0
    while fam < 1000:
        n = RNG.randint(1, 4)
        b = rand_form(n + 1)
        o = rand_vec(n + 1)
        xs = [rand_vec(n + 1) for _ in range(n)]
        if not admissible(b, o, xs):
            continue
        fam += 1
        t = innovations(b, o, xs)
        D, T = norm_gram(b, o, xs), sum(t)
        bad[0] += not T <= n - 1 + D
        bad[1] += (T == n - 1 + D) != (sum(1 for s in t if s != 1) <= 1)
        bad[2] += not (T / n) ** n >= D
        bad[3] += ((T / n) ** n == D) != (len(set(t)) == 1)
    check("Theorem C1: T <= n - 1 + D on 1000 random admissible lists", bad[0], 0)
    check("Theorem C1: equality exactly when at most one t_i != 1", bad[1], 0)
    check("Theorem C2: D <= (T/n)^n on the same lists", bad[2], 0)
    check("Theorem C2: equality exactly when all t_i are equal", bad[3], 0)
    bad = dep = 0
    while dep < 300:
        n = RNG.randint(2, 4)
        b = rand_form(n)
        o = rand_vec(n)
        xs = [rand_vec(n, 1) for _ in range(RNG.randint(1, 5))]
        if admissible(b, o, xs):
            continue
        dep += 1
        t = innovations(b, o, xs)
        bad += not (sum(t) <= len(xs) - 1 + norm_gram(b, o, xs) == len(xs) - 1)
    check("Theorem C1 on 300 random dependent lists (there D = 0)", bad, 0)
    bad = 0
    for _ in range(200):
        n = RNG.randint(1, 4)
        g = tuple(Fr(RNG.randint(1, 4)) for _ in range(n + 1))
        b = diag_form(g)
        o = unit(n + 1, 0)
        lams = [Fr(RNG.randint(0, 5), RNG.randint(1, 3)) for _ in range(n)]
        xs = [add(scale(l, o), unit(n + 1, i + 1)) for i, l in enumerate(lams)]
        want = [g[i + 1] / (l * l * g[0] + g[i + 1]) for i, l in enumerate(lams)]
        for p in itertools.permutations(range(n)):
            bad += innovations(b, o, [xs[i] for i in p]) != [want[i] for i in p]
    check("Theorem C3: x_i = lambda_i o + e_i has t_i = q(e_i)/(lambda_i^2 q(o) + q(e_i)) in every order "
          "(200 families)", bad, 0)
    got = []
    for n in range(1, 6):
        o = unit(n + 1, 0)
        xs = [add(o, unit(n + 1, i + 1)) for i in range(n)]
        t = innovations(dot, o, xs)
        D = norm_gram(dot, o, xs)
        got.append((t == [Fr(1, 2)] * n, (sum(t) / n) ** n == D))
    check("Theorem C3: x_i = e_0 + e_i gives t_i = 1/2 and attains D = (T/n)^n for n = 1..5", got, [(True, True)] * 5)
    got = []
    for n in range(1, 6):
        o = unit(n + 1, 0)
        xs = [add(scale(Fr(3), o), unit(n + 1, 1))] + [unit(n + 1, i + 1) for i in range(1, n)]
        t = innovations(dot, o, xs)
        got.append(sum(t) == n - 1 + norm_gram(dot, o, xs))
    check("Theorem C3: (3 o + e_1, e_2, ..., e_n) attains T = n - 1 + D for n = 1..5", got, [True] * 5)


def main():
    lemmas()
    examples()
    theorem_a()
    theorem_b1()
    example_b4()
    example_b5()
    theorem_b6()
    four_space()
    theorem_b10()
    rational_spaces()
    linked_law_box()
    theorem_c()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
