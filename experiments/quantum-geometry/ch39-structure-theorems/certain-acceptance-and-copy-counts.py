#!/usr/bin/env python3
"""Finite checks for effects on K copies that accept one pure state with certainty.

Most checks use integers, Fractions and Gaussian rationals.  Bounds on numbers
such as c and K_F use interval arithmetic on integers with outward rounding.
The few checks in ordinary floating point say so in their label.  Random samples
come from a generator with a fixed seed.  The statements and the proofs are in
certain-acceptance-and-copy-counts.md.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/certain-acceptance-and-copy-counts.py
"""
import math
import random
import sys
from bisect import bisect_right
from fractions import Fraction as Q
from itertools import permutations, product
from operator import mul

CHECKS = 0
FAILURES = 0
RND = random.Random(20261224)


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


class Bad(list):
    """Collects the first few exceptions to a statement; [] means none."""

    def test(self, ok, case):
        if not ok and len(self) < 3:
            self.append(case)


# --------------------------------------------------------------------------
# Gaussian rationals, vectors and Hermitian matrices
# --------------------------------------------------------------------------

class C:
    """a + bi with rational a, b"""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = a, b

    def __add__(self, o):
        return C(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return C(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        return C(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b

    def conj(self):
        return C(self.a, -self.b)

    def scale(self, r):
        return C(self.a * r, self.b * r)

    def sq(self):
        return self.a * self.a + self.b * self.b

    def __repr__(self):
        return "(%s%+si)" % (self.a, self.b)


ZERO, ONE, IMAG = C(0), C(1), C(0, 1)


def vec(*xs):
    return [x if isinstance(x, C) else C(x) for x in xs]


def inner(x, y):
    """antilinear in x"""
    a = b = 0
    for p, q in zip(x, y):
        a += p.a * q.a + p.b * q.b
        b += p.a * q.b - p.b * q.a
    return C(a, b)


def norm2(x):
    return sum(p.sq() for p in x)


def kron(x, y):
    return [p * q for p in x for q in y]


def power(u, k):
    r = [ONE]
    for _ in range(k):
        r = kron(r, u)
    return r


def axpy(x, c, y):
    """x + c y"""
    return [p + c * q for p, q in zip(x, y)]


def random_vector(d, size=4):
    while True:
        v = [C(RND.randint(-size, size), RND.randint(-size, size)) for _ in range(d)]
        if norm2(v):
            return v


def project_out(z, w):
    """component of z orthogonal to w"""
    c = inner(w, z).scale(Q(-1, norm2(w)))
    return axpy(z, c, w)


def outer(x, scale=1):
    return [[(p * q.conj()).scale(scale) for q in x] for p in x]


def identity(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def madd(a, b, s=1):
    return [[p + q.scale(s) for p, q in zip(r, t)] for r, t in zip(a, b)]


def mkron(a, b):
    return [[p * q for p in r for q in t] for r in a for t in b]


def apply(m, x):
    return [inner([p.conj() for p in r], x) for r in m]


def value(m, x):
    """<x, m x>, real for Hermitian m"""
    return inner(x, apply(m, x)).a


def trace_product(a, b):
    return sum((a[i][j] * b[j][i]).a for i in range(len(a)) for j in range(len(a)))


def is_psd(m):
    """exact test for a Hermitian matrix by symmetric elimination"""
    m = [list(r) for r in m]
    n = len(m)
    for k in range(n):
        p = m[k][k].a
        if p < 0:
            return False
        if p == 0:
            if any(m[i][k].sq() for i in range(k, n)):
                return False
            continue
        for i in range(k + 1, n):
            if m[i][k].sq():
                f = m[i][k].scale(Q(1) / p)
                for j in range(k + 1, n):
                    if m[k][j].sq():
                        m[i][j] = m[i][j] - f * m[k][j]
    return True


def rank(rows):
    """rank of a rational matrix"""
    a = [[Q(x) for x in r] for r in rows]
    r = 0
    for c in range(len(a[0])):
        p = next((i for i in range(r, len(a)) if a[i][c]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        for i in range(r + 1, len(a)):
            if a[i][c]:
                f = a[i][c] / a[r][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def symmetrize(x, d, k):
    """projection to the symmetric subspace"""
    idx = list(product(range(d), repeat=k))
    pos = {t: i for i, t in enumerate(idx)}
    out = [ZERO] * len(x)
    perms = list(permutations(range(k)))
    for i, t in enumerate(idx):
        s = ZERO
        for p in perms:
            s = s + x[pos[tuple(t[j] for j in p)]]
        out[i] = s.scale(Q(1, len(perms)))
    return out


# --------------------------------------------------------------------------
# Interval arithmetic: integers lo, hi stand for [lo, hi] / 2^BITS
# --------------------------------------------------------------------------

BITS = 130


def set_bits(b):
    global BITS, PI
    BITS = b
    PI = (I(16) * atan_inv(5)) - (I(4) * atan_inv(239))


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, x, y=None):
        if y is not None:
            self.lo, self.hi = x, y
        else:
            x = Q(x)
            n = x.numerator << BITS
            self.lo = n // x.denominator
            self.hi = -((-n) // x.denominator)

    def __add__(self, o):
        return I(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        return I(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o):
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return I(min(p) >> BITS, -((-max(p)) >> BITS))

    def __truediv__(self, o):
        if o.lo <= 0:
            raise ValueError("divisor must be positive")
        n = (self.lo << BITS, self.hi << BITS)
        lo = min(n[0] // o.lo, n[0] // o.hi)
        hi = max(-((-n[1]) // o.lo), -((-n[1]) // o.hi))
        return I(lo, hi)

    def below(self, x):
        """certainly smaller than the rational x"""
        return Q(self.hi, 1 << BITS) < x

    def above(self, x):
        return Q(self.lo, 1 << BITS) > x

    def width(self):
        return Q(self.hi - self.lo, 1 << BITS)

    def text(self, digits):
        """decimals shared by both ends after rounding, or None"""
        a, b = (round(Q(e, 1 << BITS) * 10 ** digits) for e in (self.lo, self.hi))
        if a != b:
            return None
        s = "%0*d" % (digits + 1, a)
        return s[:-digits] + "." + s[-digits:]


def hull(a, b):
    return I(min(a.lo, b.lo), max(a.hi, b.hi))


def atan_inv(n):
    """atan(1/n), alternating series"""
    t, s, k, sign = I(Q(1, n)), I(0), 0, 1
    q = I(Q(1, n * n))
    while t.hi > 1:
        u = t * I(Q(1, 2 * k + 1))
        s = s + u if sign > 0 else s - u
        t, k, sign = t * q, k + 1, -sign
    return I(s.lo - 2, s.hi + 2)


def point(n):
    return I(n, n)


def series(x, first, step):
    """sum of first * (-x^2)^k / ((step)(step+1)(step+3)...) for 0 <= x < 2;
    the terms decrease from the second on, so the remainder is below the next term"""
    q = x * x
    t, s, k, sign = first, I(0), step, 1
    while t.hi > 1:
        s = s + t if sign > 0 else s - t
        t = t * q * I(Q(1, k * (k + 1)))
        k += 2
        sign = -sign
    return I(s.lo - 2, s.hi + 2)


def sin(x):
    """x inside [0, pi/2]; sine increases there"""
    if x.lo < 0 or x.hi > PI.hi // 2 + 4:
        raise ValueError("sin outside [0, pi/2]")
    a, b = point(x.lo), point(x.hi)
    return hull(series(a, a, 2), series(b, b, 2))


def cos(x):
    if x.lo < 0 or x.hi > PI.hi // 2 + 4:
        raise ValueError("cos outside [0, pi/2]")
    return hull(series(point(x.lo), I(1), 1), series(point(x.hi), I(1), 1))


def atanh2(z):
    """2 atanh(z) for |z| <= 1/3"""
    q, t, s, k = z * z, z, I(0), 1
    while max(abs(t.lo), abs(t.hi)) > 1:
        s = s + t * I(Q(1, k))
        t, k = t * q, k + 2
    return I(2 * s.lo - 6, 2 * s.hi + 6)


def ln_point(n):
    """ln(n / 2^BITS) for an integer n > 0"""
    e = n.bit_length() - 1 - BITS          # 2^e <= x < 2^(e+1)
    x = I(Q(n, 1 << BITS) / Q(2) ** e)
    r = atanh2((x - I(1)) / (x + I(1)))
    return r + I(e) * atanh2(I(Q(1, 3)))


def ln(x):
    return hull(ln_point(x.lo), ln_point(x.hi))


set_bits(BITS)


def G(y):
    """sin^2(pi/(2(1+y))) for an interval y >= 0"""
    r = sin(PI / (I(2) * (I(1) + y)))
    return r * r


def L(y):
    """-ln sin^2(pi/(2(1+y)))"""
    return I(-2) * ln(sin(PI / (I(2) * (I(1) + y))))


def dL(y):
    """(4/pi) psi^2 cot psi with psi = pi/(2(1+y))"""
    psi = PI / (I(2) * (I(1) + y))
    return I(4) * psi * psi * cos(psi) / (PI * sin(psi))


def Gf(F, s):
    return math.sin(math.pi / (2 * (1 + F * s))) ** 2


# --------------------------------------------------------------------------
# Theorem 1
# --------------------------------------------------------------------------

def check_forced_lock():
    psd, bound, strict, pairs = Bad(), Bad(), 0, 0
    cases = [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (4, 1), (4, 2)]
    for d, k in cases:
        for _ in range(4):
            v = random_vector(d)
            vk = power(v, k)
            n = d ** k
            # E = I - sum c|z><z| with z orthogonal to v^K and sum c|z|^2 = 1
            zs = [project_out(random_vector(n), vk) for _ in range(3)]
            total = sum(norm2(z) for z in zs)
            E = identity(n)
            for z in zs:
                E = madd(E, outer(z, Q(1, total)), -1)
            P = outer(vk, Q(1, norm2(vk)))
            psd.test(is_psd(E) and is_psd(madd(E, P, -1)), (d, k))
            for _ in range(6):
                u = random_vector(d)
                uk = power(u, k)
                p = value(E, uk) / norm2(uk)
                o = (inner(u, v).sq() / Q(norm2(u) * norm2(v))) ** k
                bound.test(p >= o, (d, k, u))
                strict += p > o
                pairs += 1
    check("Thm 1.1: E >= 0, E <= I, E v^K = v^K give E - P >= 0, exact elimination, 32 random E", psd, [])
    check("Thm 1.1: acceptance >= |<u,v>|^(2K) at %d random pairs (E,u)" % pairs, bound, [])
    check("Thm 1.1: the inequality is strict at most of them", strict > pairs // 2, True)

    bad = Bad()
    for d, k in [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3)]:
        v = random_vector(d)
        vk = power(v, k)
        y = random_vector(d ** k)
        y = axpy(y, C(-1), symmetrize(y, d, k))
        for _ in range(8):
            u = random_vector(d)
            uk = power(u, k)
            o = (inner(u, v).sq() / Q(norm2(u) * norm2(v))) ** k
            # E = P + |y><y|/|y|^2 with y orthogonal to all symmetric vectors
            p = (inner(vk, uk).sq() / Q(norm2(vk)) + inner(y, uk).sq() / norm2(y)) / norm2(uk)
            bad.test(norm2(y) > 0 and p == o, (d, k, u))
    check("Thm 1.2: P + (projector off the symmetric subspace) has acceptance |<u,v>|^(2K) exactly", bad, [])

    enough, short, excess = Bad(), Bad(), Bad()
    for k in range(1, 9):
        rays = [(1, j) for j in range(k + 1)]          # the first is v
        rows = [[a ** (k - i) * b ** i for i in range(k + 1)] for a, b in rays]
        enough.test(rank(rows) == k + 1, k)
        short.test(rank(rows[:k]) == k, k)
        # the form prod (b - j a) over v and k-1 rays: a lock equal to P on them, larger elsewhere
        form = [Q(1)]
        for j in range(k):
            form = [(form[i - 1] if i else 0) - (j * form[i] if i < len(form) else 0)
                    for i in range(len(form) + 1)]
        size = sum(c * c / math.comb(k, i) for i, c in enumerate(form))
        vals = [sum(c * a ** (k - i) * b ** i for i, c in enumerate(form)) ** 2 / size
                / Q(a * a + b * b) ** k for a, b in rays]
        excess.test(vals[:k] == [0] * k and 0 < vals[k] <= 1, k)
    check("Thm 1.3, d=2: v and K other rays give K+1 independent powers, K=1..8", enough, [])
    check("Thm 1.3, d=2: v and K-1 other rays give only K", short, [])
    check("Thm 1.3, d=2: then P + |xi><xi| agrees with P on them and exceeds it at one more ray", excess, [])

    cone = [(3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (8, 15, 17), (-3, 4, 5), (4, -3, 5),
            (-5, 12, 13), (20, 21, 29), (7, 24, 25)]

    def quadratic(p):
        return [p[i] * p[j] for i in range(3) for j in range(i, 3)]
    check("Thm 1.3, d=3, K=2: ten rays on the cone x^2+y^2=z^2 span 5 of 6 dimensions; one ray off it gives 6",
          (rank([quadratic(p) for p in cone]), rank([quadratic(p) for p in cone[:5] + [(1, 0, 0)]])), (5, 6))

    mean = Q(1)
    for j in range(1, 13):
        mean *= Q(2 * j - 1, 2 * j)
    quad = sum(math.cos(math.pi * j / 25) ** 24 for j in range(25)) / 25
    check("Thm 1.4: circle mean of cos^24 is C(24,12)/4^12 = 676039/4194304",
          (mean, Q(math.comb(24, 12), 4 ** 12), abs(quad - float(mean)) < 1e-14),
          (Q(676039, 4194304), Q(676039, 4194304), True))

    # Thm 1.5 with K = 3, eta = 1/5
    eta, k, bad, rows = Q(1, 5), 3, Bad(), []
    for t in (2, 3, 4, 5):
        u = vec(1, t)
        o = Q(1, 1 + t * t) ** k
        uk, vk = power(u, k), power(vec(1, 0), k)
        z = project_out(vk, uk)
        p = inner(z, vk).sq() / norm2(z)
        bad.test(o < eta and p == 1 - o and p >= 1 - eta and inner(z, uk) == ZERO, t)
        rows.append([t ** i for i in range(k + 1)])
    check("Thm 1.5, K=3, eta=1/5: four states are each rejected surely by an effect accepting v with prob >= 4/5",
          bad, [])
    check("Thm 1.5: their powers span the symmetric subspace, so a least effect would vanish on it", rank(rows), 4)
    w = vec(1, 1)
    u = vec(1, -1)
    E = outer(w)
    check("without E <= I the bound fails: |w><w| has value 1 at v and 0 at overlap 1/2",
          (value(E, vec(1, 0)), value(E, u)), (1, 0))


# --------------------------------------------------------------------------
# Theorems 2 and 3
# --------------------------------------------------------------------------

def least_count(q, e):
    k = 0
    while q ** k > e:
        k += 1
    return k


def mean_bound(q, e):
    k = least_count(q, e)
    return k - 1 + (q ** (k - 1) - e) / (q ** (k - 1) * (1 - q))


def check_counts():
    count, lp, wald, n, small = Bad(), Bad(), Bad(), 0, 0
    for b in range(2, 11):
        for a in range(1, b):
            if math.gcd(a, b) > 1:
                continue
            q = Q(a, b)
            for e in [Q(1), Q(1, 2), Q(1, 3), Q(1, 10), Q(1, 100), Q(1, 1000), q ** 3,
                      q ** 3 + Q(1, 10 ** 6), q ** 3 - Q(1, 10 ** 6)]:
                if not 0 < e <= 1:
                    continue
                n += 1
                k = least_count(q, e)
                lq, le = I(-1) * ln(I(q)), I(-1) * ln(I(e))
                exact = q ** k == e
                count.test(((I(k) * lq - le).lo > 0 or exact)
                           and (k == 0 or (le - I(k - 1) * lq).lo > 0), (q, e))
                if e == 1:
                    continue
                small += 1
                m = mean_bound(q, e)
                # an optimum of min sum n t_n, sum t_n = 1, sum q^n t_n <= e has at most two atoms
                pw = [q ** j for j in range(k + 13)]
                best = Q(k)
                for i in range(k):
                    for j in range(k, k + 13):
                        lam = (pw[i] - e) / (pw[i] - pw[j])
                        best = min(best, (1 - lam) * i + lam * j)
                lp.test(best == m, (q, e, best, m))
                wald.test(m == k if exact else (I(m) * lq - le).lo > 0, (q, e))
    check("Thm 2: least K with q^K <= eps is ceil(ln eps/ln q), %d pairs (q,eps)" % n, count, [])
    check("Thm 3: the bound is the exact optimum over stopping laws on 0..K+12 (two atoms suffice), "
          "%d pairs with eps < 1" % small, lp, [])
    check("Thm 3: the bound is >= ln eps/ln q, with equality for eps = q^K (interval)", wald, [])

    # Proposition 4: q = 9/25, u = (3/5) v + phase (4/5) v'
    q, v = Q(9, 25), vec(1, 0)
    bad, means = Bad(), []
    phases = [ONE, C(-1), IMAG, C(Q(3, 5), Q(4, 5))]
    for k in range(1, 5):
        # f(x) = prod (3/5 x2 - 4/5 phase x1) vanishes at the first k states
        form = [ONE]                            # coefficient of x1^(k-i) x2^i
        for ph in phases[:k]:
            low = [c * ph.scale(Q(-4, 5)) for c in form] + [ZERO]
            high = [ZERO] + [c.scale(Q(3, 5)) for c in form]
            form = [x + y for x, y in zip(low, high)]
        size = sum(c.sq() / math.comb(k, i) for i, c in enumerate(form))
        for i, ph in enumerate(phases):
            x = ZERO
            for j, c in enumerate(form):
                y = c.scale(Q(3, 5) ** (k - j) * Q(4, 5) ** j)
                for _ in range(j):
                    y = y * ph
                x = x + y
            bad.test((x == ZERO) == (i < k), (k, i))
        means.append(k * size / form[0].sq())
    check("Prop 4, q=9/25: for k=1..4 states of overlap q, one form of degree k vanishes at these states only",
          bad, [])
    check("Prop 4: so they are never accepted, at mean cost 25/16 (k=1) and 337/128 (k=2), whatever eps is",
          (means[:2], all(m > 0 for m in means)), ([Q(25, 16), Q(337, 128)], True))
    plus = vec(Q(3, 5), Q(4, 5))
    states = [plus, vec(Q(3, 5), Q(-4, 5)), [C(Q(3, 5)), C(0, Q(4, 5))]]
    one = identity(2)

    def dephased(n):
        """copies of q|v><v| + (1-q)|v'><v'|"""
        r = [[ONE]]
        for _ in range(n):
            r = mkron(r, [[C(q), ZERO], [ZERO, C(1 - q)]])
        return r
    m = 2
    w = vec(Q(4, 5), Q(-3, 5))
    A1 = outer(w)
    rest = madd(one, A1, -1)
    A3 = mkron(rest, outer(power(v, m)))
    R3 = mkron(rest, madd(identity(2 ** m), outer(power(v, m)), -1))
    total = madd(madd(mkron(A1, identity(2 ** m)), A3), R3)
    acc = [value(A1, u) + value(A3, power(u, m + 1)) for u in [v] + states]
    ET = value(A1, v) + (m + 1) * (value(A3, power(v, m + 1)) + value(R3, power(v, m + 1)))
    check("Prop 4, stopping variant (a), q=9/25, m=2: valid test, p(v)=1, p(u)=q^2, mean 43/25 below the bound 2",
          (total == identity(8) and is_psd(A3) and is_psd(R3), acc[0], acc[1], ET, mean_bound(q, q ** m)),
          (True, 1, q ** m, Q(43, 25), 2))
    check("Prop 4(a): this test accepts the other states of overlap q and the dephased state too often",
          (acc[2] > q ** m, acc[3] > q ** m,
           trace_product(A1, dephased(1)) + trace_product(A3, dephased(3)) > q ** m), (True, True, True))
    m = 3
    xi = [C(1 - q), ZERO, ZERO, C(-q)]

    def acc2(u):
        a = inner(xi, power(u, 2)).sq() / norm2(xi)
        return a + (1 - a) * inner(v, u).sq() ** m
    a = inner(xi, power(v, 2)).sq() / norm2(xi)
    mixed = sum((x.sq() / norm2(xi)) * y for x, y in zip(xi, [q * q, 0, 0, (1 - q) ** 2]))
    check("Prop 4, stopping variant (b), q=9/25, m=3: p(v)=1, p=q^3 at both real states, mean 2+243/337 below the bound 3",
          (acc2(v), acc2(states[0]), acc2(states[1]), 2 + m * (1 - a), mean_bound(q, q ** m)),
          (1, q ** m, q ** m, 2 + Q(243, 337), 3))
    check("Prop 4(b): it accepts the state with relative phase i and the dephased state too often",
          (acc2(states[2]) > q ** m, mixed + (1 - mixed) * q ** m > q ** m), (True, True))
    r = Q(1, 10)
    check("Prop 4 at q=1/10: means 1.2 (m=2) and 2+5/82 = 2.061 (m=5)",
          (1 + 2 * r, 2 + 5 * r ** 2 / ((1 - r) ** 2 + r ** 2)), (Q(6, 5), 2 + Q(5, 82)))


# --------------------------------------------------------------------------
# Theorem 5 (mixed targets)
# --------------------------------------------------------------------------

def mpower(m, k):
    r = [[ONE]]
    for _ in range(k):
        r = mkron(r, m)
    return r


def random_density(d):
    m = [[ZERO] * d for _ in range(d)]
    for _ in range(d + 1):
        m = madd(m, outer(random_vector(d, 3)))
    t = sum(m[i][i].a for i in range(d))
    return [[x.scale(Q(1, t)) for x in r] for r in m]


def check_mixed():
    sure, psd, bound, mixture = Bad(), Bad(), Bad(), Bad()
    n = 0
    for d, r, k in [(2, 1, 1), (2, 1, 2), (2, 1, 3), (3, 1, 2), (3, 2, 1), (3, 2, 2), (2, 2, 2)]:
        for _ in range(3):
            basis = []
            while len(basis) < r:
                x = random_vector(d, 3)
                for b in basis:
                    x = project_out(x, b)
                if norm2(x):
                    basis.append(x)
            S = [[ZERO] * d for _ in range(d)]
            rho = [[ZERO] * d for _ in range(d)]
            weights = [RND.randint(1, 5) for _ in basis]
            for b, c in zip(basis, weights):
                S = madd(S, outer(b, Q(1) / norm2(b)))
                rho = madd(rho, outer(b, Q(c, sum(weights)) / norm2(b)))
            Sk = mpower(S, k)
            z = random_vector(d ** k, 3)
            z = axpy(z, C(-1), apply(Sk, z))
            E = identity(d ** k)
            if norm2(z):
                E = madd(E, outer(z, Q(2, 3) / norm2(z)), -1)
            sure.test(trace_product(E, mpower(rho, k)) == 1, (d, r, k))
            psd.test(is_psd(E) and is_psd(madd(E, Sk, -1)), (d, r, k))
            sigma = random_density(d)
            x, y = trace_product(E, mpower(sigma, k)), trace_product(S, sigma) ** k
            bound.test(x > y if r < d and d ** k - r ** k > 1 else x >= y, (d, r, k, x, y))
            n += 1
            if r < d:       # sigma = q rho + (1-q) tau with S tau = 0: sigma^n >= q^n rho^n
                t = [ZERO] * d
                while not norm2(t):
                    t = random_vector(d, 3)
                    t = axpy(t, C(-1), apply(S, t))
                q = Q(RND.randint(1, 9), 10)
                sig = madd([[c.scale(q) for c in row] for row in rho], outer(t, (1 - q) / norm2(t)))
                diff = madd(mpower(sig, k), [[c.scale(q ** k) for c in row] for row in mpower(rho, k)], -1)
                mixture.test(is_psd(diff) and trace_product(S, sig) == q, (d, r, k, q))
    check("Thm 5.1: Tr(E rho^K) = 1 for E = I - (part off the support), %d random cases" % n, sure, [])
    check("Thm 5.1: then E - S^K >= 0", psd, [])
    check("Thm 5.1, 5.2: Tr(E sigma^K) >= (Tr S sigma)^K at random full-rank sigma, strict if E is not S^K",
          bound, [])
    check("Thm 5.3: sigma^K - q^K rho^K >= 0 and Tr S sigma = q for sigma = q rho + (1-q) tau", mixture, [])
    t = Q(1, 100)
    check("Thm 5.4: rho = diag(1-t,t) has full support, so e2 is accepted surely at fidelity t = 1/100",
          (rank([[1 - t, 0], [0, t]]), t), (2, Q(1, 100)))
    bad, q = Bad(), Q(3, 10)
    for k in range(1, 7):
        # omega = q |v^K><v^K| + (1-q)|w^K><w^K| is diagonal with two entries
        diag = [Q(0)] * 2 ** k
        diag[0], diag[-1] = q, 1 - q
        for pos in range(k):
            marginal = sum(x for i, x in enumerate(diag) if not (i >> pos) & 1)
            bad.test(marginal == q, (k, pos))
        bad.test(diag[0] == q, k)
    check("Thm 5.5: correlated copies, all marginals 3/10 and acceptance 3/10 for K=1..6", bad, [])


# --------------------------------------------------------------------------
# Theorem 6 (functions of the overlap) and Theorem 7 (mechanism B, fixed K)
# --------------------------------------------------------------------------

def dicke(k, j):
    """unnormalised symmetric vector with j factors v', squared norm C(k,j)"""
    return [ONE if bin(i).count("1") == j else ZERO for i in range(2 ** k)]


def check_overlap_functions():
    bad = Bad()
    for k in (1, 2, 3):
        for _ in range(4):
            M = [[ZERO] * 2 ** k for _ in range(2 ** k)]
            for _ in range(3):
                M = madd(M, outer(random_vector(2 ** k, 3)))
            beta = [value(M, dicke(k, j)) / Q(math.comb(k, j)) for j in range(k + 1)]
            for c, s in ((Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13)), (Q(15, 17), Q(8, 17))):
                mean = sum(value(M, power([C(c), ph.scale(s)], k)) for ph in (ONE, IMAG, C(-1), C(0, -1))) / 4
                bern = sum(b * math.comb(k, j) * (s * s) ** j * (c * c) ** (k - j) for j, b in enumerate(beta))
                bad.test(mean == bern, (k, c))
    check("Thm 6: the phase average of the acceptance is the Bernstein sum of <D_j,E D_j>, K<=3, exact", bad, [])
    E = madd(outer(vec(0, 1, 1, 0), Q(1, 2)), outer(vec(1, 0, 0, 1), Q(1, 2)))
    bad = Bad()
    for t in range(-6, 7):
        c, s = Q(1 - t * t, 1 + t * t), Q(2 * t, 1 + t * t)
        x = s * s
        p = value(E, power(vec(c, s), 2))
        bad.test(p == (1 + (2 * c * s) ** 2) / 2
                 and p == Q(1, 2) * (1 - x) ** 2 + Q(3, 2) * 2 * x * (1 - x) + Q(1, 2) * x ** 2, t)
    check("Example after Thm 6: a two-copy projector has circle acceptance (1+sin^2 2x)/2, "
          "Bernstein coefficients 1/2, 3/2, 1/2", bad, [])

    set_bits(500)
    bad, n = Bad(), 0
    for F in (Q(1, 10), Q(1), Q(4), Q(100)):
        for k in range(25):
            m = k + 1
            tot = I(0)
            for j in range(m + 1):
                tot = tot + I((-1) ** (m - j) * math.comb(m, j)) * G(I(F * Q(j, m + 1)))
            bad.test(tot.lo > 0 or tot.hi < 0, (F, k))
            n += 1
    check("Thm 7: the difference of order K+1 of G_F on s=j/(K+2) is not 0, K<=24, F=1/10,1,4,100 "
          "(%d interval certificates)" % n, bad, [])
    err = [abs(Q(G(I(s)).lo, 1 << BITS) - g) < Q(1, 10 ** 100) and G(I(s)).width() < Q(1, 10 ** 100)
           for s, g in ((Q(0), 1), (Q(1, 2), Q(3, 4)), (Q(1), Q(1, 2)))]
    set_bits(130)
    check("Thm 7: G_1 = 1, 3/4, 1/2 at s = 0, 1/2, 1, on the line 1 - s/2 (interval, 100 digits)", err, [True] * 3)


# --------------------------------------------------------------------------
# Theorem 8 (random number of copies)
# --------------------------------------------------------------------------

class Dual:
    """value and derivative at z = 1 of a generating function"""

    def __init__(self, v, d=0):
        self.v, self.d = Q(v), Q(d)

    def __add__(self, o):
        return Dual(self.v + o.v, self.d + o.d)

    def __mul__(self, o):
        return Dual(self.v * o.v, self.v * o.d + self.d * o.v)

    def inv(self):
        return Dual(1 / self.v, -self.d / self.v ** 2)


def coin(F, s, z):
    """generating functions of the copies read by one w-coin, for outcomes 0 and 1"""
    a = F / (1 + F)
    cont = Dual(1) + Dual(-a * (1 - s)) * z
    return Dual(1 / (1 + F)) * cont.inv(), Dual(a * s) * z * cont.inv()


def convolve(f, g, n):
    r = g[::-1]
    m = len(g)
    return [sum(map(mul, f[:k + 1], r[m - 1 - k:])) for k in range(n + 1)]


def law(F, s, n):
    """probabilities (accept after exactly j copies), (stop after exactly j copies), j <= n; floating point"""
    a, b = F / (1 + F), 1 / (1 + F)
    c = a * (1 - s)
    h0 = [b * c ** j for j in range(n + 1)]
    h1 = [0.0] + [a * s * c ** (j - 1) for j in range(1, n + 1)]
    passed = [x + y for x, y in zip(h0, convolve(h1, h0, n))]
    failed = convolve(h1, h1, n)

    def cos2(x):
        """cos^2(pi sqrt(x)/2) = prod (1 - x/(2k-1)^2)^2 for a power series x"""
        out = [1.0] + [0.0] * n
        t = out[:]
        for j in range(1, 17):
            t = [-y * math.pi ** 2 / ((2 * j - 1) * (2 * j)) for y in convolve(t, x, n)]
            out = [p + q for p, q in zip(out, t)]
        return [(out[0] + 1) / 2] + [y / 2 for y in out[1:]]
    first = [1 - passed[0]] + [-y for y in passed[1:]]
    second = [first[0] - failed[0]] + [x - y for x, y in zip(first[1:], failed[1:])]
    return cos2(first), cos2(second)


def bernstein_of_truncation(F, k):
    """Bernstein coefficients of the K-copy lock obtained by truncation; floating point.
    A polynomial in x (outcome not v) and y (outcome v) is a dict (i,j) -> coefficient."""
    a, b = F / (1 + F), 1 / (1 + F)

    def times(f, g):
        out = {}
        for (i, j), p in f.items():
            for (l, m), q in g.items():
                if i + j + l + m <= k:
                    out[i + l, j + m] = out.get((i + l, j + m), 0.0) + p * q
        return out

    def plus(f, g, c=1.0):
        out = dict(f)
        for t, q in g.items():
            out[t] = out.get(t, 0.0) + c * q
        return out
    one = {(0, 0): 1.0}
    h0 = {(0, j): b * a ** j for j in range(k + 1)}
    h1 = {(1, j): a * a ** j for j in range(k)}
    passed, failed = plus(h0, times(h1, h0)), times(h1, h1)

    def cos2(x):
        out, t = one, one
        for j in range(1, 17):
            t = {m: -c * math.pi ** 2 / ((2 * j - 1) * (2 * j)) for m, c in times(t, x).items()}
            out = plus(out, t)
        return {m: (c + (m == (0, 0))) / 2 for m, c in out.items()}
    first = plus(one, passed, -1.0)
    acc, stop = cos2(first), cos2(plus(first, failed, -1.0))
    beta = [1.0] * (k + 1)
    for f, sign in ((acc, 1), (stop, -1)):
        for (i, j), c in f.items():
            n = k - i - j
            for l in range(n + 1):
                beta[i + l] += sign * c * math.comb(n, l) / math.comb(k, i + l)
    return beta


def simulate(F, s, runs, cum):
    """the test exactly as described; returns the means and variances of accept and T"""
    rand = RND.random
    go = F / (1 + F)
    data = []
    for _ in range(runs):
        chosen = 0
        for _ in (1, 2):
            k = 1                               # the index k = 1 is always selected
            while k < len(cum):
                chosen += 1
                # next selected index: P(none in (k, m]) = cum[m]/cum[k]
                target = rand() * cum[k]
                k = bisect_right(cum, -target, key=lambda x: -x)
        n, ok = 0, 1
        for _ in range(chosen):
            for toss in (1, 2):
                while True:
                    if rand() >= go:
                        shown = 0
                        break
                    n += 1
                    if rand() < s:
                        shown = 1
                        break
                if not shown:
                    break
                if toss == 2:
                    ok = 0
        data.append((ok, n))
    out = []
    for i in (0, 1):
        m = sum(x[i] for x in data) / runs
        out.append((m, sum((x[i] - m) ** 2 for x in data) / runs))
    return out


def check_random_stopping():
    law_bad, prod_bad, tail_bad = Bad(), Bad(), Bad()
    for F in (Q(1, 7), Q(1), Q(5), Q(100)):
        for s in (Q(0), Q(1, 100), Q(1, 9), Q(1, 2), Q(1)):
            w = F * s / (1 + F * s)
            zero, one = coin(F, s, Dual(1, 1))
            law_bad.test((zero.v, one.v, zero.d + one.d) == (1 - w, w, F / (1 + F * s)), (F, s))
            ok = zero + one * zero
            fail = one * one
            for m in (1, 2, 5):         # only the indices k <= m
                acc = stop = Dual(1)
                want, load = Q(1), Q(0)
                for k in range(1, m + 1):
                    c = Q(1, (2 * k - 1) ** 2)
                    for _ in (1, 2):
                        acc = acc * (Dual(1 - c) + Dual(c) * ok)
                        stop = stop * (Dual(1 - c) + Dual(c) * (ok + fail))
                        want *= 1 - c * w * w
                        load += c
                prod_bad.test((acc.v, stop.v, stop.d)
                              == (want, 1, load * F * (1 + 2 * F * s) / (1 + F * s) ** 2), (F, s, m))
            zeta = Dual(1 + 1 / (2 * F))
            z0, z1 = coin(F, s, zeta)
            t = (2 * F + 1) * s
            g = (z0 + z1 * (z0 + z1)).v
            tail_bad.test(g == 1 + (1 + 2 * t) / (1 + t) ** 2 and g <= 2, (F, s))
    check("Thm 8: the coin shows 1 with probability Fs/(1+Fs) and reads F/(1+Fs) copies on average, exact",
          law_bad, [])
    check("Thm 8: with the indices k <= m only (m=1,2,5), acceptance prod(1-w^2/(2k-1)^2)^2 and mean, exact",
          prod_bad, [])
    check("Thm 8: at zeta = 1+1/(2F) one index has generating function 1+(1+2t)/(1+t)^2 <= 2, exact",
          tail_bad, [])
    x = PI * I(Q(1, 2))
    t, c, k = I(1), I(0), 0
    while t.hi > 1:
        c = c + t
        t = t * x * x * I(Q(1, (2 * k + 1) * (2 * k + 2)))
        k += 1
    c = I(c.lo, c.hi + 4)
    check("Thm 8: cosh^2(pi/2) = 6.2960 < 6.3 (interval)", ((c * c).text(4), (c * c).below(Q(63, 10))),
          ("6.2960", True))

    accept, mean, trunc, fisher, n = Bad(), Bad(), Bad(), Bad(), 0
    for F, size in ((0.5, 90), (1.0, 120), (4.0, 300), (10.0, 500)):
        for s in (0.0, 0.01, 0.1, 0.35, 0.75, 1.0):
            A, T = law(F, s, size)
            g, y = Gf(F, s), F * s
            accept.test(abs(sum(A) - g) < 1e-8 and abs(sum(T) - 1) < 1e-8 and min(A) > -1e-12, (F, s))
            m = sum(j * p for j, p in enumerate(T))
            f = math.pi ** 2 / 4 * F * (1 + 2 * y) / (1 + y) ** 2
            mean.test(abs(m - f) < 1e-5 and f <= math.pi ** 2 / 4 * F + 1e-12, (F, s, m, f))
            ca = ct = 0.0
            for k in range(size + 1):
                ca += A[k]
                ct += T[k]
                p = ca + 1 - ct
                trunc.test(g - 1e-9 <= p <= g + 6.3 * (1 + 1 / (2 * F)) ** (-(k + 1)) + 1e-9
                           and (s > 0 or abs(p - 1) < 1e-9), (F, s, k))
                n += 1
    check("Thm 8: acceptance G_F(s) from the law of T, F=1/2,1,4,10, six values of s (floating point)", accept, [])
    check("Thm 8: mean (pi^2/4) F(1+2Fs)/(1+Fs)^2 (floating point)", mean, [])
    check("Thm 8: %d truncations lie between G_F and G_F + 6.3(1+1/(2F))^-(K+1); value 1 at s=0 (floating point)"
          % n, trunc, [])
    bad = Bad()
    for F, k in ((1.0, 6), (4.0, 10), (0.5, 8)):
        beta = bernstein_of_truncation(F, k)
        bad.test(abs(beta[0] - 1) < 1e-12 and all(-1e-12 < b < 1 + 1e-12 for b in beta), (F, k, beta))
        for s in (0.0, 0.2, 0.7, 1.0):
            A, T = law(F, s, k)
            p = sum(b * math.comb(k, j) * s ** j * (1 - s) ** (k - j) for j, b in enumerate(beta))
            bad.test(abs(p - (sum(A) + 1 - sum(T))) < 1e-12, (F, k, s))
    check("Thm 6, 8: truncated tests have Bernstein coefficients in [0,1], the first equal to 1 (floating point)",
          bad, [])
    cum = [1.0, 1.0]
    for k in range(2, 20001):
        cum.append(cum[-1] * (1 - 1 / (2 * k - 1) ** 2))
    bad = Bad()
    for F, s, runs in ((4.0, 0.1, 20000), (4.0, 0.7, 20000), (100.0, 1 / 75, 8000)):
        (p, vp), (t, vt) = simulate(F, s, runs, cum)
        f = math.pi ** 2 / 4 * F * (1 + 2 * F * s) / (1 + F * s) ** 2
        bad.test(abs(p - Gf(F, s)) < 4 * math.sqrt(vp / runs) and abs(t - f) < 4 * math.sqrt(vt / runs),
                 (F, s, p, Gf(F, s), t, f))
    check("Thm 8: simulation of the test with indices k <= 20000, 48000 runs at three points, "
          "within 4 standard errors", bad, [])


# --------------------------------------------------------------------------
# Theorem 9 (lower bound for the mean)
# --------------------------------------------------------------------------

def reflect(x, z, zz):
    """x - 2 z <z,x>/<z,z>"""
    c = 2 * sum(map(mul, z, x)) / zz
    return [p - c * q for p, q in zip(x, z)]


def check_fisher():
    """A coherent sequential test: a memory vector absorbs a copy, is reflected, and part of
    its coordinates mean stop-accept, part stop-reject, the rest is the memory for the next step."""
    info, slope, n, sharp = Bad(), Bad(), 0, Q(0)
    for _ in range(150):
        steps = RND.randint(1, 5)
        plan, dim = [], 1
        for step in range(1, steps + 1):
            dim *= 2
            z = [Q(RND.randint(-3, 3)) for _ in range(dim)]
            z[0] += 4
            tags = [RND.choice("AR") if step == steps else RND.choice("ARCCCC") for _ in range(dim)]
            if step < steps and "C" not in tags:
                tags[0] = "C"
            plan.append((z, sum(c * c for c in z), tags))
            dim = tags.count("C")
        for t in (Q(1, 5), Q(-2, 3), Q(3, 2)):
            c, s = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
            m, dm, ET = [Q(1)], [Q(0)], Q(0)
            p = dp = f = tot = Q(0)
            for z, zz, tags in plan:
                ET += sum(x * x for x in m)                      # P(T > number of copies read so far)
                full = [x * y for x in m for y in (c, s)]
                dfull = [q for x, dx in zip(m, dm) for q in (dx * c - x * s, dx * s + x * c)]
                full, dfull = reflect(full, z, zz), reflect(dfull, z, zz)
                for tag in "AR":
                    pr = sum(x * x for x, g in zip(full, tags) if g == tag)
                    d = 2 * sum(x * y for x, y, g in zip(full, dfull, tags) if g == tag)
                    if pr:
                        f += d * d / pr
                    tot += pr
                    if tag == "A":
                        p, dp = p + pr, dp + d
                m = [x for x, g in zip(full, tags) if g == "C"]
                dm = [x for x, g in zip(dfull, tags) if g == "C"]
            info.test(tot == 1 and f <= 4 * ET, (steps, t))
            slope.test(dp * dp <= 4 * p * (1 - p) * ET, (steps, t))
            if 0 < p < 1:
                sharp = max(sharp, dp * dp / (4 * p * (1 - p) * ET))
            n += 1
    check("Lemma B: Fisher information of (T, verdict) <= 4 E[T] for %d pairs (random coherent test, angle), exact"
          % n, info, [])
    check("Lemma B: p'^2 <= 4 p(1-p) E[T] for the same pairs, exact", slope, [])
    check("Lemma B: the largest ratio in the sample lies in (1/2, 1]", Q(1, 2) < sharp <= 1, True)
    bad = Bad()
    for F in (Q(1, 2), Q(1), Q(4), Q(10), Q(100), Q(10 ** 4)):
        s = 1 / (3 * F)
        bad.test(F ** 2 * s * (1 - s) / (1 + F * s) ** 4 == Q(27, 256) * (F - Q(1, 3)), F)
        for j in range(101):
            s = Q(j, 100)
            bad.test(F ** 2 * s * (1 - s) / (1 + F * s) ** 4 <= F * (1 + 2 * F * s) / (4 * (1 + F * s) ** 2), (F, j))
    check("Thm 9.1: value 27(F-1/3)/256 at s=1/(3F); the lower bound never exceeds the cost in Thm 8, exact", bad, [])


# --------------------------------------------------------------------------
# Theorem 10 (comparison constant) and the numbers of the book
# --------------------------------------------------------------------------

def certify_upper(F, bound):
    """number of cells used to prove L(Fs) < bound * (-ln(1-s)) on (0,1), or None"""
    s0 = min(Q(1, 2), Q(7, 10) / F)
    if not (L(I(F * s0)) / I(s0)).below(bound):       # r_F(s) <= F h(F s) <= F h(F s0) for s <= s0
        return None
    s1 = 1 - Q(1, 2 ** 40)
    a, step, cells = s0, (1 - s0) / 64, 0
    while a < s1:
        b = min(a + step, s1)
        cells += 1
        if (L(I(F * b)) / (I(-1) * ln(I(1 - a)))).below(bound):
            a, step = b, step * Q(3, 2)
            step = Q(math.ceil(step * 2 ** 60), 2 ** 60)
        else:
            step /= 2
        if cells > 20000:
            return None
    return cells if (L(I(F)) / (I(-1) * ln(I(1 - s1)))).below(bound) else None


def ratio(F, s):
    return L(I(F * s)) / (I(-1) * ln(I(1 - s)))


def k_float(F):
    """K_F by a grid and golden section, floating point"""
    def r(s):
        return -2 * math.log(math.sin(math.pi / (2 * (1 + F * s)))) / -math.log1p(-s)
    grid = [math.exp(-14 + 14 * j / 1500) for j in range(1500)] + [1 - math.exp(-9 * j / 300) for j in range(1, 301)]
    grid = sorted(s for s in grid if 0 < s < 1 - 1e-6)
    j = max(range(len(grid)), key=lambda i: r(grid[i]))
    lo, hi = grid[max(j - 1, 0)], grid[min(j + 1, len(grid) - 1)]
    g = (math.sqrt(5) - 1) / 2
    for _ in range(60):
        x, y = hi - g * (hi - lo), lo + g * (hi - lo)
        if r(x) > r(y):
            hi = y
        else:
            lo = x
    return r((lo + hi) / 2)


def check_constant():
    lo, hi = Q(14091802859832, 10 ** 13), Q(14091802859833, 10 ** 13)

    def N(y):
        return I(y) * dL(I(y)) - L(I(y))
    check("Thm 10.2: y L'(y) - L(y) changes sign between 1.4091802859832 and 1.4091802859833 (interval)",
          (N(lo).lo > 0, N(hi).hi < 0), (True, True))
    box = hull(I(lo), I(hi))
    c = dL(box)
    half = c * box * I(Q(1, 2))
    check("Thm 10.2: 0.709046929 < c < 0.709046930 and 0.499587 < c y0/2 < 0.499588 (interval)",
          (c.above(Q(709046929, 10 ** 9)), c.below(Q(709046930, 10 ** 9)),
           half.above(Q(499587, 10 ** 6)), half.below(Q(499588, 10 ** 6))), (True, True, True, True))
    check("Thm 10.2: sqrt(y0) lies between 1.1870889 and 1.1870890", Q(11870889, 10 ** 7) ** 2 < lo
          and hi < Q(11870890, 10 ** 7) ** 2, True)

    cells = certify_upper(Q(100), Q(7041, 100))
    check("Thm 10.4: K_100 < 70.41, proved on %s cells (interval)" % cells, cells is not None, True)
    check("Thm 10.4: K_100 > 70.40 at s = 0.0138 (interval)", ratio(Q(100), Q(138, 10 ** 4)).above(Q(7040, 100)), True)
    cells = certify_upper(Q(1760, 100), Q(12))
    check("Thm 10.4: K_17.60 < 12, proved on %s cells (interval)" % cells, cells is not None, True)
    check("Thm 10.4: K_17.61 > 12 at s = 0.0711 (interval)", ratio(Q(1761, 100), Q(711, 10 ** 4)).above(12), True)

    cf, y0 = float(Q(c.lo, 1 << BITS)), float(lo)
    bad, prev = Bad(), 0.0
    for j in range(36):
        F = 0.05 * (2e5) ** (j / 35)
        k = k_float(F)
        bad.test(prev < k < cf * F and (F <= y0 or k >= cf * F * math.sqrt(1 - y0 / F)), (F, k))
        prev = k
    check("Thm 10.3: K_F increases, K_F < cF, K_F >= cF sqrt(1-y0/F), 36 values of F in [0.05, 10^4] (floating point)",
          bad, [])
    check("Thm 10.3: cF - K_F is within 0.001 of c y0/2 at F = 10^4 (floating point)",
          abs(cf * 1e4 - k_float(1e4) - cf * y0 / 2) < 1e-3, True)

    # numbers printed in the book: theta = cos theta, K = 12, F = 100
    tl = Q(7390851332151606, 10 ** 16)
    th = I(tl)
    tu = tl + Q(1, 10 ** 16)
    root = cos(th).lo > th.hi and cos(I(tu)).hi < I(tu).lo
    theta = hull(th, I(tu))
    got = []
    for num, sign in ((0, 1), (15, 1), (60, -1), (90, -1)):
        a = PI * I(Q(num, 180))
        x = theta - a if sign > 0 else a - theta
        cc = cos(x)
        s = sin(x) * sin(x)
        p = I(1)
        for _ in range(24):
            p = p * cc
        b = G(I(100) * s)
        got.append((p.text(8), b.text(8), "A" if p.hi < b.lo else "B"))
    check("theta* = cos theta* lies in the interval used below", root, True)
    check("book table at 0, 15, 60, 90 degrees: cos^24, Fabry-Perot value, and the smaller of the two (interval)",
          got, [("0.00070578", "0.00114683", "A"), ("0.05818178", "0.00504246", "B"),
                ("0.31421002", "0.02354415", "B"), ("0.00007618", "0.00079724", "A")])


def main():
    check_forced_lock()
    check_counts()
    check_mixed()
    check_overlap_functions()
    check_random_stopping()
    check_fisher()
    check_constant()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
