#!/usr/bin/env python3
"""Finite checks for round spheres inside ternary comparison structures.

Parts 1 to 5 use integers, fractions and arithmetic modulo the prime 2^31 - 1.
Part 6 is a numerical search in floating point with fixed seeds; it concerns
finite sets of points, which the theorems do not cover.  The statements and the
proofs are in round-sphere-patches-in-comparison-structures.md.

Run: python3 experiments/quantum-geometry/ch39-structure-theorems/round-sphere-patches-in-comparison-structures.py
"""
import math
import random
import sys
from fractions import Fraction as F
from itertools import combinations
from operator import mul as times

CHECKS = 0
FAILURES = 0
RND = random.Random(20261224)
HALF = F(1, 2)
P = (1 << 31) - 1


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


def dot(x, y):
    return sum(map(times, x, y))


def sphere_point(n):
    """A rational point of the unit sphere of R^n (inverse stereographic projection)."""
    v = [F(RND.randint(-4, 4), RND.randint(1, 3)) for _ in range(n - 1)]
    s = dot(v, v)
    p = [(s - 1) / (s + 1)] + [2 * t / (s + 1) for t in v]
    RND.shuffle(p)
    return tuple(p)


# --------------------------------------------------------------------------
# The Clifford algebra Cl_d: e_i^2 = -1, e_i e_k = -e_k e_i.
# e_I is stored as a bit mask, an element as {mask: coefficient}.
# --------------------------------------------------------------------------

def size(a):
    return bin(a).count("1")


def sign(a, b):
    """e_a e_b = sign(a, b) e_(a xor b)"""
    s, t = size(a & b), a >> 1
    while t:
        s += size(t & b)
        t >>= 1
    return -1 if s & 1 else 1


def clean(x):
    return {k: v for k, v in x.items() if v}


def cmul(x, y):
    r = {}
    for a, u in x.items():
        for b, v in y.items():
            r[a ^ b] = r.get(a ^ b, 0) + sign(a, b) * u * v
    return clean(r)


def star(x):
    """The anti-involution with e_i -> -e_i."""
    return {a: u * (-1) ** (size(a) * (size(a) + 1) // 2) for a, u in x.items()}


def reverse(x):
    """The anti-involution with e_i -> e_i."""
    return {a: u * (-1) ** (size(a) * (size(a) - 1) // 2) for a, u in x.items()}


def cadd(x, y, t=1):
    r = dict(x)
    for k, v in y.items():
        r[k] = r.get(k, 0) + t * v
    return clean(r)


def iota(x):
    return clean({0: x[0], **{1 << i: t for i, t in enumerate(x[1:])}})


def tau(x, d, c):
    """tau_c(a) = Sc(a) + c Sc(omega a), the second term only for d = 3 mod 4."""
    t = F(x.get(0, 0))
    if d % 4 == 3:
        full = (1 << d) - 1
        t += c * sign(full, full) * x.get(full, 0)
    return t


# --------------------------------------------------------------------------
# Quaternions
# --------------------------------------------------------------------------

def qmul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)


def bar(p):
    return (p[0], -p[1], -p[2], -p[3])


def scale(t, q):
    return tuple(t * a for a in q)


def plus(*v):
    return tuple(map(sum, zip(*v)))


ZERO, ONE, I, J, K = ((0, 0, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))


def reading(x, y):
    return (1 + F(dot(x, y))) / 2


# --------------------------------------------------------------------------
# Ranks modulo P: a lower bound for the rational rank.
# --------------------------------------------------------------------------

def modp(q):
    q = F(q)
    return q.numerator % P * pow(q.denominator % P, P - 2, P) % P


def rank_mod(rows):
    rows, r = [list(x) for x in rows], 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        inv = pow(rows[r][c], P - 2, P)
        top = [v * inv % P for v in rows[r][c:]]
        for i in range(r + 1, len(rows)):
            f = rows[i][c]
            if f:
                rows[i][c:] = [(a - f * b) % P for a, b in zip(rows[i][c:], top)]
        r += 1
        if r == len(rows):
            break
    return r


# --------------------------------------------------------------------------
# 1. Lemma 1, the reflection law and the circle law
# --------------------------------------------------------------------------

def check_clifford():
    bad = Bad()
    for d in range(1, 9):
        full = (1 << d) - 1
        for a in range(1 << d):
            anti = any(sign(1 << i, a) == -sign(a, 1 << i) for i in range(d))
            bad.test(anti == (not (a == 0 or (d % 2 and a == full))), (d, a))
    check("d<=8: every e_I except 1 (and omega for odd d) anticommutes with some generator", bad, [])
    check("odd d<=31: omega*=omega and omega^2=1 for d=3 mod 4, omega*=-omega and omega^2=-1 for d=1 mod 4",
          [(star({(1 << d) - 1: 1})[(1 << d) - 1], sign((1 << d) - 1, (1 << d) - 1)) for d in range(1, 32, 2)],
          [((1, 1) if d % 4 == 3 else (-1, -1)) for d in range(1, 32, 2)])
    bad, refl, circ, tri = Bad(), Bad(), Bad(), Bad()
    for d in range(1, 8):
        for _ in range(20):
            x = [RND.randint(-5, 5) for _ in range(d + 1)]
            y = [RND.randint(-5, 5) for _ in range(d + 1)]
            a, b = iota(x), iota(y)
            bad.test(cadd(cmul(star(b), a), cmul(star(a), b)) == clean({0: 2 * dot(x, y)}), (x, y))
            z = [2 * dot(x, y) * s - dot(x, x) * t for s, t in zip(x, y)]
            refl.test(cmul(cmul(a, star(b)), a) == iota(z), (x, y))
        for _ in range(6):
            # orthonormal y, v from a rational reflection of e_0, e_1; angles from rational points
            n = sphere_point(d + 1)
            h = lambda u: tuple(u[k] - 2 * dot(u, n) * n[k] for k in range(d + 1))
            y = h(tuple(int(k == 0) for k in range(d + 1)))
            v = h(tuple(int(k == 1) for k in range(d + 1)))
            (c1, s1), (c2, s2), (c3, s3) = (sphere_point(2) for _ in range(3))
            c12, s12 = c1 * c2 + s1 * s2, s1 * c2 - c1 * s2
            c, s = c12 * c3 - s12 * s3, s12 * c3 + c12 * s3
            pt = lambda a, b: iota([a * p + b * q for p, q in zip(y, v)])
            circ.test(cmul(cmul(pt(c1, s1), star(pt(c2, s2))), pt(c3, s3)) == pt(c, s), (d, y, v))
    check("d<=7: iota(y)*iota(x)+iota(x)*iota(y) = 2<x,y> on 140 integer pairs", bad, [])
    check("d<=7: iota(x)iota(y)*iota(x) = iota(2<x,y>x-|x|^2 y) on 140 integer pairs", refl, [])
    check("d<=7: iota(g(s))iota(g(t))*iota(g(u)) = iota(g(s-t+u)) on 42 rational great circles", circ, [])
    for d, cs in ((2, (0,)), (3, (-1, F(1, 3), 1)), (5, (0,)), (7, (F(-1, 2), 1))):
        for c in cs:
            for _ in range(4):
                a, b = ({RND.randrange(1 << d): RND.randint(-4, 4) for _ in range(6)} for _ in range(2))
                tri.test(tau(cmul(a, b), d, c) == tau(cmul(b, a), d, c)
                         and tau(star(a), d, c) == tau(a, d, c)
                         and tau(cmul(star(a), a), d, c) >= 0, (d, c, a, b))
    check("tau_c(ab)=tau_c(ba), tau_c(a*)=tau_c(a), tau_c(a*a)>=0 for d=2,3,5,7, 28 sample pairs", tri, [])


# --------------------------------------------------------------------------
# 2. Lemma 2: the ranks of the models
# --------------------------------------------------------------------------

def spin_rank(d, c):
    """Rank modulo P of the matrix kappa_c(g, h) for 1 + 2^d + 6 random products of points iota(x)."""
    dim = 1 << d
    full, half, cm = dim - 1, modp(HALF), modp(c)
    right = [[sign(a, 1 << i) for a in range(dim)] for i in range(d)]
    group = []
    for _ in range(dim + 7):
        g = [1] + [0] * full
        for _ in range(d + 2):
            x = [modp(t) for t in sphere_point(d + 1)]
            h = [v * x[0] for v in g]
            for i in range(d):
                b, s, t = 1 << i, right[i], x[i + 1]
                for a in range(dim):
                    h[a ^ b] += s[a] * g[a] * t
            g = [v % P for v in h]
        group.append(g)
    # Sc(h* g) = sum g_a h_a, and Sc(omega h* g) = sum w_a g_(a ^ full) h_a
    twisted = group
    if d % 4 == 3:
        w = [sign(full, full) * star({a: 1})[a] * sign(a, a ^ full) for a in range(dim)]
        twisted = [[(g[a] + cm * w[a] * g[a ^ full]) % P for a in range(dim)] for g in group]
    return rank_mod([[half * (1 + dot(t, h)) % P for h in group] for t in twisted])


def check_ranks():
    for d, c, r in ((1, 0, 3), (2, 0, 5), (3, 1, 5), (3, -1, 5), (3, 0, 9), (3, F(1, 3), 9), (4, 0, 17),
                    (5, 0, 33), (6, 0, 65), (7, 1, 65), (7, -1, 65), (7, HALF, 129), (8, 0, 257)):
        check("Gamma_(%d,%s): a Gram matrix of kappa_c on random products has rank 1+dim A_c = %d" % (d, c, r),
              spin_rank(d, c), r)
    check("1+dim A_c <= 8 with 2<=d<=40 only for d=2 and for d=3, |c|=1",
          [(d, e) for d in range(2, 41) for e in ((d, d - 1) if d % 4 == 3 else (d,)) if 1 + 2 ** e <= 8],
          [(2, 2), (3, 2)])


# --------------------------------------------------------------------------
# 3. Theorem C: copies of the unit quaternions
# --------------------------------------------------------------------------

def pair(a):
    """Cl_3 -> H + H, e_1 -> (i,-i), e_2 -> (j,-j), e_3 -> (k,-k)"""
    out = [ZERO, ZERO]
    for m, u in a.items():
        for s in (0, 1):
            t = ONE
            for i, e in enumerate((I, J, K)):
                if m >> i & 1:
                    t = qmul(t, e if s == 0 else bar(e))
            out[s] = plus(out[s], scale(u, t))
    return out


def reading2(lam):
    return lambda g, h: HALF + lam / 2 * dot(g[0], h[0]) + (1 - lam) / 2 * dot(g[1], h[1])


def tri2(g, h, k):
    return tuple(qmul(qmul(g[s], bar(h[s])), k[s]) for s in (0, 1))


def copy(x):
    return (tuple(x), bar(x))


def check_quaternions():
    hom, tr = Bad(), Bad()
    for _ in range(40):
        a, b = ({m: F(RND.randint(-3, 3)) for m in range(8)} for _ in range(2))
        u, v, w = pair(a), pair(b), pair(cmul(a, b))
        hom.test(all(qmul(u[s], v[s]) == tuple(w[s]) for s in (0, 1)), (a, b))
        for c in (F(-1), F(1, 3), F(1)):
            tr.test(tau(a, 3, c) == (1 - c) / 2 * u[0][0] + (1 + c) / 2 * u[1][0], (a, c))
    check("Cl_3 -> H+H is multiplicative, 40 samples", hom, [])
    check("tau_c(a) = (1-c)/2 Re a_1 + (1+c)/2 Re a_2, 120 samples", tr, [])
    keep, number, mix = Bad(), [], Bad()
    lams = (F(0), F(1, 4), F(1, 2), F(7, 10), F(1))
    for lam in lams:
        k = reading2(lam)
        number.append(k(tri2(copy(I), copy(ONE), copy(J)), copy(K)))
        for _ in range(40):
            x, y, z, u = (sphere_point(4) for _ in range(4))
            keep.test(k(copy(x), copy(y)) == reading(x, y), (lam, x, y))
            xyz, zyx = qmul(qmul(x, bar(y)), z), qmul(qmul(z, bar(y)), x)
            mix.test(k(tri2(copy(x), copy(y), copy(z)), copy(u))
                     == lam * reading(xyz, u) + (1 - lam) * reading(zyx, u), (lam, x, y, z, u))
    check("x -> (x, conj x) preserves the reading for lambda=0,1/4,1/2,7/10,1, 200 pairs", keep, [])
    check("the reading of [ji,j1,jj] against jk equals lambda", number, list(lams))
    check("formula (1): the reading of [jx,jy,jz] against ju is the lambda-mixture, 200 samples", mix, [])
    g = tri2(copy(I), copy(ONE), copy(J))
    check("on Sp(1)^2: j(i.1.j)=(k,-k), [ji,j1,jj]=(k,k), [jj,j1,ji]=(-k,-k)",
          (copy(qmul(I, J)), g, tri2(copy(J), copy(ONE), copy(I))),
          ((K, bar(K)), (K, K), (bar(K), bar(K))))
    bad = Bad()
    for _ in range(50):
        p = sphere_point(2)
        y = (p[0], 0, p[1], 0)
        prod = [cmul(cmul(iota(I), iota(y)), iota(bar(qmul(I, y))))]
        bad.test(pair(prod[0]) == [ONE, qmul(y, y)], y)
    check("iota(i)iota(y)iota((iy)^-1) = (1, y^2) for y in the circle span(1,j), 50 samples", bad, [])
    bad = Bad()
    for _ in range(100):
        g = sphere_point(4)
        # x without k-part and x orthogonal to the k-row of x -> conj(x) g: a 2-dimensional solution space
        a, b = (0, 0, 0, 1), tuple(qmul(bar(e), g)[3] for e in (ONE, I, J, K))
        rows = [b[:3]]
        x = (rows[0][1], -rows[0][0], 0, 0) if (rows[0][0] or rows[0][1]) else ONE
        y = qmul(bar(x), g)
        bad.test(dot(a, x) == 0 and x != ZERO and y[3] == 0 and qmul(x, y) == scale(dot(x, x), g), g)
    check("every unit quaternion is a product of two without k-component, 100 samples", bad, [])
    pts = [(sphere_point(4), sphere_point(4)) for _ in range(15)]
    for lam in (F(1, 2), F(1, 3)):
        check("Sp(1)^2 with lambda=%s has rank 9" % lam,
              rank_mod([[modp(reading2(lam)(a, b)) for b in pts] for a in pts]), 9)


# --------------------------------------------------------------------------
# 4. The main step: operator identities on small circles of the unit quaternions
# --------------------------------------------------------------------------
# Left multiplication by quaternions on a direct sum of six copies of H.  In the copy number b the
# point p cos t + q sin t acts as conj(y(0)) y(t), where y(t) = cos(a_b) k + sin(a_b)(cos t + i sin t).
# This gives M_0, Lambda(p), Lambda(q) with every property used in Steps 3 and 4, and N = sin^2(a_b).

LATITUDES = [(F(1), F(0)), (F(3, 5), F(4, 5)), (F(8, 17), F(15, 17)), (F(-5, 13), F(12, 13)),
             (F(4, 5), F(3, 5)), (F(0), F(1))]


def check_main_step():
    B = len(LATITUDES)
    y0 = [plus(scale(c, K), scale(s, ONE)) for c, s in LATITUDES]
    M0 = [qmul(bar(y), scale(c, K)) for y, (c, s) in zip(y0, LATITUDES)]
    Lp = [qmul(bar(y), scale(s, ONE)) for y, (c, s) in zip(y0, LATITUDES)]
    Lq = [qmul(bar(y), scale(s, I)) for y, (c, s) in zip(y0, LATITUDES)]
    nu = [s * s for c, s in LATITUDES]
    m = lambda u, v: [qmul(a, b) for a, b in zip(u, v)]
    t = lambda u: [bar(a) for a in u]
    lin = lambda *cu: [plus(*[scale(c(n) if callable(c) else c, u[b]) for c, u in cu]) for b, n in enumerate(nu)]
    br = lambda u, v: lin((1, m(u, v)), (-1, m(v, u)))
    one = [ONE] * B
    N = lin((lambda n: n, one))
    zero = lin((0, one))
    Ap, Aq, BB = m(t(M0), Lp), m(t(M0), Lq), m(t(Lp), Lq)
    X = Lq
    Y = lin((lambda n: 1 - n, BB), (lambda n: -n, Aq))
    check("Step 3 on six latitudes: M0+L(p)=1, 1-M0'M0=1-M0M0'=1-sym(M0)=N, L'L=LL'=N, M0'L skew",
          (lin((1, M0), (1, Lp)), lin((1, one), (-1, m(t(M0), M0))), lin((1, one), (-1, m(M0, t(M0)))),
           lin((1, one), (-HALF, M0), (-HALF, t(M0))), m(t(Lp), Lp), m(Lq, t(Lq)),
           lin((1, Ap), (1, t(Ap))), lin((1, Aq), (1, t(Aq)))),
          (one, N, N, N, N, N, zero, zero))
    check("Step 4: [A_p,A_q]=-2(1-N)B, [B,A_p]=-2N A_q, [B,A_q]=2N A_p, B^2=-N^2",
          (br(Ap, Aq), br(BB, Ap), br(BB, Aq), m(BB, BB)),
          (lin((lambda n: -2 * (1 - n), BB)), lin((lambda n: -2 * n, Aq)), lin((lambda n: 2 * n, Ap)),
           lin((lambda n: -n * n, one))))
    second = lin((-1, m(Lp, X)), (lambda n: 2 * n, X), (-1, m(X, t(Lp))))
    check("Step 5: X=L(q)=A_q+B, L(p)=A_p+N, X^2=-N, and -L(p)X+2XXX'-XL(p)'=[X,A_p]=2Y",
          (lin((1, Aq), (1, BB)), lin((1, Ap), (1, N)), m(X, X), m(m(X, X), t(X)), second, br(X, Ap)),
          (Lq, Lp, lin((-1, N)), lin((lambda n: n, X)), lin((2, Y)), lin((2, Y))))
    check("Step 6: [X,Y]=-2N A_p, [X,N A_p]=2N Y, [A_p,Y]=2N(1-N)X",
          (br(X, Y), br(X, lin((lambda n: n, Ap))), br(Ap, Y)),
          (lin((lambda n: -2 * n, Ap)), lin((lambda n: 2 * n, Y)), lin((lambda n: 2 * n * (1 - n), X))))
    # one polynomial s = 1 + t^2 (1-t) r(t) with s(nu) = nu^(-1/2) at all nonzero eigenvalues of N
    nodes = [(n, (1 / s - 1) / (n * n * (1 - n))) for n, (c, s) in zip(nu, LATITUDES) if n not in (0, 1)]

    def r(x):
        out = F(0)
        for a, (u, val) in enumerate(nodes):
            for b, (w, _) in enumerate(nodes):
                if a != b:
                    val *= (x - w) / (u - w)
            out += val
        return out

    s = lambda n: 1 + n * n * (1 - n) * r(n)
    KK = lin((s, X))
    check("Step 6: one polynomial s=1+t^2(1-t)r(t) gives K=s(N)X with K^2=-1 where N>0 and K=0 where N=0",
          (m(KK, KK), KK[0]), ([ZERO] + [scale(-1, ONE)] * (B - 1), ZERO))
    # Step 8 for d>=2: conjugation of L(q) by T(p cos t + r sin t), L(p)=1, L(q)=i, L(r)=j on NV=H
    bad = Bad()
    for _ in range(30):
        c, d = sphere_point(2)
        T = (c, 0, d, 0)
        bad.test(qmul(qmul(T, I), bar(T)) == plus(scale(c * c - d * d, I), scale(2 * c * d, qmul(J, I))), (c, d))
    ji = qmul(J, I)
    check("Step 8: T L(q) T' = cos 2t L(q) + sin 2t L(r)L(q), 30 angles, and [L(r)L(q),L(q)]=-2L(r)",
          (bad, plus(qmul(ji, I), scale(-1, qmul(I, ji)))), ([], scale(-2, J)))
    # the space of polynomials of degree <= 2 on S^d is separated by finitely many points of a small patch
    got = []
    for d in range(1, 6):
        rows = []
        for _ in range((d + 1) * (d + 4) // 2 + 4):
            v = [F(RND.randint(-9, 9), 100) for _ in range(d)]
            q = dot(v, v)
            x = [(1 - q) / (1 + q)] + [2 * a / (1 + q) for a in v]
            rows.append(quadratics(x))
        got.append(rank_mod(rows))
    check("Step 5: for d<=5 finitely many points of a small patch of S^d determine every polynomial of degree 2 on S^d",
          got, [(d + 1) * (d + 4) // 2 for d in range(1, 6)])


# --------------------------------------------------------------------------
# 5. Hypotheses, and structures of least rank
# --------------------------------------------------------------------------

def quadratics(x):
    """All monomials of degree at most 2 at the point x, modulo P."""
    return [modp(z) for z in [1, *x] + [a * b for a, b in combinations(x, 2)] + [a * a for a in x]]


def check_hypotheses():
    units = [scale(s, e) for e in (ONE, I, J, K) for s in (F(1), F(-1))]
    units += [scale(HALF, (a, b, c, d)) for a in (1, -1) for b in (1, -1) for c in (1, -1) for d in (1, -1)]
    check("the 24 quaternion units form a group, and they determine all polynomials of degree 2 on S^3 (dimension 14)",
          (len(set(units)), {qmul(a, bar(b)) for a in units for b in units} == set(units),
           rank_mod([quadratics(x) for x in units])), (24, True, 14))
    f = {0: F(1), 1: F(0), 2: F(0)}  # 1/3 + 2/3 cos(2 pi k/3) on Z/3
    check("d=0: in Z/3 with reading 1/3+2/3 cos(2 pi k/3), kappa(0,1)=0 but [1,0,1]=2, not 0",
          (f[1], (1 - 0 + 1) % 3), (0, 2))
    ca, sa = F(3, 5), F(4, 5)
    beta = sa * sa / 2
    small = lambda x: (sa * x[0], sa * x[1], 0, ca)
    keep, broken = Bad(), 0
    for _ in range(60):
        x, y = sphere_point(2), sphere_point(2)
        keep.test(reading(small(x), small(y)) == 1 - beta + beta * dot(x, y), (x, y))
        z = [2 * dot(x, y) * a - b for a, b in zip(x, y)]
        broken += qmul(qmul(small(x), bar(small(y))), small(x)) != small(z)
    check("a small circle of the unit quaternions has readings 1-b+b cos(s-t), b=8/25, and violates the reflection law",
          (keep, broken > 0), ([], True))
    keep = Bad()
    for _ in range(60):
        x, y = sphere_point(2), sphere_point(2)
        on_s2 = lambda u: (ca, sa * u[0], sa * u[1])
        big = lambda u: (u[0], u[1], 0, 0)
        keep.test((1 + dot(on_s2(x), on_s2(y))) / 2 == 1 - beta + beta * dot(big(x), big(y)), (x, y))
    check("small circle of S^2: same readings as a great circle in Sp(1) with 1-b+b<x,y>, least reading 9/25",
          (keep, 1 - 2 * beta), ([], F(9, 25)))
    half = lambda x: (1, x[0], x[1], x[2])  # sqrt 2 times (1+x)/sqrt 2
    keep, broken = Bad(), 0
    for _ in range(60):
        x, y = sphere_point(3), sphere_point(3)
        keep.test(F(dot(half(x), half(y)), 2) == (1 + dot(x, y)) / 2, (x, y))
        z = [2 * dot(x, y) * a - b for a, b in zip(x, y)]
        broken += scale(HALF, qmul(qmul(half(x), bar(half(y))), half(x))) != half(z)
    check("without kappa>=0: x -> (1+x)/sqrt 2 on S^2 into (Sp(1),<x,y>) keeps readings, violates the reflection law",
          (keep, broken > 0), ([], True))


def check_least_rank():
    check("d<=12: the skew elements of Cl_d have dimension d(d+1)/2 exactly for d<=4",
          [d for d in range(1, 13) if sum(size(a) % 4 in (1, 2) for a in range(1 << d)) == d * (d + 1) // 2],
          [1, 2, 3, 4])
    E = [[[ZERO, scale(-1, ONE)], [ONE, ZERO]]] + [[[ZERO, u], [u, ZERO]] for u in (I, J, K)]
    prod = lambda a, b: [[plus(qmul(a[r][0], b[0][c]), qmul(a[r][1], b[1][c])) for c in (0, 1)] for r in (0, 1)]
    bad = Bad()
    for a in range(4):
        bad.test(all(bar(E[a][c][r]) == scale(-1, E[a][r][c]) for r in (0, 1) for c in (0, 1)), a)
        for b in range(4):
            u, v = prod(E[a], E[b]), prod(E[b], E[a])
            bad.test(all(plus(u[r][c], v[r][c]) == scale(-2 * (a == b and r == c), ONE)
                         for r in (0, 1) for c in (0, 1)), (a, b))
    check("d=4: the four 2x2 quaternion matrices are skew-Hermitian and satisfy the relations of Cl_4", bad, [])
    bad = Bad()
    for d in range(1, 9):
        for _ in range(5):
            g = {0: F(1)}
            for _ in range(4):
                g = cmul(g, iota(sphere_point(d + 1)))
            bad.test(all(size(a) <= 1 for a in cmul(g, reverse(g))), d)
    check("d<=8: g g^rev lies in the span of 1, e_1, ..., e_d for 40 products g of four points iota(x)", bad, [])
    u = {0: F(3, 5), 31: F(4, 5)}  # cos t + e_1 e_2 e_3 e_4 e_5 sin t
    check("d>=5: u = 3/5 + 4/5 e_12345 has u*u = 1 and u u^rev = -7/25 + 24/25 e_12345",
          (cmul(star(u), u), cmul(u, reverse(u))), ({0: 1}, {0: F(-7, 25), 31: F(24, 25)}))
    # d=7, |c|=1: P = product of (1+e_S)/2 for the 4-subsets S of a simplex code
    words = [0b0001111, 0b0110011, 0b1010101]
    proj = {0: F(1)}
    for w in words:
        proj = cmul(proj, {0: HALF, w: HALF})
    refl = cadd({0: F(1)}, proj, -2)
    check("d=7: P=P*=P^2, r=1-2P has r*r=1, and tau_c(P)=1/8 for c=1,-1",
          (cmul(proj, proj) == proj, star(proj) == proj, cmul(star(refl), refl), tau(proj, 7, 1), tau(proj, 7, -1)),
          (True, True, {0: 1}, F(1, 8), F(1, 8)))
    omega = {127: F(1)}
    multiples = [{}] + [clean({a: s * v for a, v in x.items()}) for x in (proj, cmul(omega, proj)) for s in (1, -1)]
    corners = [cmul(cmul(proj, {a: F(1)}), proj) for a in range(128)]
    check("d=7: P e_I P is 0, +-P or +-omega P for all 128 basis elements e_I",
          [a for a in range(128) if corners[a] not in multiples], [])
    e16 = {0b100001: F(1)}
    check("u e_1 e_6 u* = -7/25 e_1 e_6 + 24/25 e_12345 e_1 e_6, and the last product is e_23456 up to sign",
          (cmul(cmul(u, e16), star(u)), [a for a in cmul({31: F(1)}, e16)]),
          (cadd({0b100001: F(-7, 25)}, cmul({31: F(24, 25)}, e16)), [0b111110]))


# --------------------------------------------------------------------------
# 6. Numerical search (floating point): finitely many points with the readings of a sphere
# --------------------------------------------------------------------------

def solve(a, b):
    """Cholesky solution of a x = b for a symmetric positive definite matrix."""
    n = len(b)
    low = []
    for i in range(n):
        row = []
        for j in range(i + 1):
            t = a[i][j] - sum(map(times, row, low[j] if j < i else row))
            row.append(math.sqrt(t) if i == j else t / low[j][j])
        low.append(row)
    y = []
    for i in range(n):
        y.append((b[i] - sum(map(times, low[i], y))) / low[i][i])
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (y[i] - sum(low[k][i] * x[k] for k in range(i + 1, n))) / low[i][i]
    return x


def search(target, const, linear, square, rnd, steps=150):
    """Levenberg-Marquardt for points g_a of Sp(1)^k with
    const + sum linear_i s_i + sum square_i (4 s_i^2 - 1)/3 = target_ab,  s_i = <g_ai, g_bi>."""
    n, k = len(target), len(linear)
    unit = lambda q: scale(1 / math.sqrt(dot(q, q)), q)
    pairs = list(combinations(range(n), 2))
    value = lambda s: const + sum(w * t + v * (4 * t * t - 1) / 3 for w, v, t in zip(linear, square, s))
    inner = lambda g, a, b: [dot(g[a][i], g[b][i]) for i in range(k)]
    g = [[unit(tuple(rnd.gauss(0, 1) for _ in range(4))) for _ in range(k)] for _ in range(n)]
    cost = lambda g: [value(inner(g, a, b)) - target[a][b] for a, b in pairs]
    res = cost(g)
    err, damp, dim = dot(res, res), 1e-2, 3 * k * n
    for _ in range(steps):
        normal = [[0.0] * dim for _ in range(dim)]
        grad = [0.0] * dim
        for (a, b), e in zip(pairs, res):
            s = inner(g, a, b)
            entries = []
            for i in range(k):
                slope = linear[i] + square[i] * 8 * s[i] / 3
                for u, h, o in ((a, g[a][i], g[b][i]), (b, g[b][i], g[a][i])):
                    w = qmul(bar(h), o)  # <h v, o> = <v, conj(h) o> for imaginary v
                    entries += [(3 * (k * u + i) + c, slope * w[c + 1]) for c in range(3)]
            for p, x in entries:
                grad[p] += x * e
                row = normal[p]
                for q, z in entries:
                    row[q] += x * z
        done = True
        for _ in range(10):
            step = solve([row[:p] + [row[p] + damp] + row[p + 1:] for p, row in enumerate(normal)], grad)
            new = [[unit(plus(h, qmul(h, (0, *[-t for t in step[3 * (k * a + i):3 * (k * a + i) + 3]]))))
                    for i, h in enumerate(g[a])] for a in range(n)]
            r2 = cost(new)
            e2 = dot(r2, r2)
            if e2 < err:
                g, res, err, damp, done = new, r2, e2, max(damp / 5, 1e-13), False
                break
            damp *= 4
        if done or err < 1e-26:
            break
    return g, max(map(abs, res)), value


def check_search():
    rnd = random.Random(5)
    arc = [[0.5 + 0.5 * math.cos(0.3 * (a - b)) for b in range(7)] for a in range(7)]
    for name, const, linear, square, starts in (("SO(3) with 1/4+3/4 tr/3", 0.25, [0.0], [0.75], 6),
                                                ("Sp(1)xSO(3) with 3/8+1/4 Re+3/8 tr/3", 0.375, [0.25, 0.0],
                                                 [0.0, 0.375], 6)):
        found, defect = 0, 0.0
        for _ in range(starts):
            g, miss, value = search(arc, const, linear, square, rnd)
            if miss < 1e-9:
                found += 1
                for a in range(1, 6):
                    turn = [qmul(qmul(g[a][i], bar(g[a - 1][i])), g[a][i]) for i in range(len(linear))]
                    defect = max(defect, abs(1 - value([dot(t, h) for t, h in zip(turn, g[a + 1])])))
        check("search, 7 points of an arc in %s: solutions found, all obey the reflection law" % name,
              (found >= 3, defect < 1e-6), (True, True))
    pts = [(1.0, 0.0, 0.0, 0.0)]
    while len(pts) < 15:
        v = (1.0, *(rnd.gauss(0, 0.7) for _ in range(3)))
        pts.append(scale(1 / math.sqrt(dot(v, v)), v))
    patch = [[0.5 + 0.5 * dot(x, y) for y in pts] for x in pts]
    for weights, allowed in (((0.25, 0.25), (0, 0.5, 1)), ((0.35, 0.15), (0, 0.3, 0.7, 1))):
        found, worst, off = 0, 0.0, 0.0
        for _ in range(6):
            g, miss, value = search(patch, 0.5, list(weights), [0.0, 0.0], rnd)
            if miss >= 1e-10:
                continue
            found += 1
            lhs, rhs = [], []
            for _ in range(400):
                x, y, z, u = (rnd.randrange(15) for _ in range(4))
                one = dot(qmul(qmul(pts[x], bar(pts[y])), pts[z]), pts[u])
                two = dot(qmul(qmul(pts[z], bar(pts[y])), pts[x]), pts[u])
                prod = [qmul(qmul(g[x][i], bar(g[y][i])), g[z][i]) for i in (0, 1)]
                lhs.append((one - two) / 2)
                rhs.append(value([dot(prod[i], g[u][i]) for i in (0, 1)]) - (1 + two) / 2)
            lam = dot(lhs, rhs) / dot(lhs, lhs)
            worst = max(worst, max(abs(b - lam * a) for a, b in zip(lhs, rhs)))
            off = max(off, min(abs(lam - t) for t in allowed))
        check("search, 15 points of S^3 in Sp(1)^2, weights %s: solutions found, each fits formula (1) with lambda in %s"
              % (weights, allowed), (found >= 2, worst < 1e-3, off < 1e-3), (True, True, True))


def main():
    check_clifford()
    check_ranks()
    check_quaternions()
    check_main_step()
    check_hypotheses()
    check_least_rank()
    check_search()
    print("%d checks, %d failures" % (CHECKS, FAILURES))
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
