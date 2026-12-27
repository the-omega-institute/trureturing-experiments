#!/usr/bin/env python3
"""Finite checks for oriented-quartic-cover.md (python-flint 0.9.0, exact arithmetic).

For the four original anchors of squared length 7884:
 1. the residual D has det D = (169/11)^2, the characteristic cubic of DQ is
    irreducible with non-square discriminant (Galois group S3);
 2. on the conic of first directions l^T K l = 0, parametrized through a rational
    point, N = l^T Q l and B = -l^T H adj(K) H l are coprime separable quartics;
 3. at p = 181 and p = 457 (good, the cubic splits): three Moebius involutions
    mod p preserve N/B and form a Klein four-group; each quotient of
    w^2 = N/B is a genus one curve, and with E_B: w^2 = B and E_N: w^2 = N the five
    Frobenius traces and the square classes of t^2 - 4p are those of the note;
 4. the sum and the sum of squares of the three quotient traces agree with the
    point counts of w^2 = NB over F_p and F_{p^2}.
Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-tight-frames/oriented-quartic-cover.py
"""
from fractions import Fraction as F
from math import gcd

from flint import fmpq, fmpq_poly, fmpz_poly, nmod_poly

from seven_slot import V, Checker, legendre, squarefree

T = Checker()


# ---------- exact linear algebra over Q (Fractions) ----------
def mmul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def adj3(m):
    c = [[(m[(j + 1) % 3][(i + 1) % 3] * m[(j + 2) % 3][(i + 2) % 3]
           - m[(j + 1) % 3][(i + 2) % 3] * m[(j + 2) % 3][(i + 1) % 3]) for j in range(3)]
         for i in range(3)]
    return c


def inv3(m):
    d = det3(m)
    return [[x / d for x in r] for r in adj3(m)]


I3 = [[F(int(i == j)) for j in range(3)] for i in range(3)]
G4 = [[F(sum(q * V[k][i] * V[k][j] for k, q in enumerate((1, 7, 7))), 7884)
       for j in range(4)] for i in range(4)]
Q = [r[:3] for r in G4[:3]]
v = [sum(inv3(Q)[i][k] * G4[k][3] for k in range(3)) for i in range(3)]
Qi = inv3(Q)
D = [[F(7, 3) * Qi[i][j] - I3[i][j] - v[i] * v[j] for j in range(3)] for i in range(3)]
H = inv3(D)
K = [[Q[i][j] - H[i][j] for j in range(3)] for i in range(3)]
DQ = mmul(D, Q)

T.eq("det D", det3(D), F(169, 11) ** 2)

cf = [-det3(DQ), sum(DQ[i][i] * DQ[j][j] - DQ[i][j] * DQ[j][i] for i in range(3) for j in range(i + 1, 3)),
      -sum(DQ[i][i] for i in range(3)), F(1)]
den = 1
for c in cf:
    den = den * c.denominator // gcd(den, c.denominator)
cz = [int(c * den) for c in cf]
g = 0
for c in cz:
    g = gcd(g, c)
specz = fmpz_poly([c // g for c in cz])
T.eq("primitive characteristic cubic of DQ", [int(c) for c in specz.coeffs()][::-1],
     [1701560358, -5104681074, 4531531137, -1010431058])
a3, a2, a1, a0 = [int(c) for c in specz.coeffs()][::-1]
disc = (18 * a3 * a2 * a1 * a0 - 4 * a2 ** 3 * a0 + a2 ** 2 * a1 ** 2
        - 4 * a3 * a1 ** 3 - 27 * a3 ** 2 * a0 ** 2)
T("characteristic cubic irreducible over Q", len(specz.factor()[1]) == 1 and specz.factor()[1][0][1] == 1)
T.eq("squarefree class of its discriminant (not a square)", squarefree(disc), 110407250626798019)

# ---------- the conic of first directions and the quartics N, B ----------
l0 = [F(-91313, 131877), F(-109047, 131877), F(1)]


def qform(m, a, b):
    return sum(a[i] * m[i][j] * b[j] for i in range(3) for j in range(3))


T.eq("l0 lies on the conic l^T K l = 0", qform(K, l0, l0), 0)


def pq(c):
    return fmpq_poly([fmpq(F(c).numerator, F(c).denominator)])


x = fmpq_poly([0, 1])


s = [pq(1), x, pq(0)]
Kp = [[pq(c) for c in r] for r in K]
sKs = sum(s[i] * Kp[i][j] * s[j] for i in range(3) for j in range(3))
l0Ks = sum(pq(l0[i]) * Kp[i][j] * s[j] for i in range(3) for j in range(3))
l = [sKs * pq(l0[i]) - 2 * l0Ks * s[i] for i in range(3)]
T("parametrized conic: l(x)^T K l(x) = 0", sum(l[i] * Kp[i][j] * l[j] for i in range(3) for j in range(3)) == 0)
R = mmul(mmul(H, adj3(K)), H)
N = sum(l[i] * pq(Q[i][j]) * l[j] for i in range(3) for j in range(3))
B = -sum(l[i] * pq(R[i][j]) * l[j] for i in range(3) for j in range(3))
NB = N * B
T("N and B are quartics", N.degree() == 4 and B.degree() == 4)
T("N and B separable and coprime (simple, disjoint zeros)",
  NB.gcd(NB.derivative()).degree() == 0)


def zpoly(P):
    d = P.denom()
    c = [int(a * d) for a in P.coeffs()]
    return fmpz_poly(c)


Nz, Bz = zpoly(N), zpoly(B)
NBz = Nz * Bz


# ---------- arithmetic mod p ----------
def red(P, p):
    return nmod_poly([int(c) % p for c in P.coeffs()], p)


def roots(P, p):
    return [r for r in range(p) if int(P(r)) == 0]


def trace_quartic(P, p):
    """a_p of the genus one curve w^2 = P(t), P squarefree of degree 3 or 4 mod p."""
    sm = sum(legendre(int(P(t)), p) for t in range(p))
    if P.degree() == 4:
        sm += legendre(int(P.coeffs()[4]), p)
    return -sm


def homog_eval(P, X, Y, deg):
    """P(X/Y)*Y^deg for nmod_poly coefficients, X, Y nmod_poly."""
    out = 0 * X
    cs = P.coeffs() + [0] * (deg + 1 - len(P.coeffs()))
    for i, c in enumerate(cs):
        out += int(c) * X ** i * Y ** (deg - i)
    return out


def solve_null(rows, n, p):
    """Basis of the null space mod p of the matrix with the given rows (n columns)."""
    a = [r[:] for r in rows]
    piv = []
    rk = 0
    for col in range(n):
        pr = next((i for i in range(rk, len(a)) if a[i][col] % p), None)
        if pr is None:
            continue
        a[rk], a[pr] = a[pr], a[rk]
        inv = pow(a[rk][col], -1, p)
        a[rk] = [x * inv % p for x in a[rk]]
        for i in range(len(a)):
            if i != rk and a[i][col] % p:
                f = a[i][col]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[rk])]
        piv.append(col)
        rk += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        vec = [0] * n
        vec[fc] = 1
        for i, pc in enumerate(piv):
            vec[pc] = (-a[i][fc]) % p
        basis.append(vec)
    return basis


def count_fp2(P, p):
    """Number of points of the smooth model of w^2 = P over F_{p^2}, deg P = 8."""
    nu = next(a for a in range(2, p) if legendre(a, p) == -1)
    cs = [int(c) for c in P.coeffs()][::-1]
    total = 0
    for a in range(p):
        for b in range(p):
            ra, rb = 0, 0
            for c in cs:
                ra, rb = (ra * a + rb * b * nu + c) % p, (ra * b + rb * a) % p
            nm = (ra * ra - nu * rb * rb) % p
            total += 1 + legendre(nm, p)
    return total + 2          # leading coefficient is a square in F_{p^2}


EXPECTED = {181: ([-10, -18], [22, 6, -2], [-39, -1], [-15, -43, -5]),
            457: ([-22, -14], [-10, -34, -38], [-21, -102], [-3, -42, -6])}
classes = {}
for p, (tBN, tA, cBN, cA) in EXPECTED.items():
    Np, Bp, NBp, sp = red(Nz, p), red(Bz, p), red(NBz, p), red(specz, p)
    T("p = %d: good (NB separable of degree 8 mod p) and the cubic splits into three roots" % p,
      NBp.degree() == 8 and NBp.gcd(NBp.derivative()).degree() == 0 and len(roots(sp, p)) == 3)
    tB, tN = trace_quartic(Bp, p), trace_quartic(Np, p)
    # a fibre of u = N/B with four rational points
    fib = None
    for u0 in range(1, p):
        P = Np - u0 * Bp
        rs = roots(P, p)
        if len(rs) == 4:
            fib = rs
            break
    t1 = fib[0]
    invs = []
    for j in (1, 2, 3):
        a_, b_ = t1, fib[j]
        c_, d_ = [fib[k] for k in (1, 2, 3) if k != j]
        al = (a_ * b_ - c_ * d_) % p
        ga = (a_ + b_ - c_ - d_) % p
        be = (ga * a_ * b_ - al * (a_ + b_)) % p
        invs.append((al, be, ga))
    tt = nmod_poly([0, 1], p)
    ok_inv = True
    for al, be, ga in invs:
        X, Y = al * tt + be, ga * tt - al
        lhs = homog_eval(Np, X, Y, 4) * Bp - homog_eval(Bp, X, Y, 4) * Np
        ok_inv = ok_inv and lhs == 0 and (al * al + be * ga) % p != 0
    T("p = %d: three Moebius involutions swapping a fibre of N/B in pairs preserve N/B" % p, ok_inv)

    def mat(g):
        al, be, ga = g
        return [[al, be], [ga, (-al) % p]]

    def mm(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(2)) % p for j in range(2)] for i in range(2)]

    def proportional(a, b):
        fa = [a[0][0], a[0][1], a[1][0], a[1][1]]
        fb = [b[0][0], b[0][1], b[1][0], b[1][1]]
        return all((fa[i] * fb[j] - fa[j] * fb[i]) % p == 0 for i in range(4) for j in range(4))
    m1, m2, m3 = [mat(g) for g in invs]
    T("p = %d: the involutions commute and g1 g2 = g3 (Klein four-group)" % p,
      proportional(mm(m1, m2), m3) and proportional(mm(m2, m1), m3))
    tq = []
    genus_ok = True
    for al, be, ga in invs:
        rows = []
        for t in range(p):
            if (ga * t - al) % p == 0 or int(Bp(t)) == 0:
                continue
            tau = (ga * t * t + be) * pow(ga * t - al, -1, p) % p
            u = int(Np(t)) * pow(int(Bp(t)), -1, p) % p
            rows.append([1, tau, tau * tau % p, (-u) % p, (-u * tau) % p, (-u * tau * tau) % p])
            if len(rows) == 40:
                break
        ns = solve_null(rows, 6, p)
        if len(ns) != 1:
            genus_ok = False
            continue
        num = nmod_poly(ns[0][:3], p)
        den = nmod_poly(ns[0][3:], p)
        q = num * den
        genus_ok = genus_ok and q.degree() in (3, 4) and q.gcd(q.derivative()).degree() == 0
        tq.append(trace_quartic(q, p))
    T("p = %d: N/B = R(tau) with R of degree two on each quotient line, and w^2 = R(tau) has genus one" % p,
      genus_ok and len(tq) == 3)
    T.eq("p = %d: traces of E_B, E_N" % p, [tB, tN], tBN)
    T.eq("p = %d: traces of the three quotients of w^2 = NB (sorted)" % p, sorted(tq, reverse=True),
         sorted(tA, reverse=True))
    ts = [tB, tN] + tq
    cls = [squarefree(t * t - 4 * p) for t in ts]
    T.eq("p = %d: square classes of t^2 - 4p" % p, sorted(cls), sorted(cBN + cA))
    T("p = %d: all five reductions ordinary and the five fields distinct" % p,
      all(t % p for t in ts) and len(set(cls)) == 5)
    classes[p] = set(cls)
    # consistency with w^2 = NB over F_p and F_{p^2}
    a1 = -sum(legendre(int(NBp(t)), p) for t in range(p)) - legendre(int(NBp.coeffs()[8]), p)
    T.eq("p = %d: trace of w^2 = NB over F_p equals the sum of the three" % p, a1, sum(tq))
    n2 = count_fp2(NBp, p)
    T.eq("p = %d: #(w^2 = NB)(F_{p^2}) = p^2 + 1 + 6p - sum t_i^2" % p, n2,
         p * p + 1 + 6 * p - sum(t * t for t in tq))

T("the two sets of endomorphism fields are disjoint (no CM)", not (classes[181] & classes[457]))
T.finish()
