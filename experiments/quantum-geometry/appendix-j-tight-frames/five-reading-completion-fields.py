#!/usr/bin/env python3
"""Exact checks for five-reading-completion-fields.md: odd-degree elimination for
the six deletions, the reflected anchors, the quadratic table, the Jacobians of
the curves of directions and unit columns, and the determinants used for the
tables of every even degree.

Requires python-flint 0.9.0. Run from the repository root:
    python experiments/quantum-geometry/appendix-j-tight-frames/five-reading-completion-fields.py
"""
from fractions import Fraction as Fr
from math import comb, gcd, isqrt

from flint import fmpq, fmpq_mpoly_ctx, fmpq_poly, fmpz_poly

from seven_slot import SCALES, V, Checker, det, gram, hilbert, is_prime

check = Checker()
R3 = range(3)
G = gram()
X = fmpq_poly([0, 1])
ONE, ZERO = fmpq_poly([1]), fmpq_poly([0])
q = [[Fr(1, 7884), 0, 0], [0, Fr(7, 7884), 0], [0, 0, Fr(7, 7884)]]
qinv = [[Fr(7884), 0, 0], [0, Fr(7884, 7), 0], [0, 0, Fr(7884, 7)]]


def q_(z):
    z = Fr(z)
    return fmpq(z.numerator, z.denominator)


def mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]


def mv(a, v):
    return [sum(a[i][k] * v[k] for k in range(len(v))) for i in range(len(a))]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def adj3(m):
    c = lambda i, j: (m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3]
                      - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3])
    return [[c(j, i) for j in R3] for i in R3]


def inv3(m):
    d = det(m)
    return [[z / d for z in row] for row in adj3(m)]


def qdot(a, b):
    return sum(q[k][k] * a[k] * b[k] for k in R3)


def col(i):
    return [Fr(V[k][i]) for k in R3]


def is_square(z):
    z = Fr(z)
    n = z.numerator * z.denominator
    return n >= 0 and isqrt(n) ** 2 == n


def primitive(coeffs):
    den = 1
    for c in coeffs:
        c = Fr(c)
        den = den * c.denominator // gcd(den, c.denominator)
    z = [int(Fr(c) * den) for c in coeffs]
    g = 0
    for c in z:
        g = gcd(g, c)
    return [c // g for c in z]


def legendre_or_zero(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def no_root_mod(z, p):
    return z[-1] % p != 0 and all(sum(c * pow(t, e, p) for e, c in enumerate(z)) % p
                                  for t in range(p))


def vpz(n, p):
    if n == 0:
        return None
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def ainv(a2, a4, a6):
    """c4, c6 of y^2 = x^3 + a2 x^2 + a4 x + a6."""
    b2, b4, b6 = 4 * a2, 2 * a4, 4 * a6
    return b2 * b2 - 24 * b4, -b2 ** 3 + 36 * b2 * b4 - 216 * b6


def isomorphic(c, d):
    """Curves with invariants c = (c4, c6), d = (c4', c6'), all nonzero, are
    isomorphic over Q iff c4' = u^4 c4 and c6' = u^6 c6 for a rational u."""
    (c4, c6), (d4, d6) = map(lambda t: (Fr(t[0]), Fr(t[1])), (c, d))
    u2 = (d6 / c6) / (d4 / c4)
    return is_square(u2) and u2 * u2 == d4 / c4


print("# 1. odd-degree elimination for the six deletions")
ctx = fmpq_mpoly_ctx.get(("x", "y"), "lex")
x, y = ctx.gens()


def det_m(m):
    if len(m) == 1:
        return m[0][0]
    s = 0
    for j in range(len(m)):
        t = m[0][j] * det_m([row[:j] + row[j + 1:] for row in m[1:]])
        s = s + t if j % 2 == 0 else s - t
    return s


def missing_square_poly(Dxy, r):
    """f(z) = Res_x(Res_y(D, y^2 - r), x^2 - z), or Res_x(D(x, 1), x^2 - z) for r = 1."""
    e, o = [fmpq(0)] * 5, [fmpq(0)] * 5
    for (ex, ey), c in Dxy.to_dict().items():
        w = c * q_(r) ** (ey // 2)
        if ey % 2 == 0:
            e[ex] += w
        else:
            o[ex] += w
    E, O = fmpq_poly(e), fmpq_poly(o)
    g = E + O if r == 1 else E * E - q_(r) * O * O
    ge, go = fmpq_poly(g.coeffs()[0::2]), fmpq_poly(g.coeffs()[1::2])
    return ge * ge - X * go * go


pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
for i, j in pairs:
    k, l = [t for t in range(4) if t not in (i, j)]
    per = [i, j, k, l]
    g = [[G[per[a]][per[b]] for b in range(4)] for a in range(4)]
    excluded, orig = 0, None
    for r in SCALES:
        for su in (1, -1):
            for sv in (1, -1):
                M = [[ctx.from_dict({(0, 0): 1}) if a == b else None for b in range(4)] for a in range(4)]
                for a in range(4):
                    for b in range(a + 1, 4):
                        if (a, b) == (0, 1):
                            ent = x
                        else:
                            s = su if (a, b) == (0, 3) else sv if (a, b) == (1, 3) else 1
                            ent = y * q_(g[a][b] * s)
                        M[a][b] = M[b][a] = ent
                f = missing_square_poly(det_m(M), r)
                if r == 1 and su == 1 and sv == 1:
                    orig = f
                    continue
                z = primitive([Fr(int(c.p), int(c.q)) for c in f.coeffs()])
                deg_ok = f.degree() == (2 if r == 1 else 4)
                if deg_ok and any(no_root_mod(z, p) for p in (17, 19, 137)):
                    excluded += 1
    check("deletion %d%d: the 15 other branches give f of degree 2 or 4 with no root mod 17, 19 "
          "or 137" % (i + 1, j + 1), excluded == 15)
    # the original branch: two rational roots, the original entry and its reflection
    a, b = col(k), col(l)
    vj = col(j)
    gm = [[qdot(a, a), qdot(a, b)], [qdot(b, a), qdot(b, b)]]
    dg = gm[0][0] * gm[1][1] - gm[0][1] ** 2
    ra = [qdot(a, vj), qdot(b, vj)]
    c0 = (gm[1][1] * ra[0] - gm[0][1] * ra[1]) / dg
    c1 = (-gm[0][1] * ra[0] + gm[0][0] * ra[1]) / dg
    w = [2 * (c0 * a[t] + c1 * b[t]) - vj[t] for t in R3]
    x0, x1 = G[i][j] ** 2, qdot(col(i), w) ** 2
    check("deletion %d%d: the original branch has f proportional to (z - %s)(z - %s)" % (i + 1, j + 1, x0, x1),
          orig.degree() == 2 and orig(q_(x0)) == 0 and orig(q_(x1)) == 0 and x0 != x1)

print("# 2. the reflected anchors")
witness = {(0, 1): "det", (0, 2): "quartic", (0, 3): 5, (1, 2): 35773957, (1, 3): 19, (2, 3): 19}
for i, j in pairs:
    k, l = [t for t in range(4) if t not in (i, j)]
    a, b, vj = col(k), col(l), col(j)
    gm = [[qdot(a, a), qdot(a, b)], [qdot(b, a), qdot(b, b)]]
    dg = gm[0][0] * gm[1][1] - gm[0][1] ** 2
    ra = [qdot(a, vj), qdot(b, vj)]
    c0 = (gm[1][1] * ra[0] - gm[0][1] * ra[1]) / dg
    c1 = (-gm[0][1] * ra[0] + gm[0][0] * ra[1]) / dg
    w = [2 * (c0 * a[t] + c1 * b[t]) - vj[t] for t in R3]
    cols = [col(t) for t in range(4)]
    cols[j] = w
    tag = "reflection %d%d" % (i + 1, j + 1)
    U = [[qdot(cols[r], cols[s]) for s in range(4)] for r in range(4)]
    indep = all(det([[cols[t][rr] for t in tri] for rr in R3]) != 0
                for tri in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)))
    cross = [U[0][2] * U[1][3] - U[0][3] * U[1][2], U[0][1] * U[2][3] - U[0][3] * U[2][1],
             U[0][1] * U[3][2] - U[0][2] * U[3][1]]
    check(tag + ": w is a unit vector, any three anchors are independent and the three cross "
          "Gram minors are nonzero", qdot(w, w) == 1 and indep and all(c != 0 for c in cross))
    D = [[Fr(7, 3) * qinv[r][s] - sum(cc[r] * cc[s] for cc in cols) for s in R3] for r in R3]
    if witness[(i, j)] == "det":
        check.eq(tag + ": det D < 0, so D = ZZ^T has no real solution", det(D), Fr(-186320370432, 25))
        continue
    H = inv3(D)
    K = [[q[r][s] - H[r][s] for s in R3] for r in R3]
    if witness[(i, j)] != "quartic":
        p = witness[(i, j)]
        # Lagrange diagonalization of K over Q
        A = [row[:] for row in K]
        dgl = []
        for s in R3:
            if A[s][s] == 0:
                t = next(t for t in range(s + 1, 3) if A[t][t] != 0)
                A[s], A[t] = A[t], A[s]
                for row in A:
                    row[s], row[t] = row[t], row[s]
            dgl.append(A[s][s])
            for t in range(s + 1, 3):
                fct = A[t][s] / A[s][s]
                for kk in R3:
                    A[t][kk] -= fct * A[s][kk]
        a1, a2, a3 = dgl
        check(tag + ": the cone l^T K l = 0 has no point over Q_%d" % p,
              is_prime(p) and hilbert(-a1 * a3, -a2 * a3, p) == -1)
        continue
    # deletion 13: the cone has a rational point; the direction quartic has no Q_P point
    den = 1
    for row in K + H:
        for z in row:
            den = den * z.denominator // gcd(den, z.denominator)
    kk = [[int(z * den) for z in row] for row in K]
    hh = [[int(z * den) for z in row] for row in H]
    gk = gcd(*[z for row in kk for z in row])
    gh = gcd(*[z for row in hh for z in row])
    kk = [[z // gk for z in row] for row in kk]
    hh = [[z // gh for z in row] for row in hh]
    u = [21331951022670707, 790021568945986, 365148551136577]
    check(tag + ": u lies on the cone", sum(kk[r][s] * u[r] * u[s] for r in R3 for s in R3) == 0)
    bb = [X, ONE, ZERO]
    ukb = sum(u[r] * kk[r][s] * bb[s] for r in R3 for s in R3)
    bkb = sum(kk[r][s] * bb[r] * bb[s] for r in R3 for s in R3)
    L = [2 * ukb * bb[r] - bkb * u[r] for r in R3]
    M = mm(mm(hh, adj3(kk)), hh)
    F = -sum(M[r][s] * L[r] * L[s] for r in R3 for s in R3)
    P = 1204882472333929
    co = [int(c) for c in F.coeffs()]
    v0 = [vpz(c, P) for c in co]
    co = [c // P ** 2 for c in co]
    r0 = -657383775640374
    red = [(c // P) % P for c in co]
    target = [(red[4] * comb(4, t) * pow(-r0, 4 - t, P)) % P for t in range(5)]
    shifted = [sum(co[t] * comb(t, s) * r0 ** (t - s) * P ** s for t in range(s, 5)) for s in range(5)]
    on_cone = sum(kk[r][s] * L[r] * L[s] for r in R3 for s in R3) == 0
    check(tag + ": P = 1204882472333929 is prime and the direction quartic F has all "
          "coefficients of valuation 3", on_cone and is_prime(P) and F.degree() == 4 and v0 == [3] * 5)
    check(tag + ": F/P^3 = c (x - r0)^4 mod P with c a unit, r0 = -657383775640374",
          red[4] != 0 and red == target)
    check.eq(tag + ": valuations of the coefficients of F(r0 + P X)/P^2", [vpz(c, P) for c in shifted],
             [3, 4, 4, 5, 5])

print("# 3. the quadratic table")
K = [[840, 1191, -127], [1191, -1764, 1210], [-127, 1210, 924]]
R = [[73, 59, 25], [-22, 10, 26], [-11, 5, -25]]
u = [442, -140, 525]
A = dot(u, u)
d = -dot(u, mv(adj3(K), u))
check("u^T K u = 0, A = 490589 = 11*103*433, d = 497238132889 = 31799*15636911",
      dot(u, mv(K, u)) == 0 and A == 490589 == 11 * 103 * 433 and d == 497238132889 == 31799 * 15636911
      and all(is_prime(p) for p in (11, 103, 433, 31799, 15636911)))
N = [[Fr(int(i == j)) - Fr(u[i] * u[j], A) for j in R3] for i in R3]
J = [[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]]
W = mm(mm(mm(N, K), N), J)
check("W = NKNJ is symmetric and W^2 = dN", all(W[i][j] == W[j][i] for i in R3 for j in R3)
      and mm(W, W) == [[d * N[i][j] for j in R3] for i in R3])
Rt = [list(r) for r in zip(*R)]
hs = [[sum(Rt[a][k] * q[k][k] * V[k][i] for k in R3) for a in R3] for i in range(4)]
Ru = mv(R, u)
hs.append([sum(Rt[a][k] * q[k][k] * Ru[k] for k in R3) for a in R3])
sg = [(lambda s: (s > 0) - (s < 0))(dot(h, mv(W, h))) for h in hs]
check.eq("signs of h_i^T W h_i for the four anchors and the fifth column", sg, [1, -1, 1, -1, -1])
bq = [X, ONE, ZERO]
uKq = sum(u[i] * K[i][j] * bq[j] for i in R3 for j in R3)
lq = [sum(K[i][j] * bq[i] * bq[j] for i in R3 for j in R3) * u[i] - 2 * uKq * bq[i] for i in R3]
dq = -sum(adj3(K)[i][j] * lq[i] * lq[j] for i in R3 for j in R3)


def real_roots(f):
    f = f / f.gcd(f.derivative())
    seq = [f, f.derivative()]
    while seq[-1].degree() > 0:
        seq.append(-(seq[-2] % seq[-1]))
    ch = lambda sgn: (lambda s: sum(a != b for a, b in zip(s, s[1:])))(
        [z > 0 for z in (g[g.degree()] * sgn ** g.degree() for g in seq) if z != 0])
    return ch(-1) - ch(1)


check("d(l) = -l^T adj(K) l is positive on the whole real cone (no real root, positive leading "
      "coefficient)", dq.degree() == 4 and real_roots(dq) == 0 and dq[4] > 0)
e = [140, 442, 0]
f = [u[1] * e[2] - u[2] * e[1], u[2] * e[0] - u[0] * e[2], u[0] * e[1] - u[1] * e[0]]
a2_, b1_, c0_ = dot(f, mv(K, f)), 2 * dot(e, mv(K, f)), dot(e, mv(K, e))
ee, ff = dot(e, e), dot(f, f)
s1, p1 = Fr(-b1_, a2_), Fr(c0_, a2_)
NB = ee * ee + ee * ff * (s1 * s1 - 2 * p1) + ff * ff * p1 * p1
check("e and f = u x e span u^perp, and the null lines e + t f have discriminant d times a square",
      dot(e, u) == 0 and dot(e, f) == 0 and a2_ != 0 and is_square(Fr(b1_ * b1_ - 4 * a2_ * c0_, d)))
check("the two null lines are orthogonal and N(B) = A d times a rational square",
      ee + ff * p1 == 0 and is_square(NB / (A * d)))

print("# 4. Jacobians of the direction curve and of the unit-column curve")
S = sum(K[i][j] * K[j][i] for i in R3 for j in R3) // 2
C = det(K) // 2
check("S = tr(K^2)/2 = 5234246 and C = det(K)/2 = -2123628534", S == 5234246 and C == -2123628534)
A4 = -3835090123789994199962692
A6 = 1939572188112399165331828017408855524
Xp = 4 * X - 9132443729504
check("X = 4x - 9132443729504, Y = 8y carries E_0: y^2 = x^3 + x^2 + A4 x + A6 onto "
      "Y^2 = X^3 + (SX + 4C^2)^2", Xp ** 3 + (S * Xp + 4 * C * C) ** 2 == 64 * fmpq_poly([A6, A4, 1, 1]))
cub0 = fmpz_poly([A6, A4, 1, 1])
check("the 2-division cubic of E_0 is irreducible, so E_0 has no point of order two over any "
      "quadratic field", len(cub0.factor()[1]) == 1 and cub0.factor()[1][0][0].degree() == 3)
check("the 2-division cubic of E_0 has three real roots, so E_0(R) has two components",
      real_roots(fmpq_poly([A6, A4, 1, 1])) == 3)
disc0 = cub0.discriminant()
orders = {}
for p in (5, 11, 13, 17):
    if disc0 % p:
        orders[p] = p + 1 + sum(legendre_or_zero(t ** 3 + t * t + A4 * t + A6, p) for t in range(p))
tor_gcd = 0
for n in orders.values():
    tor_gcd = gcd(tor_gcd, n)
check("at good odd primes %s, #E_0(F_p) = %s with gcd 3, so E_0(Q)_tors = Z/3"
      % (sorted(orders), [orders[k] for k in sorted(orders)]), len(orders) >= 2 and tor_gcd == 3)
lin = S * X + 4 * C * C
check("on Y^2 = X^3 + (SX + 4C^2)^2 the line Y = SX + 4C^2 meets the curve in X^3 = 0 only, so "
      "(0, 4C^2) is a flex, a rational point of order three", (X ** 3 + lin ** 2) - lin ** 2 == X ** 3)
b = [X, ONE, ZERO]
uKb = sum(u[i] * K[i][j] * b[j] for i in R3 for j in R3)
l = [sum(K[i][j] * b[i] * b[j] for i in R3 for j in R3) * u[i] - 2 * uKb * b[i] for i in R3]
Qt = sum(c * c for c in l)
co = [Fr(int(c.p), int(c.q)) for c in Qt.coeffs()]
ee4, dd4, cc4, bb4, aa4 = co
I = 12 * aa4 * ee4 - 3 * bb4 * dd4 + cc4 * cc4
Jq = 72 * aa4 * cc4 * ee4 + 9 * bb4 * cc4 * dd4 - 27 * aa4 * dd4 * dd4 - 27 * ee4 * bb4 * bb4 - 2 * cc4 ** 3
E1 = ainv(S, 0, -4 * C * C)
check("the unit-column curve w^2 = l(t)^T l(t) has Jacobian E_1: Y^2 = X^3 + S X^2 - 4C^2",
      Qt.degree() == 4 and isomorphic(ainv(0, -27 * I, -27 * Jq), E1))
cub1 = fmpz_poly([-4 * C * C, 0, S, 1])
check("the 2-division cubic of E_1 is irreducible (no rational point of order two)",
      len(cub1.factor()[1]) == 1 and cub1.factor()[1][0][0].degree() == 3)

print("# 5. determinants for the tables of every even degree")
Mg = [[Fr(dot([QD * a for QD, a in zip((1, 7, 7), col(i))], col(j)), 7884) for j in range(4)] for i in range(4)]
Q3 = [row[:3] for row in Mg[:3]]
Qi = inv3(Q3)
av = mv(Qi, [Mg[k][3] for k in R3])
Dm = [[Fr(7, 3) * Qi[i][k] - (i == k) - av[i] * av[k] for k in R3] for i in R3]
Hm = inv3(Dm)
Um = [[Q3[i][k] - Hm[i][k] for k in R3] for i in R3]
check("det Q = 2140369/850780179, det H = (11/169)^2, det U = -14275502923/48598265384838",
      det(Q3) == Fr(2140369, 850780179) and det(Hm) == Fr(11, 169) ** 2
      and det(Um) == Fr(-14275502923, 48598265384838))
HU = [[q_(Hm[i][k]) - X * q_(Um[i][k]) for k in R3] for i in R3]
dHU = det_m([[c for c in row] for row in HU])
check("det(H - xU) is a cubic without repeated roots", dHU.degree() == 3
      and dHU.gcd(dHU.derivative()).degree() == 0)

check.finish()
