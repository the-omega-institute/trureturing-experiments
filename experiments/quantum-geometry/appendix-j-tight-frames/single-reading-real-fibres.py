#!/usr/bin/env python3
"""Exact checks for single-reading-real-fibres.md: the four original anchors and
one further squared reading of anchor i against column five.

Requires python-flint 0.9.0. Run from the repository root:
    python experiments/quantum-geometry/appendix-j-tight-frames/single-reading-real-fibres.py
"""
from fractions import Fraction as Q

from flint import Ordering, fmpq, fmpq_mpoly_ctx, fmpq_poly

from four_cycle import q_
from seven_slot import Checker, gram

check = Checker()
G = gram()
R3 = range(3)


def inv3(m):
    c = lambda i, j: (m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3]
                      - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3])
    A = [[c(j, i) for j in R3] for i in R3]
    d = sum(m[0][k] * A[k][0] for k in R3)
    return [[x / d for x in row] for row in A], A, d


M = [[q_(z) for z in row] for row in G]
QM = [row[:3] for row in M[:3]]
QI, _, detQ = inv3(QM)
v = [sum((QI[i][k] * M[k][3] for k in R3), fmpq(0)) for i in R3]
D = [[fmpq(7, 3) * QI[i][k] - (i == k) - v[i] * v[k] for k in R3] for i in R3]
H, _, detD = inv3(D)
U = [[QM[i][k] - H[i][k] for k in R3] for i in R3]
_, AU, detU = inv3(U)

X = fmpq_poly([0, 1])
P0 = fmpq_poly([0])


def mv(A, u):
    return [A[i][0] * u[0] + A[i][1] * u[1] + A[i][2] * u[2] for i in R3]


def dot(u, w):
    return u[0] * w[0] + u[1] * w[1] + u[2] * w[2]


form = lambda A, u, w: dot(u, mv(A, w))
poly = lambda z: z if isinstance(z, fmpq_poly) else fmpq_poly([z])


def sturm(f, lo=None, hi=None):
    """Number of distinct real roots of f in (lo, hi]; None means infinity."""
    seq = [f, f.derivative()]
    while seq[-1]:
        seq.append(-(divmod(seq[-2], seq[-1])[1]))
    seq.pop()

    def changes(at, end):
        s = []
        for g in seq:
            z = g(at) if at is not None else g[g.degree()] * (end ** g.degree())
            if z != 0:
                s.append(z > 0)
        return sum(a != b for a, b in zip(s, s[1:]))
    return changes(lo, -1) - changes(hi, 1)


print("# 1. the conic of first directions")
p0 = [fmpq(-91313, 131877), fmpq(-109047, 131877), fmpq(1)]
check("rational point on the conic l^T U l = 0", form(U, p0, p0) == 0 and detU != 0)
check.eq("det D is the square of 169/11", detD, fmpq(169, 11) ** 2)
check("D is positive definite (leading principal minors)",
      D[0][0] > 0 and D[0][0] * D[1][1] - D[0][1] * D[1][0] > 0 and detD > 0)
s = [poly(fmpq(1)), X, P0]
ss, ps = form(U, s, s), form(U, [poly(z) for z in p0], s)
l = [ss * p0[i] - 2 * ps * s[i] for i in R3]
check("quadratic parametrization of the conic", form(U, l, l) == P0 and max(z.degree() for z in l) == 2)
nl = form(QM, l, l)
h = mv(H, l)
AUH = [[sum((H[i][m] * AU[m][n] * H[n][k] for m in R3 for n in R3), fmpq(0)) for k in R3] for i in R3]
Bq = -form(AUH, l, l)
for name, f in (("|l|^2", nl), ("direction discriminant", Bq)):
    check(name + ": positive quartic on the whole real conic",
          f.degree() == 4 and f[4] > 0 and f(0) > 0 and sturm(f) == 0)
cov = [[poly(QM[i][k]) for k in R3] for i in R3] + [[poly(M[3][k]) for k in R3]]
L = [dot(w, l) for w in cov]

print("# 2. real tables for one squared reading r of anchor i")
ctx = fmpq_mpoly_ctx.get(("t", "r"), Ordering.lex)
t_, r_ = ctx.gens()


def lift(f):
    out = 0 * t_
    for i in range(f.degree() + 1):
        out = out + f[i] * t_ ** i
    return out


ISO = {1: (28543, 85930), 2: (20598, 80883), 3: (4022, 23431), 4: (57854, 99983)}
ROWS = {1: (4, 8, 6, 4, 2, 0), 2: (4, 8, 6, 4, 2, 0), 3: (0, 0, 2, 4, 2, 0), 4: (4, 8, 6, 4, 2, 0)}
for i in range(1, 5):
    Li = L[i - 1]
    C = 2 * Li.derivative() * nl - Li * nl.derivative()
    R = lift(C).resultant(lift(Li * Li) - r_ * lift(nl), "t")
    F = fmpq_poly([R.to_dict().get((0, k), fmpq(0)) for k in range(5)])
    check("anchor %d: L quadratic, coprime to N; four simple critical points with distinct nonzero values" % i,
          Li.degree() == 2 and Li.gcd(nl).degree() == 0 and C.degree() == 4 and F.degree() == 4
          and len(R.to_dict()) <= 5 and F.gcd(F.derivative()).degree() == 0 and F[0] != 0)
    A, B = ISO[i]
    e = 10 ** 5
    check("anchor %d: exactly two real critical values, floor(10^5 a, 10^5 b) = (%d, %d)" % (i, A, B),
          sturm(F) == 2 and sturm(F, fmpq(A, e), fmpq(A + 1, e)) == 1 and sturm(F, fmpq(B, e), fmpq(B + 1, e)) == 1
          and all(F(fmpq(z, e)) != 0 for z in (A, A + 1, B, B + 1)))
    lev = lambda r: Li * Li - r * nl
    samples = [fmpq(A, 2 * e), (fmpq(A + 1, e) + fmpq(B, e)) / 2, (fmpq(B + 1, e) + 1) / 2]
    assert all(lev(r).degree() == 4 for r in samples)
    low, mid, high = [2 * sturm(lev(r)) for r in samples]
    check.eq("anchor %d: numbers of tables at 0, (0,a), a, (a,b), b, (b,oo)" % i,
             (2 * sturm(Li), low, (low + mid) // 2, mid, (mid + high) // 2, high), ROWS[i])

check.finish()
