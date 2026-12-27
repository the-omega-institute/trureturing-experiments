"""Second reader: independent recomputation of the book configuration, the local lemma (LL) and the cap lemma (CAP).

Uses only core.py (own K_m), field.py (own Q(t) and own outward-rounded rational intervals) and the half-space in
../cap.json (integers phi_int, c_num/c_den).  No FLINT, no numpy.
Difference to local_lemma.py: the bases M, N are TRUE orthonormal bases enclosed in intervals (Gram-Schmidt in
interval arithmetic), not nearly orthonormal exact ones.
"""
import json, os
from fractions import Fraction as Fr
from math import floor
import core as c
from field import *
from field import _e, _iv

HERE = os.path.dirname(os.path.abspath(__file__))
AUTHOR = os.path.join(HERE, "..", "")      # directory of the author's programs and data
OK = True


def check(name, cond):
    global OK
    print(("  ok   " if cond else "  FAIL ") + name)
    OK = OK and bool(cond)


def sci(x):
    return "%.8g" % float(x)


# =============================== 1. the book configuration ===================================
t = T
w = t + 2
e2 = t + Fr(3, 2)
c2 = (1 + t) * (1 + t) / e2                       # c = (1+t)/e
a2 = (1 - t) * (1 - t) / (4 * c2)                 # a = (1-t)/(2c)
b2 = Fr(5, 6) - t - a2
d2 = w - w * w * Fr(1, 6) - c2
ac = (1 - t) * Fr(1, 2)
ce = 1 + t
ae = (1 - t) * e2 / (2 * (1 + t))                 # a e = (1-t) e/(2c) = (1-t) e^2/(2(1+t))
bd = (1 + 5 * t) * Fr(1, 6)
check("radicands e^2, b^2, d^2 > 0 and c, a, bd > 0", all(x.sign() > 0 for x in (e2, b2, d2, c2, ce, 1 - t, bd)))
check("b^2 d^2 = ((1+5t)/6)^2 in Q(t), so bd = (1+5t)/6 with the positive roots", (b2 * d2 - bd * bd).zero())
check("consistency a^2c^2=(ac)^2, a^2e^2=(ae)^2, c^2e^2=(ce)^2",
      (a2 * c2 - ac * ac).zero() and (a2 * e2 - ae * ae).zero() and (c2 * e2 - ce * ce).zero())
# planar inner products of (0,0),(a,-b),(c,-d),(e,0),(c,d),(a,b),(0,0)
zero = E(0)
pl = {}
PT = [None, ("a", -1), ("c", -1), ("e", 0), ("c", 1), ("a", 1), None]
first = {("a", "a"): a2, ("a", "c"): ac, ("a", "e"): ae, ("c", "c"): c2, ("c", "e"): ce, ("e", "e"): e2}
second = {("a", "a"): b2, ("a", "c"): bd, ("c", "c"): d2}      # y-coordinates: a->b, c->d, e->0


def plan(i, j):
    if PT[i] is None or PT[j] is None:
        return zero
    (x, s), (y, r) = PT[i], PT[j]
    k = tuple(sorted((x, y)))
    v = first[k]
    if s * r:
        v = v + s * r * second[k]
    return v


Z = [E(0), E(1), w, E(3), 6 - w, E(5), E(6)]           # third coordinates times sqrt 6
G = [[plan(i, j) + Z[i] * Z[j] * Fr(1, 6) for j in range(7)] for i in range(7)]
DT = [[G[i][i] + G[j][j] - 2 * G[i][j] for j in range(7)] for i in range(7)]
check("|x_6|^2 = 6 exactly", (DT[0][6] - 6).zero())
eps = [DT[i][j] - (j - i) for (i, j) in c.PAIRS]
sg = {}
ina = []
for m, x in enumerate(eps):
    if (x - t).zero():
        sg[m] = 1
    elif (x + t).zero():
        sg[m] = -1
    else:
        ina.append(m)
act = sorted(sg)
check("16 errors are exactly +-t", len(act) == 16)
print("    +t:", [c.PAIRS[m] for m in act if sg[m] > 0])
print("    -t:", [c.PAIRS[m] for m in act if sg[m] < 0])
check("the other four are (1,3),(1,5),(2,4),(3,5) and are strictly inside (-t,t)",
      [c.PAIRS[m] for m in ina] == [(1, 3), (1, 5), (2, 4), (3, 5)] and all((t - eps[m]).sign() > 0 and (t + eps[m]).sign() > 0 for m in ina))
print("    ratios to t:", [sci((eps[m] / t).iv()) for m in ina])
note = {(1, 3): [Fr(-5, 2), Fr(13, 10), Fr(369, 20), Fr(207, 20), -2, -1],
        (3, 5): [Fr(-5, 2), Fr(13, 10), Fr(369, 20), Fr(207, 20), -2, -1],
        (1, 5): [Fr(77, 10), Fr(188, 25), Fr(-4031, 50), Fr(-1499, 25), Fr(46, 5), Fr(28, 5)],
        (2, 4): [Fr(-4, 7), Fr(-34, 7), Fr(129, 7), Fr(106, 7), Fr(-15, 7), Fr(-10, 7)]}
check("the four polynomials in t printed in section 2 of the note", all((eps[m] - E(note[c.PAIRS[m]])).zero() for m in ina))
bk = {(1, 3): 1 - 2 * ae, (3, 5): 1 - 2 * ae, (1, 5): 4 * b2 - Fr(4, 3), (2, 4): 4 * d2 + (2 - 2 * t) * (2 - 2 * t) * Fr(1, 6) - 2}
check("the book's formulas for the four errors", all((eps[m] - bk[c.PAIRS[m]]).zero() for m in ina))
check("the table is invariant under (i,j) -> (6-j,6-i)", all((eps[m] - eps[c.REFL[m]]).zero() for m in range(20)))
K2 = c.full_from_upper(c.twoK_upper(eps))
K = [[_e(x) * Fr(1, 2) for x in r] for r in K2]
inc = [[G[a][b] - G[a][b - 1] - G[a - 1][b] + G[a - 1][b - 1] for b in range(1, 7)] for a in range(1, 7)]
check("K(eps*) equals the Gram matrix of the increments", all((K[a][b] - inc[a][b]).zero() for a in range(6) for b in range(6)))
kern, rk = kernel(K)
check("rank K* = 3 exactly", rk == 3 and len(kern) == 3)
N0 = tr_(kern)
kM, _ = kernel(tr_(N0))
M0 = tr_(kM)
check("K* N0 = 0 and N0^T M0 = 0 exactly", all(x.zero() for r in mm(K, N0) for x in r) and all(x.zero() for r in mm(tr_(N0), M0) for x in r))

# =============================== 2. orthonormal bases as intervals ===========================


def ivm(A):
    return [[x.iv() if isinstance(x, E) else _iv(x) for x in r] for r in A]


def gram_schmidt(B):
    """columns of B (interval matrix 6x3) -> orthonormal columns; returns (Q, R) with B = Q R, R upper triangular"""
    n, k = len(B), len(B[0])
    Q = [[None] * k for _ in range(n)]
    R = [[Iv(0)] * k for _ in range(k)]
    for j in range(k):
        v = [B[i][j] for i in range(n)]
        for l in range(j):
            r = sum((Q[i][l] * B[i][j] for i in range(1, n)), Q[0][l] * B[0][j])
            R[l][j] = r
            v = [v[i] - r * Q[i][l] for i in range(n)]
        nr = sum((x.sq() for x in v[1:]), v[0].sq()).sqrt()
        R[j][j] = nr
        for i in range(n):
            Q[i][j] = v[i] / nr
    return Q, R


N, RN = gram_schmidt(ivm(N0))
M, _ = gram_schmidt(ivm(M0))
OR = [M[i] + N[i] for i in range(6)]
GG = mm(tr_(OR), OR)
dev = max(max(abs(GG[a][b].lo() - (a == b)), abs(GG[a][b].hi() - (a == b))) for a in range(6) for b in range(6))
check("[M N] is orthonormal within the enclosures, deviation < 1e-60", dev < Fr(1, 10 ** 60))

KmI = [[[Iv.of(Fr(c.TK[m][a][b], 2)) for b in range(6)] for a in range(6)] for m in range(20)]
B = [mm(tr_(N), mm(KmI[m], N)) for m in range(20)]
FM = [mm(tr_(M), mm(KmI[m], N)) for m in range(20)]
AM = [mm(tr_(M), mm(KmI[m], M)) for m in range(20)]
Kiv = ivm(K)
Ast = mm(tr_(M), mm(Kiv, M))


def det3(A):
    return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))


def pd(A):
    """symmetric interval matrix: positive definite by LDL^T with interval pivots"""
    A = [r[:] for r in A]
    n = len(A)
    for k in range(n):
        if not A[k][k].pos():
            return False
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k + 1, n):
                A[i][j] = A[i][j] - f * A[k][j]
    return True


def shifted(A, s, sign=1):
    n = len(A)
    return [[(A[i][j] if sign > 0 else -A[i][j]) + (Iv.of(s) if i == j else 0) for j in range(n)] for i in range(n)]


def lmin_lower(A, steps=40):
    """largest found rational s (dyadic) with A - s I > 0 proved"""
    lo, hi = Fr(-64), Fr(64)
    assert pd(shifted(A, -lo))
    for _ in range(steps):
        m = (lo + hi) / 2
        if pd(shifted(A, -m)):
            lo = m
        else:
            hi = m
    return lo


def lmax_upper(A, steps=40):
    return -lmin_lower([[-x for x in r] for r in A], steps)


def fro(A):
    return sum((x.sq() for r in A for x in r), Iv(0)).sqrt()


lam0 = lmin_lower(Ast)
beta = max(fro(FM[m]).hi() for m in range(20))
gamF = max(fro(AM[m]).hi() for m in range(20))
gam2 = max(max(lmax_upper(AM[m]), lmax_upper([[-x for x in r] for r in AM[m]])) for m in range(20))
bmax = max(fro(B[m]).hi() for m in range(20))
bmaxact = max(fro(B[m]).hi() for m in act)
GI = [[sum((B[p][i][j] * B[q][i][j] for i in range(3) for j in range(3)), Iv(0)) for q in ina] for p in ina]
g0 = lmin_lower(GI)
kappa = (Iv.of(g0).sqrt() * Iv.of(Fr(1, 2))).lo()
check("the four inactive B_m are linearly independent (Gram matrix > %s)" % sci(g0), g0 > 0)
print("    lambda_min(A*) >= %s, beta <= %s, gamma_F <= %s (spectral %s), bmax <= %s, kappa >= %s" %
      (sci(lam0), sci(beta), sci(gamF), sci(gam2), sci(bmax), sci(kappa)))

# =============================== 3. the multiplier behind cap.json ============================
cap = json.load(open(AUTHOR + "cap.json"))
phi = cap["phi_int"]
SC = 10 ** 5
cth = Fr(cap["c_num"], cap["c_den"])
check("cap.json vanishes exactly on the four inactive pairs", all(phi[m] == 0 for m in ina))
# multiplier space in the exact basis N0:  S0 symmetric 3x3 with tr(S0 N0^T K_m N0) = 0 on the inactive pairs
KmE = [[[E(Fr(c.TK[m][a][b], 2)) for b in range(6)] for a in range(6)] for m in range(20)]
B0 = [mm(tr_(N0), mm(KmE[m], N0)) for m in range(20)]


def row(Bm):
    return [Bm[0][0], Bm[1][1], Bm[2][2], 2 * Bm[0][1], 2 * Bm[0][2], 2 * Bm[1][2]]


Sker, r4 = kernel([row(B0[m]) for m in ina])
check("multiplier space has dimension 2", r4 == 4 and len(Sker) == 2)
P1 = [sum((x * y for x, y in zip(Sker[0], row(B0[m]))), E(0)) for m in range(20)]
P2 = [sum((x * y for x, y in zip(Sker[1], row(B0[m]))), E(0)) for m in range(20)]
# least squares fit phi/SC = s1 P1 + s2 P2 in floats, then rational s1, s2 (any choice is allowed)
f1, f2 = [float(x) for x in P1], [float(x) for x in P2]
y = [p / SC for p in phi]
a11 = sum(u * u for u in f1); a12 = sum(u * v for u, v in zip(f1, f2)); a22 = sum(v * v for v in f2)
b1 = sum(u * v for u, v in zip(f1, y)); b2_ = sum(u * v for u, v in zip(f2, y))
dt = a11 * a22 - a12 * a12
s1 = Fr((b1 * a22 - b2_ * a12) / dt).limit_denominator(10 ** 12)
s2 = Fr((a11 * b2_ - a12 * b1) / dt).limit_denominator(10 ** 12)
S0 = [Sker[0][i] * s1 + Sker[1][i] * s2 for i in range(6)]
phiE = [P1[m] * s1 + P2[m] * s2 for m in range(20)]
check("tr(S B_m) = 0 exactly on the inactive pairs", all(phiE[m].zero() for m in ina))
mu = {m: sg[m] * phiE[m] for m in act}
check("mu_m = s_m tr(S B_m) > 0 on the 16 active pairs", all(mu[m].sign() > 0 for m in act))
mu_min = min(mu[m].iv().lo() for m in act)
einf = max((phiE[m].iv() - Fr(phi[m], SC)).abs().hi() for m in act)
# S in the orthonormal basis: N0 = N R  =>  tr(S0 N0^T K N0) = tr((R S0 R^T) N^T K N)
S0m = ivm([[S0[0], S0[3], S0[4]], [S0[3], S0[1], S0[5]], [S0[4], S0[5], S0[2]]])
Son = mm(RN, mm(S0m, tr_(RN)))
chk = max(((sum((Son[i][j] * B[m][j][i] for i in range(3) for j in range(3)), Iv(0))) - phiE[m].iv()).abs().hi() for m in range(20))
check("tr(S B_m) agrees in the orthonormal basis (difference < 1e-50)", chk < Fr(1, 10 ** 50))
negS = [[-x for x in r] for r in Son]
lS_lo, lS_hi = lmin_lower(negS), lmax_upper(negS)
check("-S positive definite", lS_lo > 0)
print("    mu_min >= %s, max |phi~ - phi| <= %.3e, spec(-S) in [%s, %s]" % (sci(mu_min), float(einf), sci(lS_lo), sci(lS_hi)))
print("    mu =", {c.PAIRS[m]: round(float(mu[m]), 4) for m in act})

# =============================== 4. (LL) =====================================================


def LL(lam0, gamma, beta, kappa, bmax, mu_min, lS_hi):
    Gam = lS_hi / mu_min + 1 / kappa + bmax * lS_hi / (kappa * mu_min)
    return Gam, lam0 / (gamma + Gam * beta * beta)


Gam, rho = LL(lam0, gamF, beta, kappa, bmax, mu_min, lS_hi)
_, rho2 = LL(lam0, gam2, beta, kappa, bmaxact, mu_min, lS_hi)
print("    Gamma <= %s ; rho_loc >= %s (same formula as in the note); with spectral gamma %s" % (sci(Gam), sci(rho), sci(rho2)))

# =============================== 5. (CAP) for the half-space of cap.json =====================
val = sum((eps[m] * phi[m] for m in act), E(0))             # phi_int . eps*
gapE = (val - cth) * Fr(1, SC)
gap = gapE.iv()
check("eps* lies strictly on the side phi_int.eps > c", gap.pos())
mue = mu_min - einf
rho_a = gap.hi() / mue
trC = (gap.hi() + einf * rho_a) / lS_lo
Xcap = rho_a + (trC + bmax * rho_a) / kappa
print("    gap <= %s ; X_cap <= %s" % (sci(gap.hi()), sci(Xcap)))
check("X_cap < rho_loc for the half-space in cap.json", Xcap < rho)
print("    margin rho_loc - X_cap = %s ; ratio X_cap/rho_loc = %s" % (sci(rho - Xcap), sci(Xcap / rho)))
print("    sum of mu over active * t = %s, cap threshold = %s" % (sci(sum((mu[m] for m in act), E(0)).iv() * TIV), sci(cth / SC)))
print("RESULT: as stated" if OK else "RESULT: FAIL")
json.dump({"rho_loc": float(rho), "X_cap": float(Xcap)}, open(os.path.join(HERE, "local_bounds.json"), "w"))
with open(os.path.join(HERE, "local_values.py"), "w") as fh:
    fh.write("""# written by local.py: exact rational bounds (one-sided as in the lemma)
from fractions import Fraction as Fr
rho = Fr(%d, %d)
mue = Fr(%d, %d)
einf = Fr(%d, %d)
lS_lo = Fr(%d, %d)
bmax = Fr(%d, %d)
kappa = Fr(%d, %d)
phi_star = Fr(%d, %d)      # phi_int . eps* rounded to a nearby rational (error < 1e-60)


def xcap(gap):
    ra = gap / mue
    tr = (gap + einf * ra) / lS_lo
    return ra + (tr + bmax * ra) / kappa
""" % sum(((q.numerator, q.denominator) for q in (rho, mue, einf, lS_lo, bmax, kappa, val.iv().lo())), ()))
