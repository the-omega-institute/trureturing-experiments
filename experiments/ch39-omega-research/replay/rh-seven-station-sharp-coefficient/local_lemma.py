"""Rigorous local lemma around the book configuration and the cap halfspace.

Notation: eps in R^20 = errors of the 20 adjustable pairs, eps* = book configuration,
delta = eps - eps*, X = |delta|_1.  K(eps) = increment Gram matrix (affine in eps).
Statements proved here (exact Q(t) arithmetic; eigenvalue bounds by exact positive
definiteness of shifted matrices; norms by arb balls; final inequalities in exact rationals):

 (LL)  eps in [-t,t]^20, K(eps) psd of rank <= 3, X < rho_loc   ==>  eps = eps*.
 (CAP) eps in [-t,t]^20, K(eps) psd, phi~ . eps > c~             ==>  X < X_cap,
       and X_cap < rho_loc.
Writes cap.json (integer phi~, rational c~) for the polytope checker cert_exact.py.
No network, no subprocess; writes only cap.json in this directory."""
import sys, os, json, math
from fractions import Fraction
from qt import *
from seven_data import *
import numpy as np

ok = True
def check(name, cond):
    global ok
    print(('  ok  ' if cond else ' FAIL ') + name); ok = ok and bool(cond)
ctx.prec = 300
def up(a):   # exact rational upper bound of an arb ball
    m, e = a.upper().man_exp(); m, e = int(m), int(e)
    return fmpq(m * 2 ** e) if e >= 0 else fmpq(m, 2 ** (-e))
def lo(a):
    m, e = a.lower().man_exp(); m, e = int(m), int(e)
    return fmpq(m * 2 ** e) if e >= 0 else fmpq(m, 2 ** (-e))
def Qr(x, den=10**9):
    f = Fraction(x).limit_denominator(den); return fmpq(f.numerator, f.denominator)

t = QT.gen()
D, G, _ = book_D()
K = K_from_G(G)
E = {(i, j): D[i][j] - (j - i) for (i, j) in PAIRS}
sgn = {}; act = []; ina = []
for m, pr in enumerate(PAIRS):
    if (E[pr] - t).is_zero(): sgn[m] = 1; act.append(m)
    elif (E[pr] + t).is_zero(): sgn[m] = -1; act.append(m)
    else: ina.append(m)
check('16 active pairs (|E| = t exactly), 4 inactive', len(act) == 16 and len(ina) == 4)
def near_orthonormal(Bex):
    """exact basis Bex*C with rational C ~ chol(Bex^T Bex)^{-T} (only conditioning matters)."""
    Bf = np.array([[float(x) for x in r] for r in Bex])
    C = np.linalg.inv(np.linalg.cholesky(Bf.T @ Bf)).T
    return mat_mul(Bex, [[QT(Qr(float(x))) for x in r] for r in C])
N = near_orthonormal(transpose(nullspace(K)))           # 6x3, exact basis of ker K*
check('K* N == 0 and rank N = 3', all(x.is_zero() for r in mat_mul(K, N) for x in r) and rank(N) == 3)
M = near_orthonormal(transpose(nullspace(transpose(N))))  # 6x3, exact basis of N^perp
check('[M N] invertible', rank([M[i] + N[i] for i in range(6)]) == 6)
KM = [[[QT(fmpq(v, 2)) for v in row] for row in K2D[m]] for m in range(20)]
NT, MT = transpose(N), transpose(M)
B = [mat_mul(NT, mat_mul(KM[m], N)) for m in range(20)]
BMN = [mat_mul(MT, mat_mul(KM[m], N)) for m in range(20)]
BMM = [mat_mul(MT, mat_mul(KM[m], M)) for m in range(20)]
Astar = mat_mul(MT, mat_mul(K, M))
check('M^T K* N == 0 (block structure at eps*)', all(x.is_zero() for r in mat_mul(MT, mat_mul(K, N)) for x in r))

def det_exact(A):
    A = [list(r) for r in A]; n = len(A); d = QT(1)
    for c in range(n):
        p = next((i for i in range(c, n) if not A[i][c].is_zero()), None)
        if p is None: return QT(0)
        if p != c: A[c], A[p] = A[p], A[c]; d = -d
        d = d * A[c][c]; iv = A[c][c].inv()
        for i in range(c + 1, n):
            f = A[i][c] * iv
            A[i] = [x - f * y for x, y in zip(A[i], A[c])]
    return d
def pd_exact(A):   # Sylvester criterion with exact signs
    return all(det_exact([r[:k] for r in A[:k]]).sign() > 0 for k in range(1, len(A) + 1))
def shift(A, s): return [[A[i][j] - (s if i == j else 0) for j in range(len(A))] for i in range(len(A))]
def frob_up(A):
    v = arb(0)
    for r in A:
        for x in r: v += x.arb(300) ** 2
    return up(v.sqrt())

lam0 = fmpq(1015, 1000)
check('A* - (203/200) I positive definite  [lambda_min(A*) > 203/200]', pd_exact(shift(Astar, lam0)))
beta = max(frob_up(BMN[m]) for m in range(20))     # >= max ||M^T K_m N||_F
gamma = max(frob_up(BMM[m]) for m in range(20))    # >= max ||M^T K_m M||_2
bmax = max(frob_up(B[m]) for m in range(20))       # >= max ||B_m||_F
def frob_ip(X, Y): return sum((X[i][j] * Y[i][j] for i in range(3) for j in range(3)), QT(0))
Gram = [[frob_ip(B[a], B[b]) for b in ina] for a in ina]
g0 = Qr(np.linalg.eigvalsh(np.array([[float(x) for x in r] for r in Gram])).min() * 0.999, 10**6)
check('Gram(inactive B_m) - g0 I positive definite, g0 = %s' % g0, pd_exact(shift(Gram, g0)))
kappa = lo(arb(g0).sqrt() / 2)                     # ||sum c_m B_m||_F >= kappa |c|_1 on inactive
# multiplier S: tr(S B_m) = 0 on inactive m
def trrow(Bm): return [Bm[0][0], Bm[1][1], Bm[2][2], Bm[0][1] * 2, Bm[0][2] * 2, Bm[1][2] * 2]
Sb = nullspace([trrow(B[m]) for m in ina])
check('multiplier space has dimension 2', len(Sb) == 2)
def trSB(s, Bm): return sum((a * b for a, b in zip(s, trrow(Bm))), QT(0))
g = [(sgn[m] * trSB(Sb[0], B[m]), sgn[m] * trSB(Sb[1], B[m])) for m in act]
gf = [(float(a), float(b)) for a, b in g]
best = None   # float search for a good multiplier direction (only a choice; verified exactly below)
for k in range(7200):
    th = 2 * math.pi * k / 7200; c = (math.cos(th), math.sin(th))
    mu = [a * c[0] + b * c[1] for a, b in gf]
    if min(mu) <= 0: continue
    sv = [float(Sb[0][i]) * c[0] + float(Sb[1][i]) * c[1] for i in range(6)]
    lS = np.linalg.eigvalsh(-np.array([[sv[0], sv[3], sv[4]], [sv[3], sv[1], sv[5]], [sv[4], sv[5], sv[2]]]))
    if lS.min() <= 0: continue
    kf, bf, gm, be = float(kappa), float(bmax), float(gamma), float(beta)
    Gam = lS.max() / min(mu) + 1 / kf + bf * lS.max() / (kf * min(mu))
    rl = 1.015 / (gm + Gam * be ** 2)
    Acap = 1 / min(mu) + (1 / lS.min() + bf / min(mu)) / kf
    score = rl / Acap / sum(mu)
    if best is None or score > best[0]: best = (score, th)
c1, c2 = Qr(math.cos(best[1]), 1000), Qr(math.sin(best[1]), 1000)
S = [Sb[0][i] * c1 + Sb[1][i] * c2 for i in range(6)]
Sm = [[S[0], S[3], S[4]], [S[3], S[1], S[5]], [S[4], S[5], S[2]]]
mu = [a * c1 + b * c2 for a, b in g]
check('all 16 multipliers mu_k = s_k tr(S B_k) > 0', all(x.sign() > 0 for x in mu))
mu_min = min(lo(x.arb(300)) for x in mu)
Sf = np.array([[float(x) for x in r] for r in Sm]); lSf = np.linalg.eigvalsh(-Sf)
lS_lo, lS_hi = Qr(lSf.min() * 0.999, 10**6), Qr(lSf.max() * 1.001, 10**6)
negS = [[-x for x in r] for r in Sm]
check('-S - lS_lo I positive definite, lS_lo = %s' % lS_lo, pd_exact(shift(negS, lS_lo)))
check('lS_hi I + S positive definite, lS_hi = %s' % lS_hi, pd_exact([[(lS_hi if i == j else 0) + Sm[i][j] for j in range(3)] for i in range(3)]))
phi = [trSB(S, B[m]) for m in range(20)]
check('tr(S B_m) == 0 on the 4 inactive pairs (exact)', all(phi[m].is_zero() for m in ina))
check('tr(S B_k) == s_k mu_k on the 16 active pairs (exact)', all((phi[m] - mu[k] * sgn[m]).is_zero() for k, m in enumerate(act)))
# ---- local lemma radius (exact rational arithmetic on rigorous bounds) ----
Gam = lS_hi / mu_min + 1 / kappa + bmax * lS_hi / (kappa * mu_min)
rho_loc = lam0 / (gamma + Gam * beta * beta)
print('  bounds: lambda_min(A*) > %.4f, beta <= %.5f, gamma <= %.5f, bmax <= %.5f, kappa >= %.5f,' % (float(lam0), float(beta), float(gamma), float(bmax), float(kappa)))
print('          mu_min >= %.5f, spec(-S) in [%.5f, %.5f]' % (float(mu_min), float(lS_lo), float(lS_hi)))
print('  rho_loc = %.6f  (l1 radius of the local lemma, exact rational lower bound)' % float(rho_loc))
# ---- cap ----
SC = 10 ** 5
phit = [0] * 20
for m in act: phit[m] = int(round(float(phi[m]) * SC))
e_inf = max(up(abs(arb(fmpq(phit[m], SC)) - phi[m].arb(300))) for m in act)
mu_eff = mu_min - e_inf
estar = [E[p] for p in PAIRS]
vs = sum((estar[m] * fmpq(phit[m]) for m in act), QT(0)).arb(300)         # SC * phi~ . eps*
Acap = 1 / mu_eff + (1 / lS_lo + bmax / mu_eff + e_inf / (lS_lo * mu_eff)) / kappa
depth = 0.95 * float(rho_loc) / float(Acap)
cq = Fraction(float(vs.mid()) - depth * SC).limit_denominator(1000)
ct = fmpq(cq.numerator, cq.denominator)
gap_lo, gap_hi = lo((vs - arb(ct)) / SC), up((vs - arb(ct)) / SC)       # phi~.eps* - c~/SC
check('cap threshold strictly below phi~.eps*  (eps* is on the excluded side)', gap_lo > 0)
rho_a = gap_hi / mu_eff
trC = (gap_hi + e_inf * rho_a) / lS_lo
X_cap = rho_a + (trC + bmax * rho_a) / kappa
print('  cap: phi~ integer (scale %d), c~ = %s, gap phi~.eps*-c~ <= %.5f, e_inf <= %.2e' % (SC, ct, float(gap_hi), float(e_inf)))
print('  X_cap = %.6f' % float(X_cap))
check('X_cap < rho_loc (cap side within the local lemma ball)', X_cap < rho_loc)
json.dump({'phi_int': phit, 'c_num': int(ct.p), 'c_den': int(ct.q), 'scale': SC,
           'rho_loc_float': float(rho_loc), 'X_cap_float': float(X_cap)}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cap.json'), 'w'))
print('  wrote cap.json')
# control: the containment must fail if the cap is made much deeper than allowed
ct_bad = ct - fmpq(int(SC * 0.1))       # cap 0.1 deeper in phi-units  -> X_cap must exceed rho_loc
gb = up((vs - arb(ct_bad)) / SC); ra = gb / mu_eff; Xb = ra + ((gb + e_inf * ra) / lS_lo + bmax * ra) / kappa
print('  control: cap 0.1 deeper gives X_cap = %.4f (must be >= rho_loc): %s' % (float(Xb), 'fails as it must' if Xb >= rho_loc else 'UNEXPECTED'))
ok = ok and (Xb >= rho_loc)
print('RESULT: as stated' if ok else 'RESULT: FAILED')
