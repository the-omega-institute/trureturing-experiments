"""Local part: exact first-order test of the book's seven-station configuration in Q(t).
Reads/writes nothing outside this directory; no network; no subprocess."""
import sys
from qt import *
from seven_data import *

ok = True
def check(name, cond):
    global ok
    print(('  ok  ' if cond else ' FAIL ') + name)
    ok = ok and bool(cond)

print('P irreducible over Q:', len(PZ.factor()[1]) == 1 and PZ.factor()[1][0][1] == 1)
check('P irreducible over Q', len(PZ.factor()[1]) == 1 and PZ.factor()[1][0][1] == 1)
t = QT.gen()
D, G, chk = book_D()
for k, v in chk.items(): check(k, v)
E = {(i, j): D[i][j] - (j - i) for (i, j) in PAIRS + [(0, 6)]}
check('E_06 == 0 (direct reading exact)', E[(0, 6)].is_zero())
sgn = {}; act = []; ina = []
for m, pr in enumerate(PAIRS):
    if (E[pr] - t).is_zero(): sgn[m] = 1; act.append(m)
    elif (E[pr] + t).is_zero(): sgn[m] = -1; act.append(m)
    else: ina.append(m)
check('16 active pairs with error exactly +-t', len(act) == 16)
print('  active:', [(PAIRS[m], sgn[m]) for m in act])
print('  inactive:', [PAIRS[m] for m in ina], [float(E[PAIRS[m]] / t) for m in ina])
for m in ina:
    check('|E%s| < t strictly' % (PAIRS[m],), (t - E[PAIRS[m]]).sign() > 0 and (t + E[PAIRS[m]]).sign() > 0)
# increment Gram matrix
K = K_from_G(G)
check('K* rank exactly 3', rank(K) == 3)
Nb = nullspace(K)     # 3 vectors of length 6
N = transpose(Nb)     # 6x3
check('K* N == 0', all(x.is_zero() for r in mat_mul(K, N) for x in r))
# K* is a Gram matrix of real vectors (radicands positive above) -> PSD
def KmQ(m): return [[QT(fmpq(v, 2)) for v in row] for row in K2D[m]]
Bm = [mat_mul(transpose(N), mat_mul(KmQ(m), N)) for m in range(20)]
def svec(S): return [S[0][0], S[1][1], S[2][2], S[0][1], S[0][2], S[1][2]]
# tr(S B) for symmetric S with coordinates s=(s11,s22,s33,s12,s13,s23): s11 B11 + s22 B22 + s33 B33 + 2 s12 B12 + 2 s13 B13 + 2 s23 B23
def trrow(B): return [B[0][0], B[1][1], B[2][2], B[0][1] * 2, B[0][2] * 2, B[1][2] * 2]
Lrows = [svec(B) for B in Bm]
check('L: R^20 -> Sym3 surjective (rank 6)', rank(Lrows) == 6)
check('inactive B_m linearly independent (rank 4)', rank([Lrows[m] for m in ina]) == 4)
# multiplier space: S with tr(S B_m)=0 for inactive m
Sb = nullspace([trrow(Bm[m]) for m in ina])
check('multiplier space dimension 2', len(Sb) == 2)
def trSB(s, B):
    r = trrow(B); return sum((a * b for a, b in zip(s, r)), QT(0))
g = [(sgn[m] * trSB(Sb[0], Bm[m]), sgn[m] * trSB(Sb[1], Bm[m])) for m in act]
import math
gf = [(float(a), float(b)) for a, b in g]
# choose c maximizing min margin (float), then rationalize and verify exactly
best = None
for k in range(72000):
    th = 2 * math.pi * k / 72000
    c = (math.cos(th), math.sin(th))
    v = min(a * c[0] + b * c[1] for a, b in gf)
    if best is None or v > best[0]: best = (v, th)
from fractions import Fraction
c1 = fmpq(Fraction(math.cos(best[1])).limit_denominator(1000).numerator, Fraction(math.cos(best[1])).limit_denominator(1000).denominator)
c2 = fmpq(Fraction(math.sin(best[1])).limit_denominator(1000).numerator, Fraction(math.sin(best[1])).limit_denominator(1000).denominator)
print('  chosen multiplier direction c =', c1, c2)
mu = [a * c1 + b * c2 for a, b in g]
check('all 16 multipliers mu_k > 0 (exact sign)', all(x.sign() > 0 for x in mu))
print('  mu =', [round(float(x), 6) for x in mu])
S = [Sb[0][i] * c1 + Sb[1][i] * c2 for i in range(6)]
Smat = [[S[0], S[3], S[4]], [S[3], S[1], S[5]], [S[4], S[5], S[2]]]
# -S positive definite: leading principal minors of -S
m1 = -Smat[0][0]; m2 = Smat[0][0] * Smat[1][1] - Smat[0][1] * Smat[0][1]
m3 = -(Smat[0][0] * (Smat[1][1] * Smat[2][2] - Smat[1][2] * Smat[1][2]) - Smat[0][1] * (Smat[0][1] * Smat[2][2] - Smat[1][2] * Smat[0][2]) + Smat[0][2] * (Smat[0][1] * Smat[1][2] - Smat[1][1] * Smat[0][2]))
check('-S positive definite (exact minors)', m1.sign() > 0 and m2.sign() > 0 and m3.sign() > 0)
# stationarity identity: sum_k mu_k * s_k * dE_k == tr(S L(dE)) for all dE
lhs_coef = [QT(0)] * 20
for k, m in enumerate(act): lhs_coef[m] = mu[k] * sgn[m]
rhs_coef = [trSB(S, Bm[m]) for m in range(20)]
check('tr(S L(d)) == sum_k mu_k s_k d_k identically', all((a - b).is_zero() for a, b in zip(lhs_coef, rhs_coef)))
print()
print('First-order test: the 16 signed gradients restricted to the 14-dim tangent space')
print('span it (inactive B independent) and admit a strictly positive dependency (mu>0).')
# reflection i -> 6-i maps the table to itself (uniqueness is then stated without a reflection pair)
check('E(i,j) == E(6-j,6-i) for all 21 pairs (the optimal table is reflection invariant)',
      all((E[(i, j)] - E[(6 - j, 6 - i)]).is_zero() for (i, j) in PAIRS + [(0, 6)]))
# control: with the sign of the first active pair (0,1) flipped no positive multiplier exists
# (this is not so for every pair: see review/signflip.py)
sg2 = dict(sgn); sg2[act[0]] = -sg2[act[0]]
g2 = [(sg2[m] * trSB(Sb[0], Bm[m]), sg2[m] * trSB(Sb[1], Bm[m])) for m in act]
gf2 = [(float(a), float(b)) for a, b in g2]
best2 = max(min(a * math.cos(2*math.pi*k/7200) + b * math.sin(2*math.pi*k/7200) for a, b in gf2) for k in range(7200))
print('control (sign of %s flipped): best min multiplier over 7200 directions %.4f (must be <= 0) [float]' % (PAIRS[act[0]], best2))
check('control fails as it must', best2 <= 0)
print('RESULT: as stated' if ok else 'RESULT: FAILED')
