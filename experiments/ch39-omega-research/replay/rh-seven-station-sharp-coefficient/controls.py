"""Exact controls (witnesses) showing where the certificates must fail.

 (D1) rank-4 control: an explicit configuration in R^4 with rational coordinates, x_0 = 0,
      |x_6|^2 = 6 exactly, and all 20 adjustable errors < 0.19 in absolute value.  Its increment
      Gram matrix is psd of rank <= 4, so L_2(K) (sums of two eigenvalues) is singular there:
      any certificate that only uses rank <= 4 (L_2(K) positive definite) must fail for every
      tau >= its max error.
 (D2) tau slightly above t: explicit 3D configurations near the book configuration whose max error
      lies in (t, t + 1e-3] but which differ from it; so for tau > t the local lemma's conclusion
      (uniqueness in the cap) is false and the cap-free polytope certificate cannot hold.
No network, no subprocess; reads r4_witness.json and cap.json only."""
import json, os
from fractions import Fraction as F
from qt import *
from seven_data import *
ok = True
HERE = os.path.dirname(os.path.abspath(__file__))
def check(name, cond):
    global ok
    print(('  ok  ' if cond else ' FAIL ') + name); ok = ok and bool(cond)
W = json.load(open(os.path.join(HERE, 'r4_witness.json'))); den = W['den']; P = [[F(c, den) for c in r] for r in W['points']]
check('x_0 = 0 and |x_6|^2 = 6 exactly', all(c == 0 for c in P[0]) and sum(c * c for c in P[6]) == 6)
errs = {(i, j): sum((P[i][k] - P[j][k]) ** 2 for k in range(4)) - (j - i) for i in range(7) for j in range(i + 1, 7)}
mx = max(abs(v) for (i, j), v in errs.items())
print('  R^4 witness: max |error| = %.8f (exact rational, %d digits in denominator)' % (float(mx), len(str(mx.denominator))))
check('R^4 witness has max error < 19/100', mx < F(19, 100))
check('R^4 witness max error < 7/25 (excluding rank <= 4 of the full Gram cannot even give 7/25)', mx < F(7, 25))
# D2: the book configuration in closed form (x_1..x_5 from t), evaluated in rigorous arb balls
t = float(QT.gen())
from flint import arb, ctx
ctx.prec = 200
ta = QT.gen().arb(200)
def book_pts(tv):
    w = tv + 2; e = (tv + arb(3) / 2).sqrt(); c = (tv + 1) / e; a = (1 - tv) / (2 * c)
    b = (arb(5) / 6 - tv - a * a).sqrt(); d = (w - w * w / 6 - c * c).sqrt(); s6 = arb(6).sqrt()
    assert all(v.is_finite() for v in (w, e, c, a, b, d))
    return [(arb(0), arb(0), arb(0)), (a, -b, 1 / s6), (c, -d, w / s6), (e, arb(0), 3 / s6), (c, d, (6 - w) / s6), (a, b, 5 / s6), (arb(0), arb(0), s6)]
X = book_pts(ta)
cap = json.load(open(os.path.join(HERE, 'cap.json')))
cthr = arb(fmpq(cap['c_num'], cap['c_den'])); rho_loc = cap['rho_loc_float']
def errdict(X):
    # note: arb ** 2 of a ball containing 0 gives nan; use products
    d = {(i, j): sum(((X[i][k] - X[j][k]) * (X[i][k] - X[j][k]) for k in range(3)), arb(0)) - (j - i) for i in range(7) for j in range(i + 1, 7)}
    assert all(v.is_finite() for v in d.values()), 'non-finite ball'
    return d
E0 = errdict(X)
# perturb x_3 along +x by h: the max error rises above t but stays within t+1e-3; the perturbed
# point is a genuine 3D realization on the cap side with 0 < |delta|_1 < rho_loc.  So the local
# lemma is false once the box hypothesis [-t,t]^20 is relaxed to [-tau,tau]^20, tau > t.  The
# hypothesis enters in the first step shared by (LL) and (CAP): s_m delta_m = -|delta_m| on active m.
t1 = arb(fmpq(493693, 1562500))
for h in [fmpq(1, 10**4), fmpq(1, 10**5), fmpq(1, 10**10)]:
    Y = [list(p) for p in X]; Y[3][0] = Y[3][0] + arb(h)
    E1 = errdict(Y)
    m_lo = max(abs(E1[p]).lower() for p in E1); m_hi = max(abs(E1[p]).upper() for p in E1)
    print('  x_3 shifted by %s: max error - t in [%.4e, %.4e]  (t1 - t = %.4e)' % (h, float(m_lo - ta), float(m_hi - ta), float((t1 - ta).mid())))
    check('  max error > t and < t + 1e-3', m_lo > ta and m_hi < ta + arb(fmpq(1, 1000)))
    if h == fmpq(1, 10**10):
        check('  max error < t1: a second realization inside the box [-t1,t1]^20 used by cert_exact.py', m_hi < t1)
    phi = sum((cap['phi_int'][m] * E1[PAIRS[m]] for m in range(20)), arb(0))
    X1 = sum((abs(E1[p] - E0[p]) for p in PAIRS), arb(0))
    check('  on the cap side (phi~.eps > c~) with 0 < |delta|_1 = %.2e < rho_loc' % float(X1.mid()), phi > cthr and X1 > 0 and X1 < rho_loc)
print('RESULT: as stated' if ok else 'RESULT: FAILED')
