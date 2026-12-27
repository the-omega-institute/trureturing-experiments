"""Second reader: own arithmetic for the two witness controls of ../controls.py, plus the rank statements of section 3 of the note.
(D1) rational configuration in R^4: Fractions only.   (D2) perturbed book configuration: own rational intervals only."""
import json, os
from fractions import Fraction as Fr
import core as c
from field import *
from field import _e, _iv
AUTHOR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "")      # directory of the author's programs and data
OK = True


def check(n, v):
    global OK
    print(("  ok   " if v else "  FAIL ") + n)
    OK = OK and bool(v)


# ---------------- D1 -------------------
W = json.load(open(AUTHOR + "r4_witness.json"))
X = [[Fr(v, W["den"]) for v in p] for p in W["points"]]
D = [[sum((a - b) ** 2 for a, b in zip(X[i], X[j])) for j in range(7)] for i in range(7)]
err = {(i, j): D[i][j] - (j - i) for i in range(7) for j in range(i + 1, 7)}
mx = max(abs(v) for v in err.values())
check("R^4 witness: x_0 = 0, |x_6|^2 = 6, seven points in R^4", X[0] == [0] * 4 and D[0][6] == 6 and all(len(p) == 4 for p in X))
print("    max |error| = %s = %.12f" % (mx, float(mx)))
check("max |error| < 0.18828 < 0.19 < 7/25", mx < Fr(18828, 100000))
K2 = c.twoK_from_D(D)


def rank(A):
    A = [[Fr(x) for x in r] for r in A]
    r = 0
    for col in range(len(A[0])):
        p = next((i for i in range(r, len(A)) if A[i][col] != 0), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        for i in range(r + 1, len(A)):
            f = A[i][col] / A[r][col]
            A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        r += 1
    return r


check("its increment Gram matrix has rank exactly 4 (psd as a Gram matrix), so it is not a 3-dimensional configuration", rank(K2) == 4)
eps = [err[p] for p in c.PAIRS]
print("    sum of the three smallest eigenvalues > 0 there (exact):", c.good_point(eps), " -> consistent with the L_3 certificate")
# sum of the two smallest eigenvalues is 0 there, so an L_2 certificate must fail for every tau >= max error.

# ---------------- D2 -------------------
t = TIV
w = t + 2
e = (t + Fr(3, 2)).sqrt()
cc = (t + 1) / e
a = (1 - t) / (2 * cc)
b = (Fr(5, 6) - t - a.sq()).sqrt()
d = (w - w.sq() * Iv.of(Fr(1, 6)) - cc.sq()).sqrt()
s6 = Iv.of(6).sqrt()
z = Iv.of(0)
BK = [(z, z, z), (a, -b, 1 / s6), (cc, -d, w / s6), (e, z, 3 / s6), (cc, d, (6 - w) / s6), (a, b, 5 / s6), (z, z, s6)]


def errs(X):
    out = {}
    for i in range(7):
        for j in range(i + 1, 7):
            out[(i, j)] = sum(((X[i][k] - X[j][k]).sq() for k in range(3)), Iv(0)) - (j - i)
    return out


E0 = errs(BK)
check("book points recomputed from the printed coordinates: 16 errors equal +-t within 1e-60",
      sum(1 for v in E0.values() if min(abs((v - t).hi()), abs((v + t).hi())) < Fr(1, 10 ** 60)) == 16)
check("|x_6|^2 = 6 within 1e-60", abs(E0[(0, 6)].hi()) < Fr(1, 10 ** 60) and abs(E0[(0, 6)].lo()) < Fr(1, 10 ** 60))
cap = json.load(open(AUTHOR + "cap.json"))
cth = Fr(cap["c_num"], cap["c_den"])
rho = Fr(906, 10000)
T1 = Fr(493693, 1562500)
print("    t1 - t = %.6e" % float(T1 - TIV.lo()))
for h in (Fr(1, 10 ** 4), Fr(1, 10 ** 5), Fr(1, 10 ** 10)):
    Y = [list(p) for p in BK]
    Y[3][0] = Y[3][0] + h
    E1 = errs(Y)
    ab = [E1[p].abs() for p in c.PAIRS]
    lo = max(x.lo() for x in ab); hi = max(x.hi() for x in ab)
    del1 = sum(((E1[p] - E0[p]).abs() for p in c.PAIRS), Iv(0))
    ph = sum((E1[p] * cap["phi_int"][m] for m, p in enumerate(c.PAIRS)), Iv(0))
    print("    h = %s: max error - t in [%.6e, %.6e], |delta|_1 = %.4e, phi.eps - c = %.4f" %
          (h, float(lo - TIV.hi()), float(hi - TIV.lo()), float(del1), float(ph - cth)))
    check("max error > t, on the cap side, 0 < |delta|_1 < 0.0906", lo > TIV.hi() and ph.lo() > cth and 0 < del1.lo() and del1.hi() < rho)
    if h == Fr(1, 10 ** 10):
        check("max error < t1", hi < T1)

# ---------------- ranks in section 3 of the note -------------------
from local_tables import *
OK = OK and TABLES_OK
print("RESULT: as stated" if OK else "RESULT: FAIL")
