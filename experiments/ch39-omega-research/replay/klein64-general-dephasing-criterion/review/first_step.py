#!/usr/bin/env python3
"""Own program: G(X + w w^T) <= G(X) + |w|^2 fails with X on three slots.

X* = 1 (+) rhohat, rhohat on two slots with diagonal 25/41, off-diagonal 1000/1681, C_BB=41/50,
gamma = 9539/10000.   w = (2^-110, 2^-113, 2^-113).
"""
from fractions import Fraction as F
from mpmath import iv, mp, nstr
from gbound import lnG_bounds
from cex import Q, pivots

c, g, d, e = F(41, 50), F(9539, 10000), F(25, 41), F(1000, 1681)
C = [[F(1), g, g], [g, F(1), c], [g, c, F(1)]]
Xs = [[F(1), F(0), F(0)], [F(0), d, e], [F(0), e, d]]
assert Q(C, Xs) == Xs and all(p > 0 for p in pivots(C))
print("C on the three slots positive definite, pivots", [float(p) for p in pivots(C)], "; Q(X*) = X* exactly, so G(X*) = 1")
# eigenvalue of Gamma = (I + sigmahat) diag(gamma) on the symmetric direction
mu = g * (1 + d + c * e)
print("mu = gamma(1 + d + c e) =", mu, "=", float(mu))
w = [F(1, 2 ** 110), F(1, 2 ** 113), F(1, 2 ** 113)]
X = [[Xs[i][j] + w[i] * w[j] for j in range(3)] for i in range(3)]
w2 = sum(x * x for x in w)
for bits in (260, 320, 512):
    res = lnG_bounds(C, X, 240, bits)
    iv.prec = bits + 80
    W = iv.mpf(w2.numerator) / iv.mpf(w2.denominator)
    best = max(res, key=lambda r: r[1])
    r228 = res[228]
    up = min(r[2] for r in res)
    print(f"  {bits} bits: beat 228: ln G >= {nstr(iv.mpf(r228[1])/W, 14)} |w|^2 ;"
          f" best lower bound at beat {best[0]}: {nstr(iv.mpf(best[1])/W, 14)} |w|^2 ;"
          f" upper bound (trace): {nstr(iv.mpf(up)/W, 14)} |w|^2")
    print("     strict violation certified (ln G > ln(1+|w|^2)):", bool(iv.mpf(best[1]) > iv.log(1 + W)))

# scan of theta: how the difference quotient behaves for smaller w along the eigenvector (1, y)
print("  difference quotient (ln G)/|w|^2 for w = 2^-k (1,1/8,1/8) resp. balanced w = 2^-k(1, 1/sqrt2,1/sqrt2) approx")
for k in (60, 80, 100, 110, 120, 140, 160, 200, 300, 400):
    for shape in ((F(1), F(1, 8), F(1, 8)), (F(1), F(1), F(1))):
        ww = [s / 2 ** k for s in shape]
        X = [[Xs[i][j] + ww[i] * ww[j] for j in range(3)] for i in range(3)]
        W2 = sum(x * x for x in ww)
        bits = 2 * k + 120
        res = lnG_bounds(C, X, 2 * k + 60, bits)
        iv.prec = bits + 80
        W = iv.mpf(W2.numerator) / iv.mpf(W2.denominator)
        lo = max(r[1] for r in res)
        up = min(r[2] for r in res)
        print(f"    k={k:4d} shape {tuple(float(s) for s in shape)}: ln G/|w|^2 in [{nstr(iv.mpf(lo).a/W.b, 10)}, {nstr(iv.mpf(up).b/W.a, 10)}]")
