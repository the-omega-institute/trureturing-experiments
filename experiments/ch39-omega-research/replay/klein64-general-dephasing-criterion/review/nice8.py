#!/usr/bin/env python3
"""A reader-friendly eight-slot counterexample.
64*C : diagonal 64; slot1-anything 1; slot2-clump 51; inside the clump 36.
729*rho: slot1 729(1+lam); slot2 729; clump 324 on the diagonal, 288 off; slot1-slot2 9; slot1-clump 1; slot2-clump 0."""
from fractions import Fraction as F
from cex import static, orbit, show, Q, pivots
import sys

def mats(lam, c1=F(1, 64), g=F(51, 64), c=F(36, 64), v2=F(9, 729), vB=F(1, 729)):
    n = 8
    C = [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]
    R = [[F(0)]*n for _ in range(n)]
    R[0][0] = 1+lam; R[1][1] = F(1); R[0][1] = R[1][0] = v2; C[0][1] = C[1][0] = c1
    for k in range(2, n):
        C[0][k] = C[k][0] = c1; C[1][k] = C[k][1] = g; R[0][k] = R[k][0] = vB; R[k][k] = F(324, 729)
        for l in range(2, n):
            if l != k: C[k][l] = c; R[k][l] = F(288, 729)
    return C, R

if __name__ == '__main__':
    for lam in (F(4, 10**11), F(3, 10**11), F(2, 10**11), F(1, 10**11), F(1, 2**37), F(5, 10**12), F(1, 10**12)):
        C, R = mats(lam)
        r = {}
        def watch(t, w):
            if w[1][0] > F(1, 2): r['t'] = t; r['s'] = 2; return True
            if w[0][0] > F(1, 2): r['t'] = t; r['s'] = 1; return True
            return False
        h = orbit(C, R, 128, 80, watch)
        s = r.get('s'); w = h[-1]
        print(f"lam={float(lam):.3g}: slot {s} certified > 1/2 at beat {r.get('t')}: weight in [{show(w[s-1][0], 9)}, {show(w[s-1][1], 9)}]")
    C, R = mats(F(1, 10**11))
    static("nice 8 slots", C, R)
    print("  64 C =", [[str(64*x) for x in r] for r in C][:3])
    print("  729 rho =", [[str(729*x) for x in r] for r in R][:3])
    for bits in (53, 56, 60, 64, 80, 128):
        h = orbit(C, R, bits, 34)
        for t in (32, 33):
            w = h[t]
            print(f"   {bits} bits, beat {t}: slot 1 in [{show(w[0][0],9)},{show(w[0][1],9)}], slot 2 in [{show(w[1][0],9)},{show(w[1][1],9)}]")
    # plain double precision, no error control: what a reader would see
    import numpy as np
    for lam in (1e-11, 2e-11):
        Cn = np.array([[float(x) for x in r] for r in C]); X = np.array([[float(x) for x in r] for r in R]); X[0, 0] = 1+lam
        X /= np.trace(X)
        for t in range(1, 60):
            X = Cn*X; X = X@X; X /= np.trace(X)
            if X[1, 1] > .5 or X[0, 0] > .5: break
        print(f"   double precision, lam={lam}: beat {t}, diagonal {np.round(np.diag(X)[:3], 6)}")
