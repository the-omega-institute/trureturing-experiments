#!/usr/bin/env python3
"""Round-number counterexamples with clump diagonal exactly 1/2 (m=j^2+1, k=1/j).  Exact integer orbits (no rounding) for few beats,
directed rounding (reduced.certify) for the small sizes; a full-matrix exact run confirms the reduction for 28 slots."""
from fractions import Fraction as F
from exact_orbit import exact_run
from reduced import certify, frame_k
from flint import fmpq, fmpq_mat, fmpz, fmpz_mat
from math import lcm
if __name__ == '__main__':
    exact_run("28 slots", 26, F(1, 5), F(9, 16), F(1, 40), F(1, 80), F(4, 5), F(4, 25), [F(1, 50000), F(1, 60000), F(1, 100000)], 25)
    exact_run("52 slots", 50, F(1, 7), F(49, 100), F(1, 20), F(1, 40), F(4, 5), F(4, 25), [F(1, 4000), F(1, 5000), F(1, 10000)], 25)
    exact_run("103 slots", 101, F(1, 10), F(5, 12), F(1, 12), F(5, 144), F(4, 5), F(2, 15), [F(1, 900), F(1, 1000), F(1, 2000)], 25)
    for lam in (F(3, 10**6), F(5, 2*10**6), F(2, 10**6)): certify("19 slots", 17, F(1, 4), F(31, 50), F(1, 50), F(1, 100), F(1, 2), F(1, 8), lam)
    for lam in (F(4, 10**8), F(3, 10**8), F(1, 10**8)): certify("12 slots", 10, F(1, 3), F(16, 23), F(1, 50), F(1, 100), F(1, 10), F(1, 40), lam)
    for lam in (F(1, 10**13), F(7, 10**14)): certify("7 slots", 5, F(1, 2), F(81, 100), F(1, 200), F(1, 200), F(1, 400), F(1, 4000), lam)
    # full 28 x 28 exact integer run of the first example
    m, k, g, p, q, v2, vB, lam = 26, F(1, 5), F(9, 16), F(1, 40), F(1, 80), F(4, 5), F(4, 25), F(1, 60000); c, d, e = frame_k(m, k); n = m+2
    C = [[F(1) if i == j else (p if {i, j} == {0, 1} else q if 0 in (i, j) else g if 1 in (i, j) else c) for j in range(n)] for i in range(n)]
    X = [[(1+lam if i == 0 else F(1) if i == 1 else d) if i == j else (v2 if {i, j} == {0, 1} else vB if 0 in (i, j) else F(0) if 1 in (i, j) else e) for j in range(n)] for i in range(n)]
    D = lcm(*[x.denominator for r in C for x in r]); E = lcm(*[x.denominator for r in X for x in r]); Ci = [[int(x*D) for x in r] for r in C]; Y = fmpz_mat([[int(x*E) for x in r] for r in X])
    for t in range(9): S = fmpz_mat([[Ci[i][j]*Y[i, j] for j in range(n)] for i in range(n)]); Y = S*S
    a, v, w, al, y, dd, ee = 1+lam, v2, vB, F(1), F(0), d, e; from reduced import beat; st = (a, v, w, al, y, dd, ee)
    for t in range(9): st = beat(st, (m, c, g, p, q))
    s = F(int(Y[0, 0]))/st[0]; print("28 x 28 integer matrix beat equals the reduced beat after 9 beats:", all(F(int(Y[i, j])) == s*z for (i, j), z in {(0, 1): st[1], (0, 2): st[2], (1, 1): st[3], (1, 5): st[4], (3, 3): st[5], (3, 7): st[6]}.items()))
