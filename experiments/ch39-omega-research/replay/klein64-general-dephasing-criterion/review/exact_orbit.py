#!/usr/bin/env python3
"""Counterexamples whose whole orbit fits into exact integer arithmetic -- no rounding at all.
others = slot 2 (+) clump of m equal slots; frame from the rational parameter k = (off/diag of sigma); a = rho_11 = 1+lam.
The un-normalised 7-variable beat is multiplied by D^2 (D = common denominator of c, gamma, p, q), so the state stays integral."""
import sys, time
from fractions import Fraction as F
from math import lcm
from reduced import frame_k, psd_ok
from flint import fmpz

def exact_run(name, m, k, g, p, q, v2, vB, leads, maxbeats):
    c, d, e = frame_k(m, k); par = (m, c, F(g), F(p), F(q))
    assert d == d*d+(m-1)*(c*e)**2 and e == 2*d*c*e+(m-2)*(c*e)**2          # Q(R) = R, so G(R) = 1
    shat = d+(m-1)*c*e; mu = F(g)*(1+shat)
    print(f"{name}: {m+2} slots; clump retention {c}, state diag {d}, off {e}; C_2k={g} (PSD limit^2 {float((1+(m-1)*c)/m):.6f}), C_12={p}, C_1k={q}; "
          f"rho_12={v2}, rho_1k={vB}; multiplier {mu} = {float(mu):.5f}")
    for lam in leads:
        t0 = time.time(); st = (1+F(lam), F(v2), F(vB), F(1), F(0), d, e); ok = psd_ok(par, st)
        D = lcm(*[x.denominator for x in par[1:]]); E = lcm(*[x.denominator for x in st])
        cn, gn, pn, qn = [fmpz(int(x*D)) for x in par[1:]]; s = [fmpz(int(x*E)) for x in st]; Dz = fmpz(D); res = None
        for n in range(maxbeats+1):
            tr = s[0]+s[3]+m*s[5]
            if 2*s[0] > tr or 2*s[3] > tr: res = (n, 1 if 2*s[0] > tr else 2); break
            a, v2_, vB_, al, y, d_, e_ = s; w2, wB, gy, ce = pn*v2_, qn*vB_, gn*y, cn*e_; A, AL, DD = Dz*a, Dz*al, Dz*d_; sB = DD+(m-1)*ce
            s = [A*A+w2*w2+m*wB*wB, w2*(A+AL)+m*wB*gy, wB*(A+sB)+w2*gy, AL*AL+w2*w2+m*gy*gy, gy*(AL+sB)+w2*wB, wB*wB+gy*gy+DD*DD+(m-1)*ce*ce, wB*wB+gy*gy+2*DD*ce+(m-2)*ce*ce]
            from math import gcd
            if n < 6:
                h = s[0]
                for z in s[1:]: h = h.gcd(z)
                s = [z//h for z in s]
        tr = s[0]+s[3]+m*s[5]; z = lambda x: float(F(int((x << 80)//tr), 1 << 80)); b = max(x.bit_length() for x in s)
        print(f"   lead {F(lam)}: C and rho positive definite {ok}; exact: slot {res[1] if res else None} above 1/2 at beat {res[0] if res else None}; weights slot 1 {z(s[0]):.9f}, slot 2 {z(s[3]):.9f}; integers of {b} bits; {time.time()-t0:.1f}s", flush=True)

if __name__ == '__main__':
    exact_run("A", 50, F(1, 6), F(1, 2), F(1, 20), F(1, 40), F(9, 10), F(3, 16), [F(1, 4000), F(1, 5000), F(1, 10000)], 20)
    exact_run("B", 100, F(1, 8), F(3, 7), F(1, 14), F(1, 35), F(9, 10), F(1, 5), [F(1, 1000), F(1, 1200), F(1, 2000)], 16)
    exact_run("C", 20, F(1, 4), F(608, 1000), F(1, 50), F(1, 100), F(9, 10), F(1, 5), [F(1, 10**5), F(9, 10**6), F(5, 10**6)], 22)
    exact_run("D", 1000, F(1, 25), F(1, 4), F(1, 7), F(1, 50), F(9, 10), F(1, 5), [F(1, 64), F(1, 80), F(1, 100)], 12)
    exact_run("E", 10000, F(1, 80), F(5, 36), F(2, 11), F(1, 120), F(9, 10), F(9, 40), [F(1, 19), F(1, 20), F(1, 25)], 12)
