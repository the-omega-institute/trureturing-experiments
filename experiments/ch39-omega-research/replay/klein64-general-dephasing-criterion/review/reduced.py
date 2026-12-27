#!/usr/bin/env python3
"""Own program: the 7-variable reduction of one beat for (slot 1) + (slot 2) + clump of m equal slots.
All coefficients are non-negative, so directed rounding is just floor / ceil.
state: a, v2, vB, al (slot 2), y (slot 2 - clump coherence), d, e (clump diagonal / off-diagonal)
exact mode: Fractions.  bound mode: integers with floor/ceil at every rescale."""
from fractions import Fraction as F

def beat(s, par):
    a, v2, vB, al, y, d, e = s
    m, c, g, p, q = par
    w2, wB, gy, ce = p*v2, q*vB, g*y, c*e
    sB = d+(m-1)*ce
    return (a*a+w2*w2+m*wB*wB,
            w2*(a+al)+m*wB*gy,
            wB*(a+sB)+w2*gy,
            al*al+w2*w2+m*gy*gy,
            gy*(al+sB)+w2*wB,
            wB*wB+gy*gy+d*d+(m-1)*ce*ce,
            wB*wB+gy*gy+2*d*ce+(m-2)*ce*ce)

def weights(lo, hi, m):
    """lower/upper bound of the weight of slot 1, slot 2"""
    A, B = lo[0], hi[0]
    L2, U2 = lo[3], hi[3]
    Ld, Ud = m*lo[5], m*hi[5]
    return ((F(A, A+U2+Ud), F(B, B+L2+Ld)), (F(L2, L2+B+Ud), F(U2, U2+A+Ld)))

def orbit(par, st, bits, beats, stop=None):
    m = par[0]
    dens = [x.denominator for x in par[1:]]
    from math import lcm
    D = lcm(*dens)                       # c=cn/D ... ; every term of a beat has total degree 2 in (c,g,p,q)*state
    cn, gn, pn, qn = [int(x*D) for x in par[1:]]
    lo = [(x.numerator << bits)//x.denominator for x in st]
    hi = [-((-x.numerator << bits)//x.denominator) for x in st]
    out = []
    for t in range(beats+1):
        w = weights(lo, hi, m)
        out.append(w)
        if stop and stop(t, w): return out
        def b(s, up):
            a, v2, vB, al, y, d, e = s
            # multiply everything by D^2
            w2, wB, gy, ce = pn*v2, qn*vB, gn*y, cn*e
            A, AL, DD = D*a, D*al, D*d
            sB = DD+(m-1)*ce
            return [A*A+w2*w2+m*wB*wB, w2*(A+AL)+m*wB*gy, wB*(A+sB)+w2*gy, AL*AL+w2*w2+m*gy*gy,
                    gy*(AL+sB)+w2*wB, wB*wB+gy*gy+DD*DD+(m-1)*ce*ce, wB*wB+gy*gy+2*DD*ce+(m-2)*ce*ce]
        l, u = b(lo, 0), b(hi, 1)
        s = max(max(u).bit_length()-bits, 0)
        lo = [x >> s for x in l]
        hi = [-((-x) >> s) for x in u]
    return out

def frame_k(m, k):
    """closed frame with off/diag ratio k of sigma: s=1/(1+(m-1)k^2), t=k s, c=(1+(m-1)k^2)/(2+(m-2)k)"""
    k = F(k)
    s = 1/(1+(m-1)*k*k)
    t = k*s
    c = 1/(2*s+(m-2)*t)
    d, e = s, t/c
    assert d == d*d+(m-1)*t*t and e == 2*d*t+(m-2)*t*t and t == c*e
    return c, d, e

def psd_ok(par, st):
    m, c, g, p, q = par
    a, v2, vB, al, y, d, e = st
    S = (1+(m-1)*c)/m
    ok = 0 < c < 1 and 0 < g < 1 and 0 < p < 1 and 0 < q < 1
    ok = ok and S-g*g > 0 and (S-g*g)-p*(p*S-g*q)+q*(p*g-q) > 0
    ok = ok and d > e > 0 and y == 0 and al == 1 and a-v2*v2-m*vB*vB/(d+(m-1)*e) > 0
    return ok

def certify(name, m, k, g, p, q, v2, vB, lam, bits=300, beats=400, verbose=True):
    c, d, e = frame_k(m, k)
    par = (m, c, F(g), F(p), F(q))
    st = (1+F(lam), F(v2), F(vB), F(1), F(0), d, e)
    ok = psd_ok(par, st)
    r = {}
    def stop(t, w):
        if w[1][0] > F(1, 2): r['t'] = t; r['w'] = 2; return True
        if w[0][0] > F(1, 2): r['t'] = t; r['w'] = 1; return True
        return False
    h = orbit(par, st, bits, beats, stop)
    if verbose:
        print(f"{name}: slots {m+2}, C and rho positive definite: {ok}, c={c} d={d} e={e}, lead {float(F(lam)):.4g}; "
              + (f"slot {r['w']} certified > 1/2 at beat {r['t']}, weight >= {float(h[-1][r['w']-1][0]):.9f} (<= {float(h[-1][r['w']-1][1]):.9f})" if r else "undecided"))
    return ok, r

if __name__ == '__main__':
    # cross-check with the full-matrix program (8 slots of the note): k = 2/5
    certify("note 8 slots", 6, F(2, 5), F(7637, 10000), F(1, 50), F(7637, 500000), F(1, 500), F(1, 3500), F(3, 10**12))
    certify("note 4 slots", 2, F(4, 5), F(9539, 10000), F(1, 50), F(9539, 500000), F(1, 2**105), F(1, 2**108), F(1, 2**236), bits=600)
