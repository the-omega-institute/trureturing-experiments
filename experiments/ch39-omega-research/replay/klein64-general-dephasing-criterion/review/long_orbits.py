#!/usr/bin/env python3
"""The long orbits quoted in sections 7 and 10 of the note, recomputed with my own recursion.
Fixed-point integers (python-flint fmpz only as fast integers), floor for the lower and ceil for the upper bound; all entries
are non-negative, so one beat is monotone in every entry and the two sequences enclose the true orbit.
 (a) six-slot clump, p=1/40, eps=2^-300   (b) two-slot clump, p=1/16, eps=2^-10000
 (c) 23 bits, gamma=2^(-1/2), a = 1+2^-18000   (d) 81 slots = slot i + two clumps of 40, a = 1+2^-1200
For (a),(b),(c) the estimates in the proof of Theorem 4(b) are tested along the orbit."""
import sys, time
from fractions import Fraction as F
from math import isqrt
from flint import fmpz
from mpmath import mp, mpf, log, nstr

def Lo(x, K): return fmpz((x.numerator << K)//x.denominator)
def Hi(x, K): return fmpz(-((-x.numerator << K)//x.denominator))
def sq(x, K):                       # lower / upper bound of sqrt(x) * 2^K
    v = isqrt((x.numerator << (2*K))//x.denominator)
    return fmpz(v), fmpz(v+1)
def dn(z, s): return z >> s
def up(z, s): return -((-z) >> s)

def one(m, st, g, p, q, c, K, r):
    a, v2, vB, al, y, d, e = st
    w2, wB, gy, ce = r(p*v2, K), r(q*vB, K), r(g*y, K), r(c*e, K)
    sB = d+(m-1)*ce
    return [r(t, K) for t in (a*a+w2*w2+m*wB*wB, w2*(a+al)+m*wB*gy, wB*(a+sB)+w2*gy, al*al+w2*w2+m*gy*gy,
                              gy*(al+sB)+w2*wB, wB*wB+gy*gy+d*d+(m-1)*ce*ce, wB*wB+gy*gy+2*d*ce+(m-2)*ce*ce)]

def lg2(z, K):                      # log2 of the integer z / 2^K as mpf (display / comparison with slack)
    b = z.bit_length()
    s = max(b-200, 0)
    return log(mpf(int(z >> s)), 2)+s-K

def run_thm4(name, m, c, g2, p, frame, epsexp, Kc, bits, maxn, mu, extra_p2=None, sample=1):
    """g2 = gamma^2, p2 = p^2 given as rationals so that square roots can be enclosed; q = p*gamma"""
    K = bits
    mp.prec = 300
    p2 = extra_p2 if extra_p2 is not None else p*p
    gl, gh = sq(g2, K); pl, ph = sq(p2, K); ql, qh = sq(p2*g2, K)
    cl, ch = Lo(c, K), Hi(c, K)
    d, e = frame
    eps = F(1, 2**epsexp)
    el, eh = Lo(eps, K), Hi(eps, K)
    vl, vh = sq(eps*eps/m, K)
    lo = [Lo(1+eps*eps, K), el, vl, fmpz(1) << K, fmpz(0), Lo(d, K), Lo(e, K)]
    hi = [Hi(1+eps*eps, K), eh, vh, fmpz(1) << K, fmpz(0), Hi(d, K), Hi(e, K)]
    t0 = time.time()
    ok_v = ok_a = ok_y = True; tests = 0
    ONE = fmpz(1) << K
    KK = Lo(Kc, K)
    lp2, lg_ = log(mpf(p2.numerator)/p2.denominator, 2), log(mpf(g2.numerator)/g2.denominator, 2)/2
    for n in range(maxn+1):
        lam = max(lo[3], lo[5]+(m-1)*lo[6])          # lower bound of lambda_max(R_n)
        if lam >= KK: break
        if n % sample == 0:
            tests += 1
            # |v_n| <= 2^-n |v_0| , |v_0|^2 = 2 eps^2
            nv = hi[1]*hi[1]+m*hi[2]*hi[2]
            ok_v &= (nv >> max(0, 2*K-2*n-2*epsexp+1-60)) <= (fmpz(1) << min(60, 2*K-2*n-2*epsexp+1))+ (fmpz(1) << 30) if 2*K-2*n-2*epsexp+1 > 0 else True
            # ln a_n <= a_n - 1 <= 2^(n+1) eps^2 (sufficient)
            if n+1-2*epsexp <= -4:
                ok_a &= hi[0]-ONE <= (fmpz(1) << (K+n+1-2*epsexp))
            # y_n >= p^2 gamma eps^2 mu^(n-1) / sqrt(m)
            if n >= 1:
                ly = lg2(lo[4], K)
                ok_y &= ly >= lp2+lg_-2*epsexp+(n-1)*log(mu, 2)-log(mpf(m), 2)/2-mpf(10)**-20
        lo = one(m, lo, gl, pl, ql, cl, K, dn)
        hi = one(m, hi, gh, ph, qh, ch, K, up)
    cmin = min(c, None) if False else None
    return n, lo, hi, (ok_v, ok_a, ok_y, tests), time.time()-t0

def report(name, m, c, g2, res, K, nmax=None):
    n, lo, hi, oks, dt = res
    cm2 = min(F(c)**2, F(g2))                        # c_min^2
    lam = max(lo[3], lo[5]+(m-1)*lo[6])
    ratio = F(int(hi[0]))/(cm2*F(int(lam)))
    print(f"{name}: first beat with lambda_max(R) certainly >= K: {n}; a <= {nstr(mpf(int(hi[0]>>(K-60)))/2**60, 8)}; a/G(R) <= {float(ratio):.6f}; "
          f"estimates |v_n|, ln a_n, y_n hold at {oks[3]} sampled beats: {oks[0]}, {oks[1]}, {oks[2]}; {dt:.0f} s", flush=True)

def main(which):
    mp.prec = 300
    if 'a' in which:
        mu = mpf(7637)/3750
        r = run_thm4('a', 6, F(1,2), F(7637,10000)**2, F(1,40), (F(5,9), F(4,9)), 300, F(16), 1500, 700, mu)
        report("(a) six slots, p=1/40, eps=2^-300, K=16", 6, F(1,2), F(7637,10000)**2, r, 1500)
    if 'b' in which:
        mu = mpf(410177)/205000
        Kc = 4/F(41,50)**2
        r = run_thm4('b', 2, F(41,50), F(9539,10000)**2, F(1,16), (F(25,41), F(1000,1681)), 10000, Kc, 21000, 21000, mu, sample=50)
        report(f"(b) two slots, p=1/16, eps=2^-10000, K={Kc}", 2, F(41,50), F(9539,10000)**2, r, 21000)
    if 'c' in which:
        mu = mpf(17)/(6*mp.sqrt(2))
        r = run_thm4('c', 12, F(1,2), F(1,2), None, (F(11,36), F(5,18)), 9000, F(16), 19000, 19000, mu, extra_p2=F(1, 2**11), sample=50)
        report("(c) 23 bits, gamma=1/sqrt2, a=1+2^-18000, K=16", 12, F(1,2), F(1,2), r, 19000)
    if 'd' in which:
        m, xa, xb, g, p, M0 = 40, F(1,60), F(1,400), F(7471,10000), F(1,50), 600
        def fr(x):
            s = (1+(m-1)*x)/(1+(m-1)*x*x); c = 1/(s*(1+x))
            return c, s, (s*s+(m-1)*x*x*s*s)/m, (s*s-x*x*s*s)/m
        cA, sA, dA, eA = fr(xa); cB, sB, dB, eB = fr(xb)
        # exact frame check
        for c, d, e in ((cA, dA, eA), (cB, dB, eB)):
            assert d == d*d+(m-1)*(c*e)**2 and e == 2*d*c*e+(m-2)*(c*e)**2 and d > e > 0
        assert g*g < (1+(m-1)*cA)/m*(1+(m-1)*cB)/m
        har = 2/(1/cA+1/cB)
        print(f"(d) c_A={float(cA):.4f} c_B={float(cB):.4f} harmonic mean {float(har):.4f} gamma={float(g)} multiplier gamma(s_A+s_B)={float(g*(sA+sB)):.4f}")
        K = 3000
        q = [p*(cA+(1-cA)/m), p*g, cA, cB, g]
        # C >= 0: slot i has Gram vector p * (mean of the clump-A vectors)/norm.. -> check 3x3 reduction exactly
        S1, S2 = (1+(m-1)*cA)/m, (1+(m-1)*cB)/m
        x, y = q[0], q[1]
        det = (S1*S2-g*g)-x*(x*S2-g*y)+y*(x*g-S1*y)
        assert det > 0 and S1 > 0 and S1*S2-g*g > 0
        eps = F(1, 2**M0)
        assert 1+eps*eps-m*eps*eps/(dA+(m-1)*eA)-m*eps*eps/(dB+(m-1)*eB) > 0
        st = [1+eps*eps, eps, eps, dA, eA, dB, eB, F(0)]
        lo, hi = [Lo(z, K) for z in st], [Hi(z, K) for z in st]
        ql, qh = [Lo(z, K) for z in q], [Hi(z, K) for z in q]
        def b(s, q, r):
            a, vA, vB, d1, e1, d2, e2, y = s
            wA, wB, f1, f2, z = r(q[0]*vA, K), r(q[1]*vB, K), r(q[2]*e1, K), r(q[3]*e2, K), r(q[4]*y, K)
            s1, s2 = d1+(m-1)*f1, d2+(m-1)*f2
            return [r(t, K) for t in (a*a+m*wA*wA+m*wB*wB, wA*(a+s1)+m*wB*z, wB*(a+s2)+m*wA*z,
                    wA*wA+d1*d1+(m-1)*f1*f1+m*z*z, wA*wA+2*d1*f1+(m-2)*f1*f1+m*z*z,
                    wB*wB+d2*d2+(m-1)*f2*f2+m*z*z, wB*wB+2*d2*f2+(m-2)*f2*f2+m*z*z, wA*wB+z*(s1+s2))]
        cm = min(cA, cB, g); Kc = 4/cm**2
        for n in range(3000):
            lam = max(lo[3]+(m-1)*lo[4], lo[5]+(m-1)*lo[6])
            if F(int(lam), 2**K) >= Kc: break
            lo, hi = b(lo, ql, dn), b(hi, qh, up)
        print(f"    p<=1/(2(K+2)): {p <= 1/(2*(Kc+2))}, p<=c_min/2: {p <= cm/2}; lambda_max(R) >= K={float(Kc):.3f} at beat {n}: a/G(R) <= {float(F(int(hi[0]))/(cm*cm*F(int(lam)))):.6f}", flush=True)

if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'abcd')
