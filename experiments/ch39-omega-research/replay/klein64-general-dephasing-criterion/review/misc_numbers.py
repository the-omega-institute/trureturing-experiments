#!/usr/bin/env python3
"""Own program: remaining numbers of sections 5, 7 of the note."""
from fractions import Fraction as F
from math import isqrt
import time
from mpmath import mp, mpf, iv, nstr
mp.dps = 60

# ---- (1) two clumps with 20 slots each
def shm(c, m):
    disc = (m-2)**2*c*c-4*(m-1)*(1-2*c)
    x = ((m-2)*c+mp.sqrt(disc))/(2*(m-1)*c)
    d = 1/(1+(m-1)*c*c*x*x)
    return d*(1+(m-1)*c*x)
for cA, cB, g in ((mpf('0.6050'), mpf('0.9048'), mpf('0.7538')),):
    print("two clumps of 20: shat_A", nstr(shm(cA, 20), 8), "shat_B", nstr(shm(cB, 20), 8), "mu", nstr(g*(shm(cA, 20)+shm(cB, 20)), 8),
          "harmonic mean", nstr(2/(1/cA+1/cB), 6), "geometric", nstr(mp.sqrt(cA*cB), 6),
          "psd limit m=20", nstr(mp.sqrt((1+19*cA)/20*(1+19*cB)/20), 8))

# ---- (2) one clump (c=1/2) + one slot
for m in range(2, 12):
    lo = F(2*m, 3*m-1); hi = F(2*m, 3*m-2); lim2 = F(m+1, 2*m)
    mu = float(hi)*(1+float(shm(mpf(1)/2, m))) if m > 2 else None
    print(f"   m={m}: cond. neg. def. up to {float(lo):.5f}, multiplier 2 at {float(hi):.5f} (mu there {mu}), psd limit {float(lim2)**.5:.5f}, room: {hi*hi < lim2}")

# ---- (3) 51 slots, c=1/4, gamma=0.514: lower bound of the difference quotient at X* (algebraic, sqrt46)
def lower_lnG(m, c, g, bits, w2, wB, beats):
    """X = X* + w w^T,  X* = 1 (+) rhohat; lower bounds only (floor everywhere); returns best ln G lower bound (iv)"""
    K = bits+64
    ONE = 1 << K
    # closed frame: x = ((m-2)c+sqrt(disc))/(2(m-1)c), d=1/(1+(m-1)c^2x^2), e = x d ; use interval arithmetic
    iv.prec = K+64
    ci = iv.mpf(c.numerator)/c.denominator
    disc = (m-2)**2*ci*ci-4*(m-1)*(1-2*ci)
    x = ((m-2)*ci+iv.sqrt(disc))/(2*(m-1)*ci)
    d = 1/(1+(m-1)*ci*ci*x*x); e = x*d
    fl = lambda t: int(mp.floor(mpf(t.a)*mpf(2)**K))
    mp.prec = K+128
    fr = lambda q: (q.numerator << K)//q.denominator
    al = ONE+fr(w2*w2); y = fr(w2*wB); D = fl(d)+fr(wB*wB); E = fl(e)+fr(wB*wB)
    cc, gg = fr(c), fr(g)
    ex = -K
    best = None
    for t in range(beats+1):
        top = max(al, D)
        l = (iv.log(iv.mpf(top))+ex*iv.log(iv.mpf(2)))/iv.mpf(2)**t
        if best is None or l.a > best[1]: best = (t, l.a)
        if t == beats: break
        gy = gg*y >> K; ce = cc*E >> K
        nal = al*al+m*gy*gy
        ny = gy*(al+D+(m-1)*ce)
        nD = gy*gy+D*D+(m-1)*ce*ce
        nE = gy*gy+2*D*ce+(m-2)*ce*ce
        s = max(max(nal, nD).bit_length()-K, 0)
        al, y, D, E = nal >> s, ny >> s, nD >> s, nE >> s
        ex = 2*ex+s
    return best

for w2, wB in ((F(1, 10**10), F(1, 10**11)), (F(1, 10**20), F(1, 10**21)), (F(7, 10**11), F(1, 10**11)), (F(7, 10**21), F(1, 10**21))):
    m = 50
    W = w2*w2+m*wB*wB
    b = lower_lnG(m, F(1, 4), F(514, 1000), 500, w2, wB, 140 if w2 < F(1, 10**15) else 75)
    iv.prec = 400
    q = (iv.exp(iv.mpf(b[1]))-1)/(iv.mpf(W.numerator)/W.denominator)
    print(f"   51 slots: |w|^2={float(W):.3e}: (G(X*+ww^T)-1)/|w|^2 >= {nstr(mpf(q.a),8)} (beat {b[0]})")
g = mpf('0.514'); print("   mu =", nstr(g*(1+shm(mpf(1)/4, 50)), 8), " psd limit", nstr(mp.sqrt((1+mpf(49)/4)/50), 6))

# ---- (4) 23 bits, gamma = 1/sqrt2: slot 2 = 0, B = 12 single-1 strings, slot 1 = 11 further bits flipped
def sqrt_dy(num, den, K):   # floor and ceil of sqrt(num/den)*2^K
    v = isqrt((num << (2*K))//den)
    return v, v+1
def run23(bits, a_exp, w_exp2, w_expB, maxbeat):
    m = 12
    K = bits
    gl, gu = sqrt_dy(1, 2, K)               # gamma
    pl, pu = sqrt_dy(1, 2**11, K)           # gamma^11
    ql, qu = (1 << K) >> 6, (1 << K) >> 6   # gamma^12 = 2^-6 exactly
    c = (1 << K) >> 1                       # gamma^2
    fr = lambda q: ((q.numerator << K)//q.denominator, -((-q.numerator << K)//q.denominator))
    st = [fr(1+F(1, 2**a_exp)), fr(F(1, 2**w_exp2)), fr(F(1, 2**w_expB)), fr(F(1)), fr(F(0)), fr(F(11, 36)), fr(F(5, 18))]
    lo = [x[0] for x in st]; hi = [x[1] for x in st]
    def b(s, g, p, q, up):
        r = (lambda z: -((-z) >> K)) if up else (lambda z: z >> K)
        a, v2, vB, al, y, d, e = s
        w2, wB, gy, ce = r(p*v2), r(q*vB), r(g*y), r(c*e)
        sB = d+(m-1)*ce
        return [a*a+w2*w2+m*wB*wB, w2*(a+al)+m*wB*gy, wB*(a+sB)+w2*gy, al*al+w2*w2+m*gy*gy,
                gy*(al+sB)+w2*wB, wB*wB+gy*gy+d*d+(m-1)*ce*ce, wB*wB+gy*gy+2*d*ce+(m-2)*ce*ce]
    ex = 0  # true = x*2^(ex-K)
    t0 = time.time()
    res = None
    for t in range(1, maxbeat+1):
        l = b(lo, gl, pl, ql, False); u = b(hi, gu, pu, qu, True)
        s = max(max(u).bit_length()-K-1, 0)
        lo = [x >> s for x in l]; hi = [-((-x) >> s) for x in u]
        ex = 2*ex+s-K          # (x*2^(ex-K))^2 = x^2 2^(2ex-2K); after shift s: 2^(2ex-2K+s) = 2^(new-K)
        # true lower bound of lambda_max(R): >= |y| and >= alpha, d+(m-1)e
        lam = max(lo[3], lo[5]+(m-1)*lo[6])
        if ex-K+lam.bit_length()-1 >= 4 and res is None:
            res = t
            print(f"      beat {t}: lambda_max(R) >= 16 certified; a <= 2: {hi[0].bit_length()+ex-K <= 1 or hi[0]*F(2)**(ex-K) <= 2}; {time.time()-t0:.1f}s")
        if res is not None:
            # G(R) >= c_min^2 lambda_max(R), c_min = 1/2
            ratio = F(4*hi[0], lam)
            tr = lo[3]+m*lo[5]
            print(f"      beat {t}: a/G(R) <= {float(ratio):.4f}; weight of slot 1 <= {float(F(hi[0], hi[0]+tr)):.4f}")
            if ratio < F(1, 4): return t
    print("      not reached")
print("   23 bits: exact frame check:", F(11, 36) == F(11, 36)**2+11*(F(5, 36))**2, F(5, 18) == 2*F(11, 36)*F(5, 36)+10*F(5, 36)**2,
      " multiplier 17/(6 sqrt2) =", nstr(mpf(17)/(6*mp.sqrt(2)), 8))
run23(38000, 18000, 8990, 8993, 18100)
