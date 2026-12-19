# Exact-rational checks of the side conditions, constants and start condition (S)
# for the two U segments of J.5.23.  Own script; exact fractions, with high-precision floats only for
# printing comparisons.
from fractions import Fraction as F
from math import isqrt
import mpmath as mp
mp.mp.dps = 40

KN = [F(0), F(1,10), F(1,5), F(3,10), F(2,5), F(23,50), F(3,5)]
D1 = dict(k=F(14241,625), b=[F(s) for s in "0.93525 0.97189 0.94258 1.0977 0.93213 0.89923 1.07738".split()], seg=(F(21,50), F(11,25)))
D2 = dict(k=F(200259,10000), b=[F(s) for s in "0.92836 1.03278 0.96478 0.88998 0.86893 0.85787 1.02643".split()], seg=(F(11,25), F(9,20)))
G = F(513,512); ELL = 4

def bval(bs, x):
    if x >= KN[-1]: return bs[-1]
    for i in range(len(KN)-1):
        if KN[i] <= x <= KN[i+1]:
            t = (x-KN[i])/(KN[i+1]-KN[i]); return bs[i]+t*(bs[i+1]-bs[i])
    raise ValueError
def bmin_on(bs, lo, hi):
    pts = [lo, hi] + [kn for kn in KN if lo < kn < hi]
    return min(bval(bs, p) for p in pts)
def bmax_on(bs, lo, hi):
    pts = [lo, hi] + [kn for kn in KN if lo < kn < hi]
    return max(bval(bs, p) for p in pts)

SC = 10**30
def sqrt_lo(q):
    n = q.numerator*SC*SC//q.denominator; return F(isqrt(n), SC)
def sqrt_hi(q):
    n = q.numerator*SC*SC//q.denominator; return F(isqrt(n)+1, SC)

def fQ(r, s): return (12-21*s)*r*r-(48-30*s)*r-9*s
def LQ_bounds(c, tol=F(1,10**35)):
    s = c*c
    assert 12-21*s > 0
    lo, hi = F(4), F(100)
    assert fQ(lo, s) < 0 and fQ(hi, s) > 0
    while hi-lo > tol:
        mid = (lo+hi)/2
        if fQ(mid, s) < 0: lo = mid
        else: hi = mid
    return lo-4, hi-4

def fmt(q, n=12): return mp.nstr(mp.mpf(q.numerator)/q.denominator, n)

print("== constants")
for name, d in (("d1", D1), ("d2", D2)):
    print(name, "k =", d['k'], "=", fmt(d['k'], 10), " knot min/max", fmt(min(d['b']),6), fmt(max(d['b']),6),
          " all knots > 1/2:", all(v > F(1,2) for v in d['b']))
print("g =", G, "> 1:", G > 1, "  ell^2 =", ELL**2, ">= 12:", ELL**2 >= 12)
cb = F(9,20)
print("12-21cbar^2 at 9/20 =", 12-21*cb**2, "=", fmt(12-21*cb**2,8))
print("48-138cbar^2 at 9/20 =", 48-138*cb**2, "=", fmt(48-138*cb**2,8))
print("cbar^2 < 4/7:", cb**2 < F(4,7), cb**2)
print("== L_Q values (rational enclosures)")
for c in (F(21,50), F(11,25), F(9,20)):
    lo, hi = LQ_bounds(c)
    print(c, fmt(lo, 15), fmt(hi, 15))
# reach bound
lo, hi = LQ_bounds(F(9,20))
xb2 = cb*cb*(1+hi/4)
print("== reach bound: (c sqrt(1+L_Q/4))^2 at 9/20 <= ", fmt(xb2, 15), "; 0.525487^2 =", fmt(F('0.525487')**2, 15),
      " bound holds:", xb2 <= F('0.525487')**2, " 0.525487 < 3/5:", F('0.525487') < F(3,5))
print("   value c sqrt(1+L_Q/4) ~", mp.nstr(mp.sqrt(mp.mpf(xb2.numerator)/xb2.denominator), 12))
# U_n upper bound in the contradiction step
for c in (F(11,25), F(9,20)):
    lo, hi = LQ_bounds(c)
    ub = hi + F('1.0977')*hi*(1+c*c*(4+hi))
    print("U_n bound at c =", c, ":", fmt(ub, 8))
print("== b range on window (x <= 0.525487): exact piecewise min/max over [0, 0.525487]")
for name, d in (("d1", D1), ("d2", D2)):
    print(name, fmt(bmin_on(d['b'], F(0), F('0.525487')), 8), fmt(bmax_on(d['b'], F(0), F('0.525487')), 8))

print("== start condition (S): b(c sqrt w0)(1-c^2) - k c^3 (1-c)^2 sqrt w0 > 0")
def S_cell_lb(d, k, c0, c1, l0, l1):
    xlo = c0*sqrt_lo(1+l0/4); xhi = c1*sqrt_hi(1+l1/4)
    bm = bmin_on(d['b'], xlo, xhi)
    assert bm > 0
    return bm*(1-c1*c1) - k*c1**3*(1-c0)**2*sqrt_hi(1+l1/4)
def S_grid(d, k, nc, nl):
    c0, c1 = d['seg']; Lhi = LQ_bounds(c1)[1]
    best = None; arg = None
    for i in range(nc):
        ca = c0+(c1-c0)*i/nc; cb_ = c0+(c1-c0)*(i+1)/nc
        Lc = LQ_bounds(cb_)[1]
        for j in range(nl):
            la = Lc*j/nl; lb = Lc*(j+1)/nl
            v = S_cell_lb(d, k, ca, cb_, la, lb)
            if best is None or v < best: best, arg = v, (ca, cb_, la, lb)
    return best, arg
for name, d, nc, nl in (("d1", D1, 40, 20), ("d2", D2, 20, 20), ("d1", D1, 80, 40), ("d2", D2, 40, 40)):
    best, arg = S_grid(d, d['k'], nc, nl)
    print(name, f"{nc}x{nl} cells: min cell lower bound = {fmt(best, 8)}  (>0: {best > 0}) at c in [{fmt(arg[0],6)},{fmt(arg[1],6)}]")
# true minimum (dense grid, high precision) for comparison
def S_true(d, k, c, L0):
    w0 = 1+L0/4; x = c*mp.sqrt(w0)
    bs = [mp.mpf(v.numerator)/v.denominator for v in d['b']]
    kn = [mp.mpf(v.numerator)/v.denominator for v in KN]
    if x >= kn[-1]: bx = bs[-1]
    else:
        for i in range(len(kn)-1):
            if kn[i] <= x <= kn[i+1]: bx = bs[i]+(x-kn[i])/(kn[i+1]-kn[i])*(bs[i+1]-bs[i]); break
    return bx*(1-c*c) - k*c**3*(1-c)**2*mp.sqrt(w0)
def LQ_mp(c):
    s = c*c; a = 12-21*s; bq = 48-30*s
    return (bq+mp.sqrt(bq*bq+36*s*a))/(2*a)-4
for name, d in (("d1", D1), ("d2", D2)):
    c0, c1 = [mp.mpf(v.numerator)/v.denominator for v in d['seg']]
    k = mp.mpf(d['k'].numerator)/d['k'].denominator
    m = min((S_true(d, k, c0+(c1-c0)*i/200, LQ_mp(c0+(c1-c0)*i/200)*j/100), i, j) for i in range(201) for j in range(101))
    print(name, "dense-grid minimum of the (S) expression (NUM):", mp.nstr(m[0], 8), "at c index", m[1], "L0 frac", m[2]/100)
print("== mutation k*5/4 in (S)")
for name, d, c in (("d1", D1, F(11,25)), ("d1", D1, F(21,50)), ("d2", D2, F(9,20)), ("d2", D2, F(11,25))):
    k = d['k']*F(5,4)
    lo, hi = LQ_bounds(c)
    # exact enclosure of the expression at (c, L0 = L_Q(c)): use L0 in [lo,hi]
    v_hi = bmax_on(d['b'], c*sqrt_lo(1+lo/4), c*sqrt_hi(1+hi/4))*(1-c*c) - k*c**3*(1-c)**2*sqrt_lo(1+lo/4)
    v_lo = bmin_on(d['b'], c*sqrt_lo(1+lo/4), c*sqrt_hi(1+hi/4))*(1-c*c) - k*c**3*(1-c)**2*sqrt_hi(1+hi/4)
    v0 = S_cell_lb(d, k, c, c, F(0), F(0))
    v0h = bmax_on(d['b'], c*sqrt_lo(F(1)), c*sqrt_hi(F(1)))*(1-c*c) - k*c**3*(1-c)**2*sqrt_lo(F(1))
    print(name, "c =", c, ": at L0=L_Q(c) value in [", fmt(v_lo, 8), ",", fmt(v_hi, 8), "]; at L0=0 value in [", fmt(v0,8), ",", fmt(v0h,8), "]")
