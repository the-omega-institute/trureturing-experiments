#!/usr/bin/env python3
"""First two terms of C(K) for large K.  Standard library only.

Exact rational coefficients, then a decimal comparison at finite K.
See reader-constant-large-condition-number.md.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F

getcontext().prec = 60
checks = 0


def check(name, ok):
    global checks
    if not ok:
        raise SystemExit("FAIL " + name)
    checks += 1
    print("ok  ", name)


def g(q, x):
    return 15*(34*q+16*x)/(900+256*(q*q+x*x)+1088*q*x)


def g_q(q, x):
    return 15*(30600-8704*x*x-8704*q*q-8192*q*x)/(900+256*(q*q+x*x)+1088*q*x)**2


one = F(1)
q0 = F(7, 25)
B0 = g(q0, one)
a = 1/B0
v0 = 6*B0/5
U1 = g_q(q0, one)*F(48, 25)*v0/B0**2
u0 = U1/(2*a)
check("B_0 = 119625/462722, so the coefficient of K is 462722/119625", a == F(462722, 119625))
check("limit of v is 71775/231361", v0 == F(71775, 231361))
check("U'(0) = 885024/767195 > 0", U1 == F(885024, 767195))
check("limit of K^2 t is 16594200/111284641", u0 == F(16594200, 111284641))
check("coefficient of 1/K is 1468626526080/17075404030399",
      U1**2/(4*a) == F(1468626526080, 17075404030399))
check("g(3/5,1) > B_0 (both settings on one side of zero)", g(F(3, 5), one) > B0)
check("at the crossing the other two divided differences are 3v/10 and 97.2/871.4308 < B_0",
      3*v0/10 < B0 and 15*(16-34*q0)/(900+256*(q0**2+1)-1088*q0) < B0)


def AB(t, v):
    x, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    w = t*v
    c, y = (1-w*w)/(1+w*w), 2*w/(1+w*w)
    ys = v*(1+t*t)/(1+w*w)
    A = 15*ys*(34*x-16*c)/((34-16*c*x)**2-256*y*y*s*s)
    return A, g((7*c-24*y)/25, x)


def ratio(K, t):
    lo, hi = D(0), D(1)
    for _ in range(170):
        m = (lo+hi)/2
        A, B = AB(t, m)
        if A < B:
            lo = m
        else:
            hi = m
    return K*(1+t*t)/(1+K*K*t*t)/AB(t, lo)[1], lo


def dec(f):
    return D(f.numerator)/D(f.denominator)


scaled = []
for K in (D(10)**2, D(10)**3, D(10)**4):
    lo, hi = D(0), 1/K**2
    for _ in range(130):
        p, q = lo+(hi-lo)/3, hi-(hi-lo)/3
        if ratio(K, p)[0] < ratio(K, q)[0]:
            lo = p
        else:
            hi = q
    C, v = ratio(K, lo)
    rem = (C - dec(a)*K - dec(U1**2/(4*a))/K)*K**3
    scaled.append(rem)
    print(f"      K = {K:.0f}: K^2 t = {K*K*lo:.10f}, v = {v:.10f}, K^3 * remainder = {rem:.8f}")
check("numerical: K^3 * remainder stays bounded and converges",
      abs(scaled[2]-scaled[1]) < abs(scaled[1]-scaled[0]) < 1)
print(f"PASS {checks} checks")
