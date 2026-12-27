"""Numerical checks of the constants in zeta-zero-catalogues.md (no proof of the limits).

Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/zeta-zero-catalogues.py
"""

from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product
from math import acos, asin, atan, cos, isclose, pi, sin, sqrt, tan

from notes_common import check, close, finish


def theta(t):
    return 2*atan(1/(2*t))


def height(x):
    return 1/(2*tan(x/2))


vals = set()
for k in product(range(-2, 3), repeat=6):
    x = F(1)
    for p, e in zip((2, 3, 5, 7, 11, 13), k):
        x *= F(p)**e
    vals.add(x)
check("different modes have different frequencies (|k_p| <= 2)", len(vals) == 5**6)

for T in (1e3, 1e5):
    close("uncalibrated radius times T, T = %g" % T, T*sin(theta(2*T))/sqrt(2), 1/(2*sqrt(2)), 1/T)
    d = theta(T) - theta(2*T)
    lo = atan((cos(d) - sin(d))/(1 + cos(d) + sin(d)))
    close("calibrated radius, second term, T = %g" % T, T*(1/sqrt(10) - sin(lo)/sqrt(2)), 3/(5*sqrt(10)), 1/T)

T = 1e4
for kap in (0.0, .01, .1, .24, .25, 1.0):
    dl = 2*asin(kap/T)
    t = max(T, height(theta(2*T) + dl))
    close("Theorem 1 (c), kappa = %g" % kap, (2*T - t)/2/T, min(.5, 4*kap/(1 + 4*kap)), 1e-7)


def crossing(A, B, L, R, dl):
    return max(R(min(B, A + dl)) - L(min(A, B + dl)), R(B) - R(max(0, B - dl)))/2


for x0 in (1.1, 4/3, 1.9):
    for kap in (.001, .05, .3):
        t0 = theta(T*x0)
        exact = crossing(theta(T) - t0, t0 - theta(2*T), lambda u: height(t0 + u), lambda v: height(t0 - v), 2*asin(kap/T))/T
        lim = crossing(1 - 1/x0, 1/x0 - .5, lambda u: 1/(1/x0 + u), lambda v: 1/(1/x0 - v), 2*kap)
        close("Theorem 2, x0 = %.4g, kappa = %g" % (x0, kap), exact, lim, 1e-6)

T = 1e3
for sg, kap in ((.1, .3), (.2, .5)):
    a = sg/T
    close("Theorem 3, direct budget", T*acos(1 - kap**2/T**2), sqrt(2)*kap, 1e-5)
    close("Theorem 3, mirror budget", T*acos((1 - kap**2/T**2)/cos(2*a)), sqrt(2*kap**2 - 4*sg**2), 1e-5)

getcontext().prec = 60


def dcos(x):
    s = term = Decimal(1)
    for n in range(1, 40):
        term *= -x*x/((2*n - 1)*(2*n))
        s += term
    return s


for a in (Decimal("0.01"), Decimal("0.0001")):
    c = (1 - 2*a*a)/dcos(2*a)
    w2 = 2*(1 - c) + (1 - c)**2/3  # arccos(c)^2 up to third order in 1 - c
    close("critical tolerance over a^2 at a = %s" % a, float(w2.sqrt()/(a*a)), 2/sqrt(3), 5*float(a*a))

for x0 in (1.1, 4/3, 1.9):
    q = 1/x0
    M = min(1 - q, q - .5)
    n = 4000
    best = 0
    for i in range(n + 1):
        u = .5 + .5*i/n
        v = 2*q - u
        if .5 - 1e-12 <= v <= 1 + 1e-12:
            best = max(best, abs(1/u - 1/v))
    close("largest mirror difference, x0 = %.4g" % x0, best, 1/(q - M) - 1/(q + M), 2e-3)
for sg in (.05, .2, .4):
    b = min(2*sg, .5)
    close("largest direct difference, sigma = %g" % sg, max(1/u - 1/min(1, u + 2*sg) for u in (.5 + .5*i/1000 for i in range(1001))),
          2 - 1/(.5 + b), 1e-12)

T, x0 = 1e4, 1.4
Q = lambda s: height(2*theta(T*x0) - theta(s))
ok = True
for i in range(1, 20):
    s = T*(1.09 + .3*i/20)
    h = 1.0
    d1, d2 = (Q(s + h) - Q(s - h))/(2*h), (Q(s + h) - 2*Q(s) + Q(s - h))/h**2
    ok = ok and isclose(d1, -Q(s)**2/s**2, rel_tol=1e-4) and isclose(d2, 2*Q(s)**3/s**4 + 2*Q(s)**2/s**3, rel_tol=1e-3)
check("derivatives of the mirror height", ok)
check("shift by one mirror pair: pi/2 - phi exchanges the axes", isclose(cos(pi/2 - .3), sin(.3)))
finish()
