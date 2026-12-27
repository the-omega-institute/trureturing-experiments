"""Checks for two-circles-and-planar-loops.md in double precision.  Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/two-circles-and-planar-loops.py
"""

from cmath import exp as cexp
from math import acos, asin, cos, exp, pi, sin, sqrt
from random import Random

from notes_common import T24, check, close, conj, dot, finish, qmul, simpson

GAMMA1 = 14.134725141734693  # first ordinate of the zeta zeros, literature value
h = 0.01


def circles(lam):
    a = pi*h*(1 - exp(-lam/2))/(lam/2)
    b = exp(-lam/2)*a
    return a, b, qmul((cos(b), -sin(b), 0, 0), (cos(a), 0, 0, -sin(a)))


T = [tuple(float(x) for x in t) for t in T24]
lam = 1/(4*GAMMA1**2)
check("lambda below 1/784", lam < 1/784)
a, b, q = circles(lam)
close("a from the integral", 2*pi*h*simpson(lambda u: exp(-lam*u), 0, .5), a, 1e-14)
close("b from the integral", 2*pi*h*simpson(lambda u: exp(-lam*u), .5, 1), b, 1e-14)
y = sin(a)*sin(b)
close("j-component", -q[2], y, 1e-16)
close("distance 2 arcsin y", 2*asin(y), 0.0019708051334, 5e-14)
for lm in (1e-9, lam, 1/784):
    a1, b1, q1 = circles(lm)
    w, x, y1, z = (abs(t) for t in q1)
    check("bounds of the proof at lambda = %.3g" % lm,
          .0313 < b1 < a1 < .0315 and min(x, z) > .031 and y1 < .001 and (w - x - y1 - z)/2 > .46 and exp(-lm/2) > .999)
    check("least |<q, e>| over the 24 units is y", abs(min(abs(dot(q1, e)) for e in T) - y1) < 1e-15)

n = sqrt(1 - y*y)
p = (q[0]/n, q[1]/n, 0.0, q[3]/n)


def dist(s, t):
    m = tuple(u - v for u, v in zip(s, t))
    k = tuple(u + v for u, v in zip(s, t))
    return 4*asin(min(sqrt(dot(m, m)), sqrt(dot(k, k)))/2)


check("same gates give the distance 2 arcsin y for all 576 pairs of factors",
      all(abs(dist(qmul(qmul(l, q), conj(r)), qmul(qmul(l, p), conj(r))) - 2*asin(y)) < 1e-14 for l in T for r in T))
rng = Random(3)
low = 9
for _ in range(3000):
    f, g = rng.uniform(0, 2*pi), acos(rng.uniform(-1, 1))
    v = (cos(g), sin(g)*cos(f), 0.0, sin(g)*sin(f)) if rng.random() < .3 else None
    if v is None:
        v = [c + rng.uniform(-.002, .002) for c in p]
        v[2] = 0.0
        s = sqrt(dot(v, v))
        v = tuple(c/s for c in v)
    for e in T:
        low = min(low, dist(q, qmul(e, v)), dist(q, qmul(v, e)))
check("no sampled planar attitude is closer", low >= 2*asin(y) - 1e-14)


def tent(u):
    return max(0.0, 1 - abs(4*u - 1))


def theta(u, C):
    return 2*pi*u + C*(tent(u) + tent(u - .5))


def pieces(f):
    return sum(simpson(f, k/4, (k + 1)/4, 400) for k in range(4))


def U(C):
    """h int exp(-lam u) d theta with d theta = 2 pi + C (+4, -4, +4, -4) on the quarters."""
    return h*sum(simpson(lambda u: exp(-lam*u)*(2*pi + C*(4, -4, 4, -4)[k]), k/4, (k + 1)/4, 400) for k in range(4))


slope = h*lam*pieces(lambda u: exp(-lam*u)*(tent(u) + tent(u - .5)))
close("slope of U in C", U(1) - U(0), slope, 1e-12)
check("slope positive", slope > 0)
close("tent loop closes, C = 7", abs(pieces(lambda u: cexp(1j*theta(u, 7)))), 0, 1e-10)
half = acos(p[0])
C = (2*half - U(0))/slope
close("a finite C reaches the projected attitude", U(C)/2, half, 1e-9)
finish()
