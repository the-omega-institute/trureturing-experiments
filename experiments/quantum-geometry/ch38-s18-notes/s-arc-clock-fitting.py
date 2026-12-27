"""Checks for s-arc-clock-fitting.md: exact finite steps and floating-point comparisons.

Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/s-arc-clock-fitting.py
"""

from collections import Counter
from fractions import Fraction as F
from math import acos, atan, cos, floor, hypot, pi, sin, sqrt

from notes_common import SIGNS, UNITS, QI, check, close, conj, finish, qmul


def outer(t):
    return (1 - cos(pi*t))/2, sin(pi*t)/2


def inner(t):
    if t <= .5:
        return sin(pi*t)**2/2, sin(2*pi*t)/4
    x, y = inner(1 - t)
    return 1 - x, -y


# --- the retained direction (cos a, -sin a) ---------------------------------------------------------------
def o_read(a, t):
    return (cos(a) - cos(pi*t - a))/2


def s_read(a, t):
    return (cos(a) - cos(2*pi*t - a))/4 if t <= .5 else cos(a) - s_read(a, 1 - t)


ok = True
for a in (-1.2, -.3, 0, .2, 1.1):
    for k in range(101):
        t = k/100
        for p, r in ((outer(t), o_read(a, t)), (inner(t), s_read(a, t))):
            ok = ok and abs(cos(a)*p[0] - sin(a)*p[1] - r) < 1e-13
check("scalar readings of both paths", ok)
ok = True
for k in range(-50, 51):
    a = k*pi/100
    grid = [j/2000 for j in range(2001)]
    o, s = [o_read(a, t) for t in grid], [s_read(a, t) for t in grid]
    ok = ok and max(max(o) - max(s), min(s) - min(o)) >= (1 - cos(a))/4 - 1e-6
check("extreme values differ by at least (1 - cos a)/4 for 101 directions", ok)


def fitted_error(K, alpha, n=20000):
    """Largest error of the clock of section 3 for the direction a = alpha/K."""
    m = 1/K
    a = alpha*m
    c, t0 = cos(a), a/pi
    grid = sorted({k/n for k in range(n + 1)} | {x + 4*m*(k/2000 - .5) for x in (0, .5, 1) for k in range(2001)
                                                  if 0 <= x + 4*m*(k/2000 - .5) <= 1})
    b = []
    for t in grid:
        if t < t0:
            b.append(2*t)
            continue
        cap = 1 - m*(1 - t)
        b.append(cap if t > 1 - t0 else min(cap, (a + acos(max(-1, min(1, c - 2*s_read(a, t)))))/pi))
    f = [x - m*t for x, t in zip(b, grid)]
    up, down, x = [], [], -1e9
    for y in f:
        x = max(x, y)
        up.append(x)
    x = 1e9
    for y in reversed(f):
        x = min(x, y)
        down.append(x)
    down.reverse()
    v = [m*t + (p + q)/2 for t, p, q in zip(grid, up, down)]
    assert abs(v[0]) < 1e-12 and abs(v[-1] - 1) < 1e-12
    assert all(m*(t2 - t1) - 1e-11 <= v2 - v1 <= 2.001*(t2 - t1) + 1e-11
               for t1, t2, v1, v2 in zip(grid, grid[1:], v, v[1:]))
    return max(abs(s_read(a, t) - o_read(a, x)) for t, x in zip(grid, v))


for alpha, tol in ((0, 1e-4), (.25, 1e-4), (.5, 4e-4), (.75, 4e-4), (1.5, 2e-3)):
    want = max(alpha**2, max(0, 1 - alpha)**2)/8
    close("K^2 times the error of the fitted clock, K = 512, a = %g/K" % alpha, 512**2*fitted_error(512, alpha), want, tol)


def feasible(K, a, error, n=400):
    """Does some clock with 1/K <= v' <= K keep the scalar error at the sample times below the given bound?"""
    c = cos(a)
    m = 1/K
    grid = sorted({k/n for k in range(n + 1)} | {.5 + 3*m*k/60 for k in range(-20, 21)} | {1 - m*k/60 for k in range(21)})
    reach, last = [(0., 0.)], 0.
    for t in grid[1:]:
        s = s_read(a, t)
        lo, hi = c - 2*(s + error), c - 2*(s - error)
        if lo > 1 or hi < -1:
            return False
        p, q = acos(min(1, hi)), acos(max(-1, lo))
        allowed = [(max(0, (a - q)/pi), min(1, (a - p)/pi)), (max(0, (a + p)/pi), min(1, (a + q)/pi))]
        if t == 1:
            allowed = [(1., 1.)]
        dt = t - last
        new = sorted((max(x, u + m*dt), min(y, w + K*dt)) for x, y in allowed for u, w in reach
                     if max(x, u + m*dt) <= min(y, w + K*dt) + 1e-14)
        reach = []
        for x, y in new:
            if reach and x <= reach[-1][1]:
                reach[-1] = (reach[-1][0], max(y, reach[-1][1]))
            else:
                reach.append((x, y))
        if not reach:
            return False
        last = t
    return True


K = 64
check("K = 64: no direction |a| <= pi/2 allows a clock with error 0.97/(32 K^2)",
      not any(feasible(K, k*pi/2/4000, .97/32/K**2) for k in range(-4000, 4001)))
check("K = 64: a = 1/(2K) - 1/(4K^2) allows a clock with error 1.05/(32 K^2) at the sample times",
      feasible(K, .5/K - .25/K**2, 1.05/32/K**2))
for r, want in ((1.5, 1/8), (2, 1/8), (2.5, 1/12.5), (3, 1/18), (3.8, 1/28.88), (4, 1/32), (7, 1/32)):
    K, H = 4000, floor(r*4000)
    best = min([1/8] + [max((2*atan(1/q)*K)**2, max(0, 1 - 2*atan(1/q)*K)**2)/8 for q in range(1, H + 1)])
    close("best rational mounting of height H = %g K" % r, best, want, 2e-4)

# --- the 64 gates ------------------------------------------------------------------------------------------
kinds = Counter()
for x in SIGNS:
    for y in SIGNS:
        q = qmul(UNITS[x], conj(UNITS[y]))
        n = qmul(qmul(q, QI), conj(q))
        assert sorted(map(abs, n)) == [0, 0, 0, 1]
        kinds["xyz"[[abs(v) for v in n[1:]].index(1)]] += 1
check("missing coordinate x, y, z for 32, 16, 16 gates", kinds == {"x": 32, "y": 16, "z": 16})
grid = [k/200000 for k in range(200001)]
gap = [(p[0] - q[0], p[1] - q[1]) for p, q in ((inner(t), outer(t)) for t in grid)]
close("largest height difference 3 sqrt(3)/8", max(abs(g[1]) for g in gap), 3*sqrt(3)/8, 1e-9)
close("largest difference along the diameter 1/8", max(abs(g[0]) for g in gap), 1/8, 1e-9)
close("largest distance sqrt(7)/4", max(hypot(*g) for g in gap), sqrt(7)/4, 1e-9)


# --- first variation at K = 1 -------------------------------------------------------------------------------
def two_times(d1, d2):
    p, q = ((inner(t)[0] - outer(t + d)[0], inner(t)[1] - outer(t + d)[1]) for t, d in ((1/3, d1), (2/3, d2)))
    return abs(p[0]*q[1] - p[1]*q[0])/max(hypot(p[0] + q[0], p[1] + q[1]), hypot(p[0] - q[0], p[1] - q[1]))


close("two times without offset give 1/8", two_times(0, 0), 1/8, 1e-15)
e = 1e-5
close("derivative in the first offset", (two_times(e, 0) - two_times(-e, 0))/(2*e), -3*pi*sqrt(3)/16, 1e-8)
close("derivative in the second offset", (two_times(0, e) - two_times(0, -e))/(2*e), pi*sqrt(3)/16, 1e-8)
eps = 1e-4
eta = eps/(1 + eps)
beta = -pi*eta/6
worst = 0
for t in grid:
    v = t + eta*(t if t <= 1/3 else max(0, 2/3 - t))
    p, q = inner(t), outer(v)
    worst = max(worst, abs(cos(beta)*(p[0] - q[0]) + sin(beta)*(p[1] - q[1])))
close("gain of the explicit clock divided by epsilon", (1/8 - worst)/eps, pi*sqrt(3)/16, 1e-3)
finish()
