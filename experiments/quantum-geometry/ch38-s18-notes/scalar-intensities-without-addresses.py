"""Checks for scalar-intensities-without-addresses.md: exact fractions, then a numerical search.

Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/scalar-intensities-without-addresses.py
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import atan, cos, pi, sin, sqrt
import random

from notes_common import SIGNS, UNITS, check, conj, dot, finish, qmul

A = [UNITS[s] for s in SIGNS]


def up(q):
    return q if next(x for x in q if x) > 0 else tuple(-x for x in q)


dirs = Counter(up(qmul(conj(a), b)) for a in A for b in A)
check("12 directions: four 8 times, eight 4 times",
      len(dirs) == 12 and all(n == (8 if max(q) == 1 else 4) for q, n in dirs.items()))
law = {up((F(1), F(0), F(0), F(0))): F(1)}
for d in range(1, 5):
    for _ in range(2):
        nxt = defaultdict(F)
        for q, x in law.items():
            for a in A:
                nxt[up(qmul(q, a))] += x/8
        law = dict(nxt)
    c = (1 + 2*F(1, 4**d))/3
    check("weights at depth %d: c = %s" % (d, c),
          all(x == (c/4 if max(q) == 1 else (1 - c)/8) for q, x in law.items()) and len(law) == 12)

QS = [(1, 2, 3, 4), (1, 0, 0, 0), (1, 1, 1, 1), (5, -3, 1, 0), (7, 2, 2, -2)]
for d in range(1, 5):
    dl = F(1, 4**d)
    c = (1 + 2*dl)/3
    ok = True
    for q in QS:
        n = F(dot(q, q))
        p = [None] + [sum((F(x*x)/n)**j for x in q) for j in range(1, 5)]
        m = {}
        for j in (2, 3, 4):
            coord = sum((F(x*x)/n)**j for x in q)/4
            half = sum((F(dot(q, (1,) + s)**2)/(4*n))**j for s in SIGNS)/8
            m[j] = c*coord + (1 - c)*half
        g = 1 - c
        p2 = (m[2] - g*F(3, 16))/(dl/4)
        p3 = (m[3] - g*(15 - 30*p2)/64)/F(1, 4)
        p4 = (m[4] - g*(105 - 420*p2 + 140*p2**2 + 448*p3)/256)/((7*dl - 5)/8)
        ok = ok and [p2, p3, p4] == p[2:]
        e1, e2 = F(1), (1 - p2)/2
        e3 = (e2 - p2 + p3)/3
        e4 = (e3 - e2*p2 + p3 - p4)/4
        ok = ok and all(y**4 - e1*y**3 + e2*y**2 - e3*y + e4 == 0 for y in (F(x*x)/n for x in q))
    check("inversion of m2, m3, m4 at depth %d for %d inputs" % (d, len(QS)), ok)
check("coefficients 1/16, 1/4, -13/32 at depth 1", (F(1, 4)/4, (7*F(1, 4) - 5)/8) == (F(1, 16), F(-13, 32)))
for d in range(1, 6):
    dl = F(1, 4**d)
    c = (1 + 2*dl)/3
    res = []
    for q in ((2, 0, 0, 0), (1, 1, 1, 1)):
        r = defaultdict(F)
        for x in q:
            r[F(x*x, 4)] += c/4
        for s in SIGNS:
            r[F(dot(q, (1,) + s)**2, 16)] += (1 - c)/8
        res.append(r)
    tv = sum(abs(res[0][k] - res[1][k]) for k in set(res[0]) | set(res[1]))/2
    check("total variation at depth %d is %s" % (d, tv), tv == dl)


def hist(w, v):
    s = [w*w]*8 + [x*x for x in v]*8 + [(w + dot(e, v))**2/4 for e in SIGNS]*4
    return sorted(s)


eps = 0.01
a, b = cos(pi/4 - eps), sin(pi/4 - eps)
check("exchange of w and x gives the same histogram",
      max(abs(x - y) for x, y in zip(hist(a, (b, 0, 0)), hist(b, (a, 0, 0)))) < 1e-15)
top = 2*atan(1/sqrt(11))
random.seed(1)


def sphere():
    while True:
        v = [random.uniform(-1, 1) for _ in range(3)]
        n = sqrt(dot(v, v))
        if 0.1 < n <= 1:
            return [x/n for x in v]


low = 9
worst_eq = 0
for _ in range(4000):
    o, p = random.uniform(0, top), random.uniform(0, top)
    if random.random() < 0.5:
        p = min(top, abs(o + random.uniform(-.02, .02)))
    delta = max(abs(cos(o) - cos(p))/2, abs(sin(o) - sin(p))/4)
    v, u = sphere(), sphere()
    if random.random() < 0.3:
        u = v
    d = max(abs(x - y) for x, y in zip(hist(cos(o/2), [sin(o/2)*x for x in v]), hist(cos(p/2), [sin(p/2)*x for x in u])))
    low = min(low, d - delta)
    e = max(abs(x - y) for x, y in zip(hist(cos(o/2), (sin(o/2), 0, 0)), hist(cos(p/2), (0, sin(p/2), 0))))
    worst_eq = max(worst_eq, abs(e - delta))
check("Proposition 3, lower bound on 4000 random pairs", low > -1e-14)
check("Proposition 3, equality on the coordinate axes", worst_eq < 1e-14)
q = hist(11/sqrt(132), [x/sqrt(132) for x in (3, 1, 1)])
check("(11,3,1,1): squares meet the middle layer", abs(q[23] - 9/132) < 1e-15 and abs(q[24] - 9/132) < 1e-15)
finish()
