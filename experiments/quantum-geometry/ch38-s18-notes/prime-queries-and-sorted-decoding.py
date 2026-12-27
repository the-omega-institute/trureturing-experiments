"""Checks for prime-queries-and-sorted-decoding.md.  Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/prime-queries-and-sorted-decoding.py
Gate tables use integers and fractions, the other checks double precision.
"""

from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import asin, atan, cos, pi, sin, sqrt, tan
from random import Random

from notes_common import QI, UNITS, check, close, conj, dot, finish, qmul


def trigram(n):
    return tuple(1 - 2*(n >> j & 1) for j in range(3))


def turn(q, v):
    return qmul(qmul(q, v), conj(q))


frame = []
for g in range(64):
    a, b = UNITS[trigram(g & 7)], UNITS[trigram(g >> 3)]
    n, w = turn(a, QI), turn(a, turn(conj(b), QI))
    m = qmul(n, w)
    frame.append((tuple(int(x) for x in w[1:]), tuple(int(x) for x in m[1:])))
groups = defaultdict(list)
for g in range(64):
    groups[frame[g]].append(g)
planes = defaultdict(set)
for w, m in groups:
    ax = tuple([abs(x) for x in v].index(1) for v in (w, m))
    planes[tuple(sorted(ax))].add((w, m))
check("16 frames, four gates each", len(groups) == 16 and all(len(v) == 4 for v in groups.values()))
check("planes (e1,e2) and (e1,e3), all signs and orders", set(planes) == {(0, 1), (0, 2)} and all(len(v) == 8 for v in planes.values()))


def bits(d):
    return tuple(d >> j & 1 for j in range(6))


same = {bits(a ^ b) for v in groups.values() for a in v for b in v if a != b}
want = {tuple(int(c) for c in s) for s in "000101 000110 101011 101101 101110 110011 110101 110110".split()}
check("eight differences inside the frames", same == want)


def rec(total, parts):
    if parts == 1:
        yield (total,)
        return
    for t in range(total + 1):
        for rest in rec(total - t, parts - 1):
            yield (t,) + rest


def designs(r):
    return {(0, 0, 0) + p for p in permutations((r, r + 1, r + 1))} | {(1, 0, 0, r + 1, r, r)}


for r in range(4):
    good = {k for k in rec(3*r + 2, 6) if all(dot(k, d) >= 2*r + 1 for d in same)}
    none = not any(all(dot(k, d) >= 2*r + 1 for d in same) for k in rec(3*r + 1, 6))
    check("r = %d: the shortest queries have length %d and are the four stated ones" % (r, 3*r + 2), good == designs(r) and none)


def matrix(a, b):
    (w, m), (x, y) = frame[a], frame[b]
    return dot(w, x), dot(w, y), dot(m, x), dot(m, y)


PAIRS = [(bits(a ^ b), matrix(a, b)) for a in range(64) for b in range(64) if a != b]
ID, REFL, SWAP = (1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0)
tables = {}
for r in range(5):
    for k in sorted(designs(r)):
        ms = {m for d, m in PAIRS if dot(k, d) <= 2*r}
        tables[k, r] = ms
        least = {t: min(dot(k, d) for d, m in PAIRS if m == t) for t in (REFL, SWAP, (0, 0, 1, 0))}
        ok = ID not in ms and {(1, 0, 0, 0), (-1, 0, 0, 0), (0, 0, 0, 1), (0, 0, 0, -1), REFL, SWAP, (0, -1, -1, 0)} <= ms
        ok = ok and least == {REFL: 0, SWAP: r, (0, 0, 1, 0): 0}
        ok = ok and {d for d, m in PAIRS if m == (0, 0, 1, 0) and dot(k, d) == 0} >= {(0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0)}
        check("(F1)-(F4) for r = %d, query %s" % (r, k), ok)
check("tables are the same for r = 2, 3, 4",
      all({frozenset(tables[k, r]) for k in designs(r)} == {frozenset(tables[k, 2]) for k in designs(2)} for r in (3, 4)))

for c, s in ((F(3, 5), F(4, 5)), (F(-3, 5), F(4, 5)), (F(5, 13), F(-12, 13)), (F(273, 305), F(136, 305))):
    ok = True
    for (k, r), ms in tables.items():
        top = max(M[0]*c*c + (M[1] + M[2])*c*s + M[3]*s*s for M in ms)
        ok = ok and 2 - 2*top == 2*min(c*c, s*s, (abs(c) - abs(s))**2)
    check("least squared distance at (c, s) = (%s, %s)" % (c, s), ok)

rng = Random(7)
VIEWS = {frozenset(ms) for ms in tables.values()}


def inner(M, p, q):
    return M[0]*cos(p)*cos(q) + M[1]*cos(p)*sin(q) + M[2]*sin(p)*cos(q) + M[3]*sin(p)*sin(q)


ok = True
for _ in range(40):
    lo, hi = sorted(rng.uniform(0, pi/4) for _ in range(2))
    want2 = 2*min(sin(lo), cos(hi) - sin(hi))**2
    grid = [lo + (hi - lo)*i/8 for i in range(9)]
    for ms in VIEWS:
        got = min(2 - 2*inner(M, p, q) for M in ms for p in grid for q in grid)
        ok = ok and abs(got - want2) < 1e-12
check("Proposition 2 on 40 windows", ok)
ok = True
for d in (.05, .3, .6, .78):
    lo = atan((cos(d) - sin(d))/(1 + cos(d) + sin(d)))
    ok = ok and abs(sin(lo) - cos(lo + d) + sin(lo + d)) < 1e-14 and 0 <= lo <= pi/4 - d + 1e-12
check("best position of a window", ok)

# Section 4.
T = 1/(2*sqrt(2))


def theta(t):
    return 2*atan(1/(2*t))


def height(x):
    return 1/(2*tan(x/2))


check("largest band width below 0.68", theta(T) - theta(2*T) < .68 and
      all(theta(x/50) - theta(x/25) <= theta(T) - theta(2*T) + 1e-15 for x in range(1, 500)))
ok = True
for case in range(60):
    T0 = rng.choice((T, 1.0, 5.0, 14.2))
    t0 = T0*(1 + rng.random())
    A, B = theta(T0) - theta(t0), theta(t0) - theta(2*T0)
    eta = rng.choice((0, 1e-3, .01, .05, .2, .9))
    dl = 2*asin(min(1, eta))
    N = 400
    brute = 0
    for i in range(N + 1):
        x = A - (A + B)*i/N
        for y in (x + dl, x - dl, -x + dl, -x - dl):
            y = min(A, max(-B, y))
            if abs(abs(x) - abs(y)) <= dl + 1e-12:
                brute = max(brute, abs(height(theta(t0) + x) - height(theta(t0) + y)))
    R, L = (lambda v: height(theta(t0) - v)), (lambda u: height(theta(t0) + u))
    val = max(R(min(B, A + dl)) - L(min(A, B + dl)), R(B) - R(max(0, B - dl)))
    slack = 2*(height(theta(2*T0)) - height(theta(2*T0) + (A + B)/N))
    ok = ok and brute <= val + 1e-9 and brute >= val - slack
check("Proposition 4 against a grid search, 60 cases", ok)
for r in range(1, 5):
    ok = True
    for k in designs(r):
        for m in range(r + 1, 2*r + 1):
            ms = {M for d, M in PAIRS if dot(k, d) <= 2*r - m} | {ID}
            for i in range(9):
                for j in range(9):
                    u, v = pi/4*i/8, pi/4*j/8
                    top = max(inner(M, pi/4 + u, pi/4 - v) for M in ms)
                    ok = ok and abs(top - max(cos(u + v), cos(pi/4 - u)*cos(pi/4 - v))) < 1e-12
    check("Proposition 6, largest inner product, r = %d" % r, ok)
A = (theta(T) - theta(2*T))/2
gap = cos(pi/4 - A)**2 - cos(2*A)
check("a case with a true jump at eta_*: f(A) f(B) - cos(A + B) = %.6f > 0" % gap, gap > 0)

# Section 6.
ok = True
for _ in range(300):
    a, lam = rng.uniform(.01, pi/4 - .01), rng.random()
    p, q = (rng.uniform(a, pi/2 - a) for _ in range(2))
    al, be = 2*cos(a)**2, 2*lam**2*sin(a)**2
    L2, K = cos(a)**2 + lam**2*sin(a)**2, cos(a)**2 - lam**2*sin(a)**2
    form = 4*(L2 - max(L2*cos(p - q), K*cos(p + q - pi/2)))
    for ms in VIEWS:
        got = min(2*(al + be) - 2*(al*inner(M, p, q) + be*inner(M, p + pi/2, q + pi/2)) for M in set(ms) | {ID})
        ok = ok and abs(got - form) < 1e-12
check("Proposition 8 for 300 random cases", ok)
close("radius for a centred band", sqrt(2)*sin(pi/4 - .1), sqrt(1 - sin(.2)), 1e-14)

# Section 7.


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def radius(nu, k1, k2, w, m, p):
    v = tuple(cos(p)*x + sin(p)*y for x, y in zip(w, m))
    t = tuple(-sin(p)*x + cos(p)*y for x, y in zip(w, m))
    x, y = dot(nu, v), dot(nu, t)
    g11, g22, g12 = k1*k1*(1 - x*x), k2*k2*(1 - y*y), -k1*k2*x*y
    tr, det = g11 + g22, g11*g22 - g12*g12
    return sqrt(max(0, 2*det/(tr + sqrt(max(0, tr*tr - 4*det)))))


def worst(nu, k1, k2, lo, hi, n=24):
    return min(radius(nu, k1, k2, w, m, lo + (hi - lo)*i/n) for w, m in groups for i in range(n + 1))


ok = True
for _ in range(6):
    a, lam = rng.uniform(.05, .7), rng.uniform(.1, 1)
    lo, hi = rng.uniform(a, pi/4), rng.uniform(pi/4, pi/2 - a)
    s = min(lo, pi/2 - hi)
    k1, k2 = sqrt(2)*cos(a), sqrt(2)*lam*sin(a)
    tau = k1**2*(1 - sin(s)**2/2) + k2**2*(1 - cos(s)**2/2)
    rho = sqrt((tau - sqrt(tau*tau - 2*k1**2*k2**2))/2)
    ok = ok and abs(worst((0, 1/sqrt(2), 1/sqrt(2)), k1, k2, lo, hi) - rho) < 1e-12
    for _ in range(150):
        nu = [rng.gauss(0, 1) for _ in range(3)]
        if rng.random() < .5:
            nu = [rng.gauss(0, .05), 1 + rng.gauss(0, .05), 1 + rng.gauss(0, .05)]
        l = sqrt(dot(nu, nu))
        # The grid of phases can miss the worst one by a small amount.
        ok = ok and worst([x/l for x in nu], k1, k2, lo, hi) <= rho + 2e-3*k2
check("Proposition 9: value and no better normal among 900 tried", ok)
for T0 in (1e2, 1e4):
    sg, lam = .5, .8
    a, dl = sg/T0, theta(T0) - theta(2*T0)
    s = pi/4 - dl/2
    k1, k2 = sqrt(2)*cos(a), sqrt(2)*lam*sin(a)
    tau = k1**2*(1 - sin(s)**2/2) + k2**2*(1 - cos(s)**2/2)
    rho = sqrt(k1**2*k2**2/(tau + sqrt(tau*tau - 2*k1**2*k2**2)))
    close("T times radius at T = %g" % T0, rho*T0, 2*lam*sg/sqrt(3), 1/T0)
w, m = next(iter(groups))
v, t = [3*x for x in w], [.2*x for x in m]
check("triple product sign changes when the axes are exchanged", cross(v, t) == tuple(-x for x in cross(t, v)))
finish()
