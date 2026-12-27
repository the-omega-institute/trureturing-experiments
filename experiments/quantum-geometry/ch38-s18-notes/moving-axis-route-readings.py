"""Exact and interval checks for moving-axis-route-readings.md.

Needs python-flint (tested with 0.9.0).  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/moving-axis-route-readings.py
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import combinations
from math import comb

from flint import arb, arb_poly, ctx, fmpz_poly

from notes_common import SIGNS, check, conj, finish, qmul

ctx.prec = 160
N = (16*575761)**2


# --- section 1: the 168 forms, as coefficients of xx, yy, zz, xy, xz, yz over the common denominator N ------------
def rotations(route):
    out = []
    for a in SIGNS:
        for b in SIGNS:
            q = qmul(qmul((1,) + a, route), conj((1,) + b))
            out.append([qmul(qmul(q, e), conj(q))[1:] for e in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))])
    return out


FORMS = set()
for g in rotations((745, 144, 0, 0)):
    for h in rotations((756, 65, 0, 0)):
        m = [[sum(x*y for x, y in zip(u, v)) for v in h] for u in g]
        FORMS.add((m[0][0], m[1][1], m[2][2], m[0][1] + m[1][0], m[0][2] + m[2][0], m[1][2] + m[2][1]))
FORMS = sorted(FORMS)
check("745^2 + 144^2 = 756^2 + 65^2 = 575761", 745**2 + 144**2 == 756**2 + 65**2 == 575761)
check("168 different quadratic forms", len(FORMS) == 168)


def at(s, n):
    x, y, z = n
    return s[0]*x*x + s[1]*y*y + s[2]*z*z + s[3]*x*y + s[4]*x*z + s[5]*y*z


def polar(s, u, v):
    return at(s, [a + b for a, b in zip(u, v)]) - at(s, u) - at(s, v)


DIFFS = [tuple(a - b for a, b in zip(p, q)) for p, q in combinations(FORMS, 2)]

# --- section 2: moving away from the pole i ------------------------------------------------------------------------
E1, E2, E3 = (1, 0, 0), (0, 1, 0), (0, 0, 1)
start = [d for d in DIFFS if at(d, E1) == 0]
flat = [d for d in start if polar(d, E1, E2) == polar(d, E1, E3) == 0]
check("four pairs agree at i to first order in all directions", len(flat) == 4)
check("their second order terms are c (y^2 - z^2) with the four stated c",
      all(at(d, E2) == -at(d, E3) and polar(d, E2, E3) == 0 for d in flat)
      and sorted(F(abs(at(d, E2)), N) for d in flat)
      == sorted([F(1510322, 10118761), F(18727200, 10118761), F(64800, 32761), F(722, 32761)]))
along = [d for d in start if polar(d, E1, E2) == 0]
check("96 pairs agree to first order along j", len(along) == 96)
TOP = F(722, 32761)


def second(d, kappa):
    return abs(F(at(d, E2), N) + kappa*F(polar(d, E1, E3), 2*N))


def slowest(kappa):
    return min(second(d, kappa) for d in along)


bad = []
for d in along:
    q, l = F(at(d, E2), N), F(polar(d, E1, E3), 2*N)
    if l:
        bad.append(sorted(((-TOP - q)/l, (TOP - q)/l)))
reach = F(0)
while True:
    more = [b for a, b in bad if a < reach < b]
    if not more:
        # reach itself is allowed; any curvature just below it is excluded
        break
    reach = max(more)
check("least curvature 3652872721/906516000", reach == F(3652872721, 906516000) and slowest(reach) == TOP)
check("every smaller curvature is excluded", all(any(a < k < b for a, b in bad) for k in
                                                 [reach*F(j, 1000) for j in range(1000)] + [reach - F(1, 10**9)]))
check("along the great circle in the direction j only 92 readings are different",
      len({(at(s, E1), polar(s, E1, E2), at(s, E2)) for s in FORMS}) == 92)
check("curvature 0 and 2 give smaller coefficients", slowest(F(0)) == 0 and 0 < slowest(F(2)) < TOP)

# --- section 3: the circle of curvature 5 ----------------------------------------------------------------------------
# u = tan(theta/2)/sqrt(26):  n = (1 + 24 u^2, 2 u, 10 u^2)/(1 + 26 u^2)
X, Y, Z, DEN = fmpz_poly([1, 0, 24]), fmpz_poly([0, 2]), fmpz_poly([0, 0, 10]), fmpz_poly([1, 0, 26])
check("point on the sphere", X*X + Y*Y + Z*Z == DEN*DEN)
MONO = (X*X, Y*Y, Z*Z, X*Y, X*Z, Y*Z)
CURVES = [sum((c*w for c, w in zip(s, MONO)), fmpz_poly([0])) for s in FORMS]
R26 = arb(26).sqrt()


def real_roots(poly, odd=False):
    out = []
    if poly.degree() >= 1:
        for z, mult in poly.complex_roots():
            if z.imag.is_zero():
                if mult % 2 or not odd:
                    out.append(z.real)
            else:
                assert not z.imag.contains(0)
    return out


# one reading: measure of the angles where two error intervals of half width eta meet
ETA_DEN, SCALE = 10**12, 2**112
arcs = ([], [])
bound = 2*N*DEN*DEN
for p, q in combinations(CURVES, 2):
    d = ETA_DEN*(p - q)
    inside = abs(d[4]) < bound[4]
    assert abs(d[4]) != bound[4]
    edges = sorted(real_roots(d - bound, True) + real_roots(d + bound, True))
    assert all(a < b for a, b in zip(edges, edges[1:]))
    turns = []
    for x in edges:
        y = (R26*x).atan()/arb.pi()*SCALE
        turns.append((int(y.lower().floor().unique_fmpz()), int(y.upper().ceil().unique_fmpz())))
    if inside:
        turns = [(-SCALE//2,)*2] + turns + [(SCALE//2,)*2]
    assert len(turns) % 2 == 0
    for a, b in zip(turns[::2], turns[1::2]):
        arcs[0].append((a[1], b[0]))
        arcs[1].append((a[0], b[1]))


def union(pieces):
    total, end = 0, -SCALE//2
    for a, b in sorted(pieces):
        if b > max(a, end):
            total += b - max(a, end)
            end = b
    return total


low, high = (F(union(a), SCALE) for a in arcs)
check("ambiguous share of the angles at eta = 10^-12 lies in 0.0000155118059086609 +- 10^-19",
      F(155118059086608, 10**19) < low <= high < F(155118059086610, 10**19))
tangent = [d for d in (p - q for p, q in combinations(CURVES, 2)) if d[0] == d[1] == 0]
least = min(abs(int(d[2])) for d in tangent)
check("96 pairs touch at the start, the slowest one is unique",
      len(tangent) == 96 and sum(abs(int(d[2])) == least for d in tangent) == 1 and F(least, 4*26*N) == F(722, 26*32761))
lead = (2*arb(26*32761)/722).sqrt()/arb.pi()
crossings = True
for p, q in combinations(CURVES, 2):
    d = p - q
    crossings = crossings and (d[4] != 0 or d[3] != 0)
    crossings = crossings and all(mult == 1 or (z.contains(0) and d[0] == 0) for z, mult in d.complex_roots() if z.imag.is_zero())
check("all other coincidences on the circle are simple crossings", crossings)
check("the term sqrt(2 eta/a)/pi is within 1/3 percent of the share", abs(lead/10**6/(arb(low.numerator)/low.denominator) - 1) < .0034)

# two readings with the lag delta, tan(delta/2)/sqrt(26) = 1/10
num, den = fmpz_poly([1, 10]), fmpz_poly([10, -26])
weights = [num**j*den**(4 - j) for j in range(5)]
SHIFTED = [sum((int(p[j])*w for j, w in enumerate(weights)), fmpz_poly([0])) for p in CURVES]
H2 = (10**2 + 26)**2
worst = arb(9)
for i, j in combinations(range(168), 2):
    p, q = (CURVES[i] - CURVES[j])*H2, SHIFTED[i] - SHIFTED[j]
    norm = N*H2
    here = arb(max(abs(int(p[4])), abs(int(q[4]))))/(norm*26**2)
    f, g = arb_poly(p), arb_poly(q)
    for poly in (p - q, p + q, p.derivative()*DEN - 2*p*DEN.derivative(), q.derivative()*DEN - 2*q*DEN.derivative()):
        for x in real_roots(poly):
            here = here.min(abs(f(x)).max(abs(g(x)))/(norm*(1 + 26*x*x)**2))
    worst = worst.min(here)
check("two readings with tan(delta/2)/sqrt(26) = 1/10: least gap %s" % worst.str(16, radius=False),
      abs(worst - arb("4.260709053591626e-5")) < arb("1e-19"))
# half a turn: u -> -1/(26 u)
half = Counter()
for p, q in combinations(CURVES, 2):
    d = p - q
    e = fmpz_poly([int(d[4 - k])*(-1)**k*26**k for k in range(5)])
    common = len(real_roots(d.gcd(e))) + (d[4] == 0 and e[4] == 0)
    if common:
        half[common] += 1
check("half a turn: 76 pairs, each at two starting angles", half == {2: 76})

# --- section 4: three readings with unknown start ----------------------------------------------------------------------
# harmonics with respect to the axis (5, 0, 1), written over 2*26^2*N; a pair (x, y) stands for x + y sqrt(-26)
A, B, C = (25, 0, 5), (1, 0, -5), (0, 1, 0)


def times(z, w):
    return z[0]*w[0] - 26*z[1]*w[1], z[0]*w[1] + z[1]*w[0]


def bar(z):
    return z[0], -z[1]


classes, means = Counter(), Counter()
for k, s in enumerate(FORMS):
    h = 2*at(s, A) + at(s, B) + 26*at(s, C)
    z1 = (2*polar(s, A, B), -2*polar(s, A, C))
    z2 = (at(s, B) - 26*at(s, C), -polar(s, B, C))
    for a, b in ((0, 1), (1, 0), (1, 5), (1, 13), (2, 7)):        # u = a/b
        w = b*b + 26*a*a
        co, si = F(b*b - 26*a*a, w), F(2*a*b, w)
        value = h + z1[0]*co - 26*z1[1]*si + z2[0]*(co*co - 26*si*si) - 52*z2[1]*co*si
        assert value*w*w == 2*26**2*sum(int(CURVES[k][j])*a**j*b**(4 - j) for j in range(5))
    classes[h, times(z1, bar(z1))[0], times(z2, bar(z2))[0], times(times(z1, z1), bar(z2))] += 1
    assert F(h, 2*26**2) == F(26*sum(s[:3]) + 49*at(s, (5, 0, 1)), 52*26)
    means[h] += 1
check("92 classes under a turn of the start, 16 of size 1 and 76 of size 2", Counter(classes.values()) == {1: 16, 2: 76})
check("the means take 92 different values", len(means) == 92)


def mean_values(y, z):
    return [F(26*sum(s[:3]) + 49*at(s, (5, y, z)), 52*26*N) for s in FORMS]


v = sorted(mean_values(F(5, 13), F(12, 13)))
check("axis (5, 5/13, 12/13): 168 different means", len(set(v)) == 168
      and min(b - a for a, b in zip(v, v[1:])) == F(56010528000, 728307101878837))

# best axis (5, 2t, 1 - t^2) for 0 <= t <= sqrt(2) - 1 < 5/12, by symmetry
W = fmpz_poly([1, 0, 1])
x, y, z = 5*W, fmpz_poly([0, 2]), fmpz_poly([1, 0, -1])
mono = (x*x, y*y, z*z, x*y, x*z, y*z)
MEAN = [26*sum(s[:3])*W*W + 49*sum((c*w for c, w in zip(s, mono)), fmpz_poly([0])) for s in FORMS]
SC = 52*26*N
as_set = set(FORMS)
check("the forms are symmetric under y -> -y, z -> -z and y <-> z",
      all((a, b, c, -d, e, -f) in as_set and (a, b, c, d, -e, -f) in as_set and (a, c, b, e, d, f) in as_set
          for a, b, c, d, e, f in FORMS))


def mean_gap(t):
    a, b = t.numerator, t.denominator
    vals = sorted((sum(int(p[j])*a**j*b**(4 - j) for j in range(5)), i) for i, p in enumerate(MEAN))
    g, i, j = min((w - v, i, j) for (v, i), (w, j) in zip(vals, vals[1:]))
    return F(g, SC*(a*a + b*b)**2), i, j


def ceiling(lo, hi, i, j):
    p = MEAN[j] - MEAN[i]
    local = [sum(int(p[m])*comb(m, k)*lo**(m - k) for m in range(k, 5))*(hi - lo)**k for k in range(5)]
    top = max(abs(local[0] + sum(min(c, 0) for c in local[1:])), abs(local[0] + sum(max(c, 0) for c in local[1:])))
    return top/(SC*(1 + lo*lo)**2)


best, queue = F(0), []


def insert(lo, hi):
    global best
    g, i, j = mean_gap((lo + hi)/2)
    best = max(best, g)
    top = ceiling(lo, hi, i, j)
    if top >= best:
        heappush(queue, (-top, lo, hi))


insert(F(0), F(5, 12))
while -queue[0][0] > best + F(1, 10**12):
    _, lo, hi = heappop(queue)
    insert(lo, (lo + hi)/2)
    insert((lo + hi)/2, hi)
live = [(a, b) for top, a, b in queue if -top >= best]
check("one interval of the axis angle remains", len(live) == 1)
a, b = live[0]
(_, i, j), (_, k, l) = mean_gap(a), mean_gap(b)
p, q = MEAN[j] - MEAN[i], MEAN[l] - MEAN[k]


def ball(x):
    return arb(x.numerator)/x.denominator


box = ball(a).union(ball(b))
slope = [arb_poly(f.derivative()*W - 2*f*W.derivative())(box) for f in (p, q)]
root = [x for x in real_roots(p - q) if x > ball(a) and x < ball(b)]
check("the two decisive gaps increase and decrease and cross once", slope[0] > 0 and slope[1] < 0 and len(root) == 1)
t = root[0]
value = arb_poly(p)(t)/(SC*(1 + t*t)**2)
vals = sorted(((arb_poly(m)(t), n) for n, m in enumerate(MEAN)), key=lambda c: c[0].mid())
quartic = fmpz_poly([-524860682422, 1778712244031, 688657686267, 1692749975209, 1425776099253])
tied = 0
for (_, m), (_, n) in zip(vals, vals[1:]):
    d = MEAN[n] - MEAN[m] - p
    if not d % quartic:
        tied += 1
    else:
        assert arb_poly(d)(t) > 0
check("t is a zero of the stated quartic, all other gaps are larger", abs(arb_poly(quartic)(t)) < 1e-20 and tied == 2)
check("best least gap 0.00016411631539567981", abs(value - arb("0.00016411631539567981045")) < arb("1e-22"))
finish()
