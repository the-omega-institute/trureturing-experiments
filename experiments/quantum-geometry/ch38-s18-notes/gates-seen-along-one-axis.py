"""Checks for gates-seen-along-one-axis.md.  Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/gates-seen-along-one-axis.py
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, sqrt

from notes_common import (Q8, QI, SIGNS, T24, UNITS, check, close, conj, dot, finish, mm, qmul, rotation, transpose)

# Section 1.
c, s = F(3, 5), F(4, 5)
C = ((1, 0, 0), (0, c, -s), (0, s, c))
R = {t: rotation(UNITS[t]) for t in SIGNS}
E1 = (1, 0, 0)


def ap(m, v):
    return tuple(dot(r, v) for r in m)


overlap = Counter()
formula = True
for l in SIGNS:
    for r in SIGNS:
        v1 = ap(R[l], ap(C, ap(transpose(R[r]), E1)))
        v2 = ap(mm(R[l], R[l]), ap(C, ap(R[r], E1)))
        d = dot(v1, v2)
        overlap[d] += 1
        same = l[0]*l[1]*l[2] == r[0]*r[1]*r[2]
        formula = formula and d == l[0]*r[0]*(c*c if same else s*s)
check("overlaps c^2, -c^2, s^2, -s^2, 16 gates each", overlap == {x: 16 for x in (c*c, -c*c, s*s, -s*s)})
check("sign rule for the overlap", formula)

LIMIT = 6000
best = {}
for D in range(1, LIMIT + 1):
    for x in range(int(D*0.55), int(D*0.7072) + 1):
        y2 = D*D - x*x
        y = isqrt(y2)
        if y*y == y2 and x:
            best[D] = max(best.get(D, F(0)), F(min(x, y), D))
pairs = [(1, 1)]
while pairs[-1][1] <= LIMIT:
    m, n = pairs[-1]
    pairs.append((3*m + 4*n, 2*m + 3*n))
check("Pell pairs %s" % pairs[1:4], pairs[1:4] == [(7, 5), (41, 29), (239, 169)] and all(m*m - 2*n*n == -1 for m, n in pairs))
run, ok = F(0), True
for D in range(1, LIMIT + 1):
    run = max(run, best.get(D, F(0)))
    m, n = max((p for p in pairs if p[1] <= D), key=lambda p: p[1])
    ok = ok and run == (F(m - 1, 2*n) if n >= 5 else 0)
check("Proposition 2 for every budget up to %d" % LIMIT, ok)
check("budget 5: 5 sqrt2/3, budget 29: 29 sqrt2/20", F(1)/F(3, 5) == F(5, 3) and F(1)/F(20, 29) == F(29, 20))
check("rays 2+i and 7+3i", (F(4 - 1, 5), F(4, 5)) == (F(3, 5), F(4, 5)) and (F(49 - 9, 58), F(42, 58)) == (F(20, 29), F(21, 29)))

# Section 2: complete search over adaptive strategies.
T = sorted({rotation(q) for q in T24})
V = {rotation(q) for q in Q8}
AX = [tuple(e*int(a == b) for b in range(3)) for a in range(3) for e in (1, -1)]


def functions(lefts, axes):
    out = set()
    for r in lefts:
        for x in axes:
            out.add(tuple(AX.index(ap(mm(r, q), x)) for q in T))
    return sorted(out)


one = functions([m for m in T if m not in V], [a for a in AX if a[0] == 0])
two = functions(T, AX)
check("32 and 72 functions", len(one) == 32 and len(two) == 72)


def solve(fns):
    @lru_cache(maxsize=None)
    def can(todo, k):
        if len(todo) == 1:
            return True
        if k == 0 or len(todo) > 6**k:
            return False
        for q in range(12):
            parts = defaultdict(list)
            for f in todo:
                parts[fns[f][q]].append(f)
            if len(parts) > 1 and all(can(tuple(p), k - 1) for p in parts.values()):
                return True
        return False
    k = 0
    while not can(tuple(range(len(fns))), k):
        k += 1
    return k


check("one beat: least worst-case number of readings is 4", solve(one) == 4)
check("two beats: least worst-case number of readings is 5", solve(two) == 5)
for name, fns in (("one beat", one), ("two beats", two)):
    check("two functions with orthogonal axes for every input, " + name,
          any(all(dot(AX[a], AX[b]) == 0 for a, b in zip(fns[0], g)) for g in fns))

# Section 3.


def Fr(q):
    return q[0]*q[0] + q[1]*q[1] - q[2]*q[2] - q[3]*q[3]


def gate(a, b, q):
    return qmul(qmul(UNITS[a], q), conj(UNITS[b]))


vs = {t: qmul(qmul(conj(UNITS[t]), QI), UNITS[t]) for t in SIGNS}
check("v_s takes +-j, +-k twice each", sorted(Counter(vs.values()).values()) == [2, 2, 2, 2] and all(x[0] == x[1] == 0 for x in vs.values()))
probes = [(1, 2, 3, 4), (2, -1, 5, 3), (1, 1, 0, 2)]
check("F(H_ab q) = <v_a, q v_b conj(q)>",
      all(Fr(gate(a, b, q)) == dot(vs[a], qmul(qmul(q, vs[b]), conj(q))) for a in SIGNS for b in SIGNS for q in probes))
count = Counter()
seen = Counter()
rng = range(-8, 9)
for w in rng:
    for x in rng:
        for y in rng:
            z2 = w*w + x*x - y*y
            if z2 < 0 or isqrt(z2)**2 != z2 or not (w or x):
                continue
            z = isqrt(z2)
            # cos and sin of sigma + tau and sigma - tau, up to the common factor
            plus = (w*y - x*z == 0) + (x*y + w*z == 0)
            minus = (w*y + x*z == 0) + (x*y - w*z == 0)
            n = 0
            for e in ((0, 0, 1, 0), (0, 0, 0, 1)):
                for f in ((0, 0, 1, 0), (0, 0, 0, 1)):
                    n += 16*(dot(e, qmul(qmul((w, x, y, z), f), conj((w, x, y, z)))) == 0)
            count[(plus + minus, n)] += 1
check("compatible gates by class: %s" % dict(count), set(count) == {(0, 0), (1, 32), (2, 48)})

# Section 4: a rational input with p = 7/... as in the divide, exact patterns.
q = (F(-1, 10), F(7, 10), F(-7, 26), F(17, 26))
check("rational unit input on the divide", dot(q, q) == 1 and Fr(q) == 0)
pat = Counter()
first = Counter()
for a in SIGNS:
    for b in SIGNS:
        g1 = gate(a, b, q)
        g2 = gate(a, b, g1)
        pat[(Fr(g1), Fr(g2))] += 1
        first[Fr(g1)] += 1
        assert gate(a, b, g2) == q
check("H_ab^3 = 1; 16 patterns with 4 gates, 8 values with 8 gates", sorted(pat.values()) == [4]*16 and sorted(first.values()) == [8]*8)


def gaps(p, r):
    d = 1/sqrt((1 + p*p)*(1 + r*r))
    ab = [(p*r, 1), (1, p*r), (p, r), (r, p)]
    pts = [(e*x, f*y) for x, y in ab for e in (1, -1) for f in (1, -1)]
    two_ = min(max(abs(x[0] - y[0]), abs(x[1] - y[1])) for i, x in enumerate(pts) for y in pts[:i])
    vals = [e*x for x in (1, r, p, p*r) for e in (1, -1)]
    one_ = min(abs(x - y) for i, x in enumerate(vals) for y in vals[:i])
    return d*two_, d*one_, d


err = 0
top2 = top1 = 0
for i in range(0, 120):
    for j in range(0, 120):
        r = 1 + i/40
        p = r + j/20
        g2, g1, d = gaps(p, r)
        err = max(err, abs(g2 - d*min(2, p - r, p*(r - 1))), abs(g1 - d*min(2, r - 1, p - r)))
        top2, top1 = max(top2, g2), max(top1, g1)
check("gap formulas on 14400 pairs (p, r)", err < 1e-12)
r = (sqrt(17) - 1)/2
b2 = sqrt(2/(57 + 9*sqrt(17)))
close("two readings: half gap at the optimum", gaps(r + 2, r)[0]/2, b2, 1e-13)
close("numerical value", b2, 0.14578131, 5e-9)
close("one reading: half gap at p = 3, r = 2", gaps(3, 2)[1]/2, 1/(10*sqrt(2)), 1e-13)
check("no grid point is better", top2 <= 2*b2 + 1e-13 and top1 <= 2/(10*sqrt(2)) + 1e-13)
close("quotient of the bounds", b2*10*sqrt(2), 2.062, 5e-4)
close("same input p = 3, r = 2: equal gaps", gaps(3, 2)[0], gaps(3, 2)[1], 1e-13)
finish()
