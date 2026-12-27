"""Exact checks for route-address-bits.md.  Standard library only.  Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/route-address-bits.py
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations

from notes_common import SIGNS, UNITS, check, conj, finish, qmul, rotation, QI

PRIMES = (2, 3, 5, 7, 11, 13)
# Frequencies of the addresses 0..63 among the first 2048 zeta zeros, certified by route-address-zero-window.py.
WINDOW = (6, 7, 10, 21, 12, 20, 20, 33, 12, 22, 19, 33, 17, 29, 38, 32, 8, 25, 20, 29, 21, 33, 33, 42, 25, 26, 38, 38,
          40, 39, 43, 53, 14, 19, 19, 25, 30, 26, 34, 43, 22, 31, 43, 36, 36, 37, 41, 55, 19, 33, 36, 41, 35, 39, 37,
          52, 43, 42, 43, 56, 46, 59, 56, 56)
A, B = 0x679BE64F1FB9F8F0, 0x479BE64F1FB9F9F0


def trigram(n):
    return tuple(1 - 2*(n >> j & 1) for j in range(3))


def report(n, q):
    m = rotation(qmul(qmul(UNITS[trigram(n & 7)], q), conj(UNITS[trigram(n >> 3)])))
    return tuple(int(m[r][c]) for c in (0, 1) for r in range(3))


Q = (0, 1, 0, -1)
QS = qmul(Q, tuple(-x for x in QI))
check("Q(-i) is proportional to 1 + j", QS == (1, 0, 1, 0))
O = [report(n, Q) for n in range(64)]
I = [report(n, QS) for n in range(64)]
ZERO = [(a, b) for a in range(64) for b in range(64) if O[a] == I[b]]
check("the same 12 reports on both routes", len(set(O)) == 12 and set(O) == set(I))
check("384 pairs with equal reports", len(ZERO) == 384)

link = {n: set() for n in range(64)}
for a, b in ZERO:
    link[a].add(b)
    link[b].add(a)
side, comps = {}, []
bip = True
for n in range(64):
    if n in side:
        continue
    side[n], todo, comp = 0, [n], []
    while todo:
        u = todo.pop()
        comp.append(u)
        for v in link[u]:
            if v not in side:
                side[v] = 1 - side[u]
                todo.append(v)
            bip = bip and side[v] != side[u]
    comps.append(comp)
check("components of sizes 8, 8, 8, 8, 32, all bipartite", bip and sorted(map(len, comps)) == [8, 8, 8, 8, 32])
co, ci = Counter(O), Counter(I)
ok = True
for comp in comps:
    reps = {O[n] for n in comp} | {I[n] for n in comp}
    ok = ok and all(co[r] == ci[r] == len(comp)//len(reps) for r in reps) and len(reps) == (4 if len(comp) == 32 else 2)
check("each report occurs 4 or 8 times per route", ok)


def anf(values):
    c = list(values)
    for j in range(6):
        for m in range(64):
            if m >> j & 1:
                c[m] ^= c[m ^ (1 << j)]
    return {m for m in range(64) if c[m]}


perfect = []
for mask in range(32):
    flip = {n: mask >> k & 1 for k, comp in enumerate(comps) for n in comp}
    perfect.append([side[n] ^ flip[n] for n in range(64)])
forms = [anf(f) - {0} for f in perfect]
check("32 separating functions, least degree 3, least number of monomials 15",
      min(max(m.bit_count() for m in f) for f in forms) == 3 and min(map(len, forms)) == 15)

MON = [m for m in range(1, 64) if m.bit_count() <= 2]
val = [sum((n & m == m) << j for j, m in enumerate(MON)) for n in range(64)]
ROWS = sorted({val[a] ^ val[b] for a, b in ZERO})


def par(x):
    return x.bit_count() & 1


def solutions(rows, limit):
    """All h with h.v = 1 for the given rows and at most `limit` monomials."""
    ech = {}
    for v in rows:
        r = 1
        while v:
            k = v.bit_length() - 1
            if k not in ech:
                ech[k] = (v, r)
                break
            v, r = v ^ ech[k][0], r ^ ech[k][1]
        if not v and r:
            return
    free = [j for j in range(len(MON)) if j not in ech]
    for mask in range(1 << len(free)):
        h = sum((mask >> i & 1) << j for i, j in enumerate(free))
        if h.bit_count() > limit:
            continue
        for k in sorted(ech):
            v, r = ech[k]
            if par(h & v & ~(1 << k)) ^ r:
                h |= 1 << k
        if h.bit_count() <= limit:
            yield h


found = Counter()
tried = 0
for size in range(5):
    for terms in combinations(range(len(MON)), size):
        w = sum(1 << j for j in terms)
        tried += 1
        for h in solutions([v for v in ROWS if not par(w & v)], 8 - size):
            assert all(par(w & v) or par(h & v) for v in ROWS)
            found[size + h.bit_count()] += 1
check("two quadratic bits: %d supports tried, least total %d" % (tried, min(found)), min(found) == 8)


def bit(n, *monomials):
    return sum(all(n >> PRIMES.index(p) & 1 for p in m) for m in monomials) & 1


def two(n):
    return bit(n, (2,), (2, 5), (3, 5)), bit(n, (2,), (3,), (7, 11), (13,), (7, 13))


check("the two named bits separate all 384 pairs", all(two(a) != two(b) for a, b in ZERO))


def d2(x, y):
    return sum((a - b)**2 for a, b in zip(x, y))


check("least squared distance with equal bits is 4", min(d2(O[a], I[b]) for a in range(64) for b in range(64) if two(a) == two(b)) == 4)
n7 = sum(1 << j for j, p in enumerate(PRIMES) if p != 7)
check("address N = 7 attains it", d2(O[n7], I[n7]) == 4)

# Section 2.


def lab(table, n):
    return table >> n & 1


def laws(weights, table=None):
    o, i = Counter(), Counter()
    for n, w in enumerate(weights):
        t = 0 if table is None else lab(table, n)
        o[O[n], t] += w
        i[I[n], t] += w
    return o, i


def error(weights, table):
    o, i = laws(weights, table)
    return F(sum(min(o[k], i[k]) for k in set(o) | set(i)), 1)/(2*sum(weights))


UNIF = (1,)*64
near = [min(sum(lab(t, n) != f[n] for n in range(64)) for f in perfect) for t in (A, B)]
same = [sum(lab(t, a) == lab(t, b) for a, b in ZERO) for t in (A, B)]
check("tables A and B: distance 9, 120 equal pairs", near == [9, 9] and same == [120, 120])
check("least errors 16/128 and 18/128", [error(UNIF, t) for t in (A, B)] == [F(16, 128), F(18, 128)])
# The proposition, over every distribution of flips that matters: extreme and pseudo-random sets.
state, ok, cases = 12345, True, 0
for h in range(9):
    for trial in range(400):
        f = perfect[trial % 32]
        t = sum(f[n] << n for n in range(64))
        pool = list(range(64)) if trial % 2 else sorted(comps, key=len)[-1 - trial//2 % 5]
        chosen = set()
        while len(chosen) < min(h, len(pool)):
            state = (state*1103515245 + 12345) % 2**31
            chosen.add(pool[(state >> 8) % len(pool)])
        for n in chosen:
            t ^= 1 << n
        dist = min(sum(lab(t, n) != g[n] for n in range(64)) for g in perfect)
        ok = ok and error(UNIF, t) == F(dist, 64)
        cases += 1
check("least error h/64 for %d tables with h <= 8" % cases, ok)
check("window has 2048 zeros", sum(WINDOW) == 2048 and len(WINDOW) == 64)
check("zero window: least errors 536/4096 and 452/4096",
      [error(WINDOW, t) for t in (A, B)] == [F(536, 4096), F(452, 4096)])


def mixed(t):
    return [(1 - t)*32 + t*w for w in WINDOW]


# Exact piecewise form: compare on all breakpoints and one point between each two of them.
breaks = {F(0), F(1), F(16, 39)}
for table in (A, B):
    (o0, i0), (o1, i1) = laws([32]*64, table), laws(WINDOW, table)
    for k in set(o0) | set(i0) | set(o1) | set(i1):
        x, y = o0[k] - i0[k], o1[k] - i1[k]
        if x*y < 0:
            breaks.add(F(x, x - y))
bs = sorted(breaks | {F(4, 5)})
pts = bs + [(x + y)/2 for x, y in zip(bs, bs[1:])]
check("mixture formula at %d points, breakpoints %s" % (len(pts), [str(b) for b in bs]),
      all(4096*(error(mixed(t), B) - error(mixed(t), A)) == 64 - 156*t + max(F(0), 40*t - 32) for t in pts))
check("tie at 16/39", error(mixed(F(16, 39)), A) == error(mixed(F(16, 39)), B))

# Section 3.
cube = []
for p in permutations(range(3)):
    for s in SIGNS:
        sgn = 1 if p in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
        if sgn*s[0]*s[1]*s[2] == 1:
            cube.append((p, s))
check("24 rotations of the cube", len(cube) == 24)


def turned(g, r):
    p, s = g
    return tuple(s[k]*v[p[k]] for v in (r[:3], r[3:]) for k in range(3))


def least(weights, table):
    o, i = laws(weights, table)
    out = []
    for g in cube:
        m = Counter()
        for (r, t), w in i.items():
            m[turned(g, r), t] += w
        out.append(F(sum(abs(o[k] - m[k]) for k in set(o) | set(m)), 2*sum(weights)))
    return min(out)


check("uniform addresses: 0 for the axes, 7/32 with label A, 7/32 with label B",
      [least(UNIF, t) for t in (None, A, B)] == [0, F(7, 32), F(7, 32)])
check("first zero window, axes alone: 3/256", least(WINDOW, None) == F(3, 256))
finish()
