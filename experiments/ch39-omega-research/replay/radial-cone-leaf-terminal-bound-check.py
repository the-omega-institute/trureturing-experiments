#!/usr/bin/env python3
"""Proposition 5' of radial-cone-four-switch-family.md (terminals that are leaves), tested exactly.

Class: every edge between hidden vertices is of same-ray type; each terminal t has a single cone arm, to a hidden vertex h_t.
Expanding the same-ray edges, the law of (h_A,h_B,h_C) is a mixture over the five partitions of {A,B,C}; let theta be the
weight of "all three connected" and c_ts that of "only t and s connected".  With arm eigenvalues lambda_t, mu_t
    Lambda_ts = (theta + c_ts) lambda_t lambda_s,   M_ts = (theta + c_ts) mu_t mu_s,
    q = 1/24 + sum_pairs (2 M_ts - 3 Lambda_ts)/24 + theta (1296 lll - 432 (llm + lml + mll) + 144 mmm)/1728.
Exact tables force mu_t = r lambda_t with the same r = -1/2 or 1/2, and the cone gives lambda_t <= 1/4 or 1/2, so
    q = 7/240 + theta lambda_A lambda_B lambda_C * (1926 or 666)/1728 <= 129/3200, strictly for every finite graph.
Part 1 checks the identity on random graphs by summing over the rays of all vertices (exact rationals).
Part 2 builds members with exact tables (arms in a quadratic extension, ball arithmetic) and checks q < 129/3200.
Part 3 checks that c = 0 with 0 < theta < 1 does not occur (one edge merges at most two clusters).
Part 4 recomputes the finite single-switch members of the archived switch note from the formula.
Prints RESULT: as stated / RESULT: FAILED.
"""
import itertools
import math
import random
import sys
from fractions import Fraction as Fr

import numpy as np
from flint import arb, ctx, fmpq

ctx.prec = 160
FAILS = []


def check(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILS.append(text)


rng = random.Random(1970)
R = np.arange(12)
REL = np.where(R[:, None] == R[None, :], 0, np.where(R[:, None] // 4 == R[None, :] // 4, 2, 1))
arm_of = lambda l, m: ((1 + 9 * l + 2 * m) / 12, (1 - m) / 12, (1 - 3 * l + 2 * m) / 12)


def hidden_law(n, edges, h):
    """joint law of the rays of h = (h_A,h_B,h_C) as an object array 12^3, by summing over all rays"""
    grids = np.meshgrid(*([R] * n), indexing='ij', sparse=True)
    w = np.ones((12,) * n, dtype=object)
    for u, v, x in edges:
        w = w * np.where(grids[u] == grids[v], x.numerator, x.denominator).astype(object)
    out = np.zeros((12, 12, 12), dtype=object)
    others = [v for v in range(n) if v not in h]
    distinct = sorted(set(h))
    s = w.sum(axis=tuple(others)) if others else w
    s = np.asarray(s, dtype=object).reshape((12,) * len(distinct))
    for idx in itertools.product(range(12), repeat=len(distinct)):
        pos = dict(zip(distinct, idx))
        out[pos[h[0]], pos[h[1]], pos[h[2]]] = s[idx]
    return out


def mixture(n, edges, h):
    """theta, c_AB, c_AC, c_BC and the rest, from the open sets"""
    acc = {}
    for on in itertools.product((0, 1), repeat=len(edges)):
        p = list(range(n))

        def find(a):
            while p[a] != a:
                a = p[a]
            return a
        w = Fr(1)
        for o, (u, v, x) in zip(on, edges):
            if o:
                w *= x - 1
                a, b = find(u), find(v)
                p[a] = b
        w *= Fr(12) ** len({find(v) for v in range(n)})
        a, b, c = (find(x) for x in h)
        key = (a == b, a == c, b == c)
        acc[key] = acc.get(key, 0) + w
    Z = sum(acc.values())
    g = lambda *k: acc.get(k, 0) / Z
    return g(True, True, True), g(True, False, False), g(False, True, False), g(False, False, True)


def terminals(law, arms):
    A = [np.array(a, dtype=object)[REL] for a in arms]
    t = np.tensordot(A[0], law, axes=(1, 0))
    t = np.tensordot(A[1], t, axes=(1, 1)).transpose(1, 0, 2)
    return np.tensordot(A[2], t, axes=(1, 2)).transpose(1, 2, 0)


def read(t):
    Z = t.sum()
    ax = [(2,), (1,), (0,)]
    out = []
    for a in ax:
        m = t.sum(axis=a)
        s0, s2 = m[REL == 0].sum() / Z, m[REL == 2].sum() / Z
        L = s0 - s2 / 3
        out.append((L, (4 * s2 - 1 + 3 * L) / 2))
    o = (REL[:, :, None] == 2) & (REL[:, None, :] == 2) & (REL[None, :, :] == 2)
    return out, t[np.broadcast_to(o, t.shape)].sum() / Z


def cubic(l, m):
    lll, mmm = l[0] * l[1] * l[2], m[0] * m[1] * m[2]
    return 1296 * lll - 432 * (l[0] * l[1] * m[2] + l[0] * m[1] * l[2] + m[0] * l[1] * l[2]) + 144 * mmm


print('Part 1: the identity')
ok, count, asym = True, 0, 0
for _ in range(40):
    n = rng.choice((3, 4, 4))
    h = tuple(rng.choice(range(n)) for _ in range(3)) if rng.random() < 0.25 else tuple(rng.sample(range(n), 3))
    prs = list(itertools.combinations(range(n), 2))
    edges = [(u, v, 1 + Fr(rng.randint(1, 60), rng.randint(1, 9))) for u, v in rng.sample(prs, rng.randint(2, len(prs)))]
    lm = []
    for _ in range(3):
        while True:
            l, m = Fr(rng.randint(0, 40), 40), Fr(rng.randint(-40, 40), 40)
            if abs(m) <= l and 3 * l <= 1 + 2 * m:
                break
        lm.append((l, m))
    law = hidden_law(n, edges, h)
    th, cab, cac, cbc = mixture(n, edges, h)
    tb, q = read(terminals(law, [arm_of(*x) for x in lm]))
    l, m = [x[0] for x in lm], [x[1] for x in lm]
    want = [((th + c) * l[i] * l[j], (th + c) * m[i] * m[j]) for (i, j), c in zip(((0, 1), (0, 2), (1, 2)), (cab, cac, cbc))]
    ok &= tb == want and q == Fr(1, 24) + sum(2 * M - 3 * L for L, M in tb) / 24 + th * cubic(l, m) / 1728
    count += 1
    asym += len({cab, cac, cbc}) == 3
check(ok, '%d random graphs (%d with three different pair weights): tables and q as in the formula, exactly' % (count, asym))
l = Fr(3, 7)
check(cubic([l] * 3, [-l / 2] * 3) == 1926 * l ** 3 and cubic([l] * 3, [l / 2] * 3) == 666 * l ** 3 and Fr(1, 24) + 3 * (Fr(2, 100) - Fr(3, 25)) / 24 == Fr(7, 240),
      'mu = -lambda/2 gives 1926, mu = lambda/2 gives 666; under the tables the quadratic part is 7/240')
check(Fr(7, 240) + Fr(1926, 1728) * Fr(1, 25) * Fr(1, 4) == Fr(129, 3200) and Fr(7, 240) + Fr(666, 1728) * Fr(1, 25) * Fr(1, 2) == Fr(59, 1600), 'the bounds are 129/3200 and 59/1600')
check(arm_of(Fr(1, 4), Fr(-1, 8))[2] == 0 and arm_of(Fr(1, 2), Fr(1, 4))[2] == 0, 'the cone gives lambda <= 1/4 (mu = -lambda/2) and lambda <= 1/2 (mu = lambda/2)')

print('Part 2: members with exact tables')
F = lambda q: arb(fmpq(Fr(q).numerator, Fr(q).denominator))
best, made, worst_gap = None, 0, None
okq = okt = True
tries = 0
while made < 60 and tries < 4000:
    tries += 1
    n = rng.choice((3, 4, 4))
    h = tuple(rng.sample(range(n), 3))
    prs = list(itertools.combinations(range(n), 2))
    s = rng.choice((40, 200, 2000))
    edges = [(u, v, 1 + Fr(rng.randint(1, s), rng.randint(1, 4))) for u, v in rng.sample(prs, rng.randint(2, len(prs)))]
    th, cab, cac, cbc = mixture(n, edges, h)
    pab, pac, pbc = th + cab, th + cac, th + cbc
    if not min(pab, pac, pbc):
        continue
    lam = [F(x).sqrt() / 5 for x in (pbc / (pab * pac), pac / (pab * pbc), pab / (pac * pbc))]
    if not all(bool(x < F(Fr(1, 4))) for x in lam):
        continue
    made += 1
    q = F(Fr(7, 240)) + F(th * Fr(1926, 1728)) * lam[0] * lam[1] * lam[2]
    okq &= bool(q < F(Fr(129, 3200)))
    gap = float(F(Fr(129, 3200)) - q)
    best = q if best is None or bool(q > best) else best
    # direct sum with the irrational arms, as a check of tables and q
    law = hidden_law(n, edges, h)
    K = [arm_of(x, -x / 2) for x in lam]
    red = {}
    for t in itertools.product(range(12), repeat=3):
        if t[0] == 0 and law[t]:
            red.setdefault((int(REL[t[0], t[1]]), int(REL[t[0], t[2]]), int(REL[t[1], t[2]])), [t, 0])[1] += law[t]
    Z = sum(v for _, v in red.values())
    tq = arb(0)
    for (a, b, c), v in red.values():
        x = arb(0)
        for i, j, k in itertools.product(range(12), repeat=3):
            if REL[i, j] == REL[i, k] == REL[j, k] == 2:
                x += K[0][REL[a, i]] * K[1][REL[b, j]] * K[2][REL[c, k]]
        tq += F(Fr(v) / Fr(Z)) * x
    okt &= bool(tq.overlaps(q)) and float(tq.rad()) < 1e-35
    for (i, j), pr in (((0, 1), pab), ((0, 2), pac), ((1, 2), pbc)):
        okt &= bool((F(pr) * lam[i] * lam[j]).contains(fmpq(1, 25))) and bool((F(pr) * lam[i] * lam[j] / 4).contains(fmpq(1, 100)))
check(okq and okt and made >= 30, '%d members with exact tables and cone arms: q < 129/3200 in all, largest %s' % (made, best.str(12, radius=False)))

print('Part 3: no pair weight zero')
ok, seen = True, 0
for _ in range(400):
    n = rng.choice((3, 4, 5))
    prs = list(itertools.combinations(range(n), 2))
    edges = [(u, v, Fr(rng.randint(2, 9))) for u, v in rng.sample(prs, rng.randint(2, min(7, len(prs))))]
    th, cab, cac, cbc = mixture(n, edges, (0, 1, 2))
    if 0 < th < 1:
        seen += 1
        ok &= cab + cac + cbc > 0
check(ok and seen > 100, '%d graphs with 0 < theta < 1: the pair weights never all vanish, so equality is impossible' % seen)

print('Part 4: one clique, n = 12 ... 192')


def pattern(n, Xb, Xh):
    """log of F3, F2, F1 for one clique (floating point)"""
    N = np.arange(n + 1.0)
    lf = np.array([math.lgamma(k + 1) for k in range(n + 1)]) - N * math.log(n / 12)
    A = [math.log(Xb) * N * (N - 1) / 2 + m * math.log(Xh) * N - lf for m in range(4)]

    def conv(a, b):
        out = np.empty(n + 1)
        for k in range(n + 1):
            t = a[:k + 1] + b[k::-1]
            m = t.max()
            out[k] = m + math.log(np.exp(t - m).sum())
        return out
    p2 = conv(A[0], A[0])
    p4 = conv(p2, p2)
    p8 = conv(p4, p4)
    p9 = conv(p8, A[0])
    p10 = conv(p9, A[0])
    p11 = conv(p10, A[0])
    top = lambda a, b: (lambda t: t.max() + math.log(np.exp(t - t.max()).sum()))(a + b[::-1])
    f = top(A[3], p11), top(conv(A[2], A[1]), p10), top(conv(conv(A[1], A[1]), A[1]), p9)
    return math.exp(f[0] - f[2]), math.exp(f[1] - f[2])


rows = []
for n in (12, 24, 48, 96, 192):
    bestn = None
    for c in np.arange(4.0, 14.1, 0.5):
        lo, hi = 0.0, 20.0
        for _ in range(45):                                     # total pair weight theta + c = 16/25
            m = (lo + hi) / 2
            f3, f2 = pattern(n, math.exp(m / n), math.exp(c / n))
            Z = 12 * f3 + 396 * f2 + 1320                         # 12 all equal, 3*12*11 two equal, 12*11*10 distinct
            pair = 12 * (f2 - 1) * 12 / Z                         # weight of "only t,s connected"
            th = 12 * (f3 - 3 * f2 + 2) / Z
            if th + pair < 0.64:
                lo = m
            else:
                hi = m
        q = 7 / 240 + 1926 / 1728 * th / (125 * (th + pair) ** 1.5)
        if bestn is None or q > bestn[0]:
            bestn = (q, c, m, th, pair)
    rows.append((n, 129 / 3200 - bestn[0]))
print('       129/3200 minus best reading on a grid of arm strengths: ' + ', '.join('n=%d %.1e' % r for r in rows))
quoted = {12: 1.0e-3, 24: 6.8e-4, 48: 3.3e-4, 96: 1.3e-4, 192: 6.4e-5}
check(all(g > 0 for _, g in rows) and all(abs(g / quoted[n] - 1) < 0.12 for n, g in rows), 'positive, and within 12 per cent of the optimised gaps quoted in the archived switch note (floating point)')
print('RESULT: ' + ('FAILED' if FAILS else 'as stated'))
sys.exit(1 if FAILS else 0)
