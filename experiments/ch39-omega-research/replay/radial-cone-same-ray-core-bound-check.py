#!/usr/bin/env python3
"""Exact checks for the bound q <= 407/10000 on graphs whose edges away from the (near) terminals all have y = z.

Usage: python3 radial-cone-same-ray-core-bound-check.py [--quick] [--break=cost|coupling|multiplier]
Needs numpy (integer arithmetic only). Every check prints one line; the last line is
"RESULT: as stated" or "RESULT: FAILED" (exit status 1). --break=... changes one ingredient and must fail.
"""
import itertools
import random
import sys
from fractions import Fraction as Fr

import numpy as np

QUICK = '--quick' in sys.argv
BREAK = next((a.split('=', 1)[1] for a in sys.argv if a.startswith('--break=')), None)
if BREAK not in (None, 'cost', 'coupling', 'multiplier'):
    sys.exit('unknown --break value')
FAILED = 0


def check(ok, text):
    global FAILED
    ok = bool(ok)
    FAILED += not ok
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)


# ---------------------------------------------------------------- rays and classes
RAY = [(c, l) for c in range(3) for l in range(4)]
REL = [[0 if a == b else 1 if RAY[a][0] != RAY[b][0] else 2 for b in range(12)] for a in range(12)]
I, J, K = (1, 0, 0), (1, 1, 1), (2, 1, 0)
LAM = (Fr(1), Fr(0), Fr(-1, 3))
MU = (Fr(1), Fr(-1, 2), Fr(1))
PAIRS = ((0, 1), (0, 2), (1, 2))
CLASS = {}
for b in range(12):
    for c in range(12):
        CLASS.setdefault((REL[0][b], REL[0][c], REL[b][c]), []).append((b, c))
A17 = Fr(17, 200) if BREAK != 'cost' else Fr(16, 200)


def cval(r):
    """class value of the cost functional 1/24 - 17/200 mean(Lambda) + 73/300 mean(M) - 1{all three in one coset, distinct}"""
    return Fr(1, 24) - A17 * sum(LAM[x] for x in r) / 3 + Fr(73, 300) * sum(MU[x] for x in r) / 3 - (r == (2, 2, 2))


COST = {r: cval(r) for r in CLASS}
print('A. The functional and the elementary phases')
check(Fr(1, 24) - Fr(17, 200) * Fr(1, 25) + Fr(73, 300) * Fr(1, 100) == Fr(407, 10000), 'under the tables the functional equals 407/10000 - q')
WANT = {(0, 0, 0): Fr(1, 5), (0, 1, 1): Fr(1, 75), (1, 1, 1): Fr(-2, 25), (0, 2, 2): Fr(62, 225), (2, 2, 2): Fr(-103, 150), (1, 1, 2): Fr(23, 450)}
check({tuple(sorted(r)) for r in CLASS} == set(WANT) and all(COST[r] == WANT[tuple(sorted(r))] for r in CLASS), 'class values 1/5, 1/75, -2/25, 62/225, -103/150, 23/450')


def f3(b, c):
    return sum(K[REL[x][0]] * K[REL[x][b]] * K[REL[x][c]] for x in range(12))


F3 = {r: f3(*v[0]) for r, v in CLASS.items()}
check(all(f3(*p) == F3[r] for r, v in CLASS.items() for p in v) and sorted(set(F3.values())) == [6, 8, 10, 16], 'a hidden vertex joined to all three gives 16, 10, 8, 6')
ARM = {'I': (Fr(1), Fr(0), Fr(0)), 'J': (Fr(1, 12),) * 3, 'K': (Fr(1, 5), Fr(1, 10), Fr(0))}


def arm_class(values, pat):
    """push a class function of the leaves back to the near terminals through the normalised arms pat"""
    tab = [[values[(REL[0][b], REL[0][c], REL[b][c])] for c in range(12)] for b in range(12)]
    full = [[[values[(REL[a][b], REL[a][c], REL[b][c])] for c in range(12)] for b in range(12)] for a in range(12)] if pat[0] != 'I' else None
    out = {}
    for r, v in CLASS.items():
        b0, c0 = v[0]
        tot = Fr(0)
        for a in range(12):
            wa = ARM[pat[0]][REL[0][a]]
            if not wa:
                continue
            for b in range(12):
                wb = ARM[pat[1]][REL[b0][b]]
                if not wb:
                    continue
                for c in range(12):
                    wc = ARM[pat[2]][REL[c0][c]]
                    if wc:
                        tot += wa * wb * wc * (tab[b][c] if full is None else full[a][b][c])
        out[r] = tot
    return out


PATS = [''.join(p) for p in itertools.product('IJK', repeat=3)]
ARMED = {p: arm_class(COST, p) for p in PATS}


def expo(values, d):
    """coefficients of 16^n, 10^n, 8^n, 6^n in the sum over (r_B, r_C) of K-links d times F3^n times values"""
    co = {16: Fr(0), 10: Fr(0), 8: Fr(0), 6: Fr(0)}
    for r, v in CLASS.items():
        w = 1
        for i in range(3):
            if d[i]:
                w *= K[r[i]]
        co[F3[r]] += len(v) * w * values[r]
    return co


def nonneg_from(co, n0):
    """value >= 0 for every n >= n0, by Abel summation: all partial sums (largest base first) are >= 0 at n0"""
    s = Fr(0)
    for b in (16, 10, 8, 6):
        s += co[b] * b ** n0
        if s < 0:
            return False
    return True


def nonneg_all(co, start=0):
    n = start
    while n < 12:
        if nonneg_from(co, n):
            return True
        if sum(co[b] * b ** n for b in co) < 0:
            return False
        n += 1
    return False


DS = list(itertools.product((0, 1), repeat=3))
bad = [(p, d) for p in PATS for d in DS if not nonneg_all(expo(ARMED[p], d), 0)]
check(bad == [('III', (1, 1, 1))], 'elementary phases (links d, n hidden vertices, 27 arm patterns): cost >= 0 for every n, only exception: triangle, identity arms')
tri = expo(ARMED['III'], (1, 1, 1))
check(nonneg_all(tri, 1) and 12 * sum(tri.values()) == Fr(-96, 25), 'that exception occurs only at n = 0, value -96/25')
single = expo(COST, (1, 0, 0))
check(12 * sum(single.values()) == Fr(712, 25), 'one single link: cost 712/25')
one = min(12 * sum(expo(ARMED[p], (1, 1, 1)).values()) for p in PATS if p.count('I') == 2)
check(one == Fr(3488, 125) and Fr(96, 25) / one == Fr(15, 109), 'triangle with one arm not the identity: at least 3488/125; threshold 15/109')


def merged(values, h):
    """r_A = r_B, h(r_A, r_C): sum over all rays"""
    return 12 * sum(h[REL[0][c]] * values[(0, REL[0][c], REL[0][c])] for c in range(12))


mass = lambda h: 12 * (h[0] + 8 * h[1] + 3 * h[2])
check(all(merged(ARMED[p], h) >= 0 for p in PATS for h in (I, J, K)), 'two terminals merged: cost >= 0 for all arms (extreme rays of the cone)')
check(min(merged(COST, h) / mass(h) for h in (I, J, K)) == Fr(19, 375), 'two terminals merged, identity arms: at least 19/375 per unit mass')
allthree = COST[(0, 0, 0)]
check(allthree == Fr(1, 5) and all(ARMED[p][(0, 0, 0)] >= 0 for p in PATS), 'three terminals merged: cost >= 0')


def kpow(m):
    """cost of the product of the (2,1,0) kernels on the three pairs raised to the powers m, all m >= 1"""
    return 12 * sum(Fr(2) ** sum(m[i] for i in range(3) if r[i] == 0) * len(v) * COST[r] for r, v in CLASS.items() if 2 not in r)


check(kpow((1, 1, 1)) == Fr(-96, 25) and kpow((2, 1, 1)) == Fr(448, 25) and all(kpow(m) > 0 for m in itertools.product(range(1, 6), repeat=3) if sum(m) > 3),
      'a doubled link removes the negative sign: 448/25 for multiplicities (2,1,1)')
x = 12 * sum(1 * K[0] * K[REL[0][c]] ** 2 * COST[(0, REL[0][c], REL[0][c])] for c in range(12))
check(x == Fr(544, 25) and 8 * Fr(-96, 25) + 4 * x > 0, 'an idle two-sided cluster (8J + ... + 4I) over the triangle: 8(-96/25) + 4(544/25) > 0')

# ---------------------------------------------------------------- cluster factors
print('B. Edges and clusters')
rng = random.Random(7)
ok = True
for _ in range(200):
    z = Fr(rng.randint(1, 9), rng.randint(1, 9))
    y = z + Fr(rng.randint(0, 9), rng.randint(1, 9))
    xx = 2 * y - z + Fr(rng.randint(0, 9), rng.randint(1, 9))
    beta, alpha = y / z - 1, xx / (2 * y - z) - 1
    ok &= alpha >= 0 and beta >= 0 and tuple(z * (1 + alpha * i) * (1 + beta * k) for i, k in zip(I, K)) == (xx, y, z)
    ok &= all(sum(K[REL[0][g]] * (1 + 10 * beta * (g == v)) for g in range(12)) == 10 * (1 + beta * K[REL[0][v]]) for v in range(12))
check(ok, 'a cone edge with z > 0 equals a same-ray edge in parallel with (2,1,0) followed by a same-ray edge')
ok = True
for a in range(1, 8):
    for b in range(1, 8):
        F = tuple(sum(K[REL[s][0]] ** a * K[REL[s][v]] ** b for s in range(12)) for v in (0, 4, 1))
        j, k, i = 8, 2 ** a + 2 ** b - 4, (2 ** a - 2) * (2 ** b - 2) + 4
        ok &= F == tuple(j * J[r] + k * K[r] + i * I[r] for r in range(3)) and i >= 4 and 2 * k <= 2 ** (a + b) + 8
check(ok and REL[0][4] == 1 and REL[0][1] == 2, 'hidden cluster with a, b links: 8J + (2^a+2^b-4)K + ((2^a-2)(2^b-2)+4)I, and 2k <= value on equal rays')
ok = True
for a, b, c in itertools.product(range(1, 5), repeat=3):
    al, be, ga = 2 ** a - 2, 2 ** b - 2, 2 ** c - 2
    for r, v in CLASS.items():
        rb, rc = v[0]
        lhs = sum(K[REL[s][0]] ** a * K[REL[s][rb]] ** b * K[REL[s][rc]] ** c for s in range(12))
        e = lambda M, i: M[r[i]]
        rhs = F3[r] + al * e(K, 0) * e(K, 1) + be * e(K, 0) * e(K, 2) + ga * e(K, 1) * e(K, 2) \
            + al * be * e(I, 0) * e(K, 1) + al * ga * e(I, 1) * e(K, 0) + be * ga * e(I, 2) * e(K, 0) + al * be * ga * e(I, 0) * e(I, 1)
        ok &= lhs == rhs
    ok &= 4 * max(al, be, ga) <= 2 ** (a + b + c) + 8
check(ok, 'hidden cluster with a, b, c links: the eight-term expansion, and 4 alpha <= value on equal rays')

# ---------------------------------------------------------------- constants
print('C. Constants')
RATIO = Fr(96, 25) * Fr(1, 4) / Fr(712, 25)
check(RATIO == Fr(3, 89) and RATIO * (Fr(92, 3) - 1) == 1, 'the triangle terms are covered once P_psi(D) >= 3/92')
L0, L1, L2, DEL = Fr(21, 10), Fr(6, 5), Fr(40), Fr(1, 50)
if BREAK == 'multiplier':
    L1 = Fr(1)
G = {r: L0 * (sum(LAM[t] for t in r) / 3 - Fr(1, 25)) + L1 * (sum(MU[t] for t in r) / 3 - Fr(1, 100)) + L2 * COST[r] - (r == (0, 0, 0)) - DEL for r in CLASS}
gU = -sum(len(v) * G[r] for r, v in CLASS.items()) / 144
check(gU == L0 / 25 + L1 / 100 + Fr(1, 144) + DEL, 'value of the auxiliary functional on independent terminals: -%s' % gU)
bad = [d for d in DS if not nonneg_all(expo(G, d), 1 if d == (0, 0, 0) else 0)]
check(not bad, 'auxiliary functional >= 0 on every other elementary phase, all n')
check(all(merged(G, h) >= 0 for h in (I, J, K)) and G[(0, 0, 0)] >= 0, 'auxiliary functional >= 0 when terminals are merged')
check(8 * (-gU) * 1728 + 4 * merged(G, J) >= 0, 'auxiliary functional >= 0 when every link cluster is hidden and two-sided')
check(1 / (144 * gU) >= Fr(3, 92), 'hence P_psi(D) >= %s = %.4f >= 3/92' % (1 / (144 * gU), float(1 / (144 * gU))))
s = Fr(15, 218)
EPS = L0 * Fr(1, 25) * ((1 + s) ** 2 - 1) + L1 * Fr(1, 100) * (((1 + s) / (1 - s / 5)) ** 2 - 1)
check(EPS < Fr(1406, 100000) < DEL, 'leaf arms close to the identity cost less than 0.01406 < 1/50 (value %.7f)' % float(EPS))

# ---------------------------------------------------------------- brute force on small graphs
print('D. Brute force on small graphs of the class')
R = np.array(REL)
KM = np.array(K)[R]
BC = np.array([[(REL[0][b], REL[0][c], REL[b][c]) for c in range(12)] for b in range(12)]).reshape(144, 3)
C450 = np.array([int(COST[tuple(r)] * 450) if (COST[tuple(r)] * 450).denominator == 1 else None for r in BC.tolist()], dtype=object)
G9 = {p: np.array([ARMED[p][tuple(r)] for r in BC.tolist()], dtype=object) for p in PATS}
GX = np.array([G[tuple(r)] for r in BC.tolist()], dtype=object)


def table(m):
    """sum over the ray of a hidden cluster with multiplicities m, as a function of (r_B, r_C), r_A = 0"""
    return np.einsum('x,xb,xc->bc', KM[:, 0] ** m[0], KM ** m[1], KM ** m[2]).reshape(144)


CACHE = {}


# planted link clusters on the three pairs: owners of the hosts 3,4,..., multiplicities of their (2,1,0) edges, same-ray edges
PLANTED = [
    ((0, 1, 2), (1, 1, 1), ((3, 1), (4, 2), (5, 0))),                    # three terminal clusters, cyclic
    ((0, 1, 2), (2, 1, 1), ((3, 1), (4, 2), (5, 0))),
    ((1, 2, 2), (1, 1, 1), ((3, 0), (4, 0), (5, 1))),                    # both hosts at A, one at B
    ((0, 1, 2, 2), (1, 1, 1, 1), ((3, 4), (5, 0), (6, 1))),              # one hidden cluster, two terminal clusters
    ((0, 1, 2, 2), (2, 1, 1, 1), ((3, 4), (4, 5), (6, 1))),              # a hidden cluster touching all three groups
]


def small(rng):
    """Random graph of the class on at most seven vertices: terminals 0,1,2, private hosts, free vertices.

    One graph in five has (2,1,0) edges ending anywhere (hosts identified with other vertices). In the others each
    vertex carries (2,1,0) edges to one terminal only, so configurations without a link cluster exist, and the
    same-ray edges contain a planted set of links on the three pairs plus random further edges.
    """
    weight = lambda: rng.choice(((1, 8), (1, 3), (1, 1), (4, 1), (25, 1)))          # open : closed
    if rng.random() < 0.2:
        n = 3 + rng.choice((2, 3))
        kk = [(t, v) for t in range(3) for v in range(n) if v != t]
        KE = [rng.choice(kk) for _ in range(rng.randint(3, 6))]
        pairs = list(itertools.combinations(range(n), 2))
        return n, [(e, weight()) for e in rng.sample(pairs, rng.randint(4, 7))], KE
    owner, mult, planted = rng.choice(PLANTED)
    n = 3 + len(owner) + (len(owner) == 3 and rng.random() < 0.6)
    KE = [(t, 3 + i) for i, t in enumerate(owner) for _ in range(mult[i])]
    used = {tuple(sorted(e)) for e in planted}
    others = [e for e in itertools.combinations(range(n), 2) if e not in used and e not in KE]
    return n, [(e, weight()) for e in list(planted) + rng.sample(others, rng.randint(1, 5))], KE


def run(n, E, KE):
    direct = np.ones((12,) * (n - 1), dtype=np.int64)       # rays of 1..n-1, ray of 0 fixed
    grid = [np.zeros((1,) * (n - 1), dtype=int)] + [np.arange(12).reshape([12 if i == j else 1 for j in range(n - 1)]) for i in range(n - 1)]
    for (u, v), (w, c) in E:
        direct = direct * np.where(grid[u] == grid[v], c + w, c)
    for t, v in KE:
        direct = direct * KM[grid[t], grid[v]]
    direct = direct.reshape(144, -1).sum(1)
    conf = {}
    total = np.zeros(144, dtype=np.int64)
    for bits in itertools.product((0, 1), repeat=len(E)):
        par = list(range(n))

        def find(z):
            while par[z] != z:
                z = par[z]
            return z
        w = 1
        for on, ((u, v), we) in zip(bits, E):
            w *= we[not on]
            if on:
                par[find(u)] = find(v)
        comp = {}
        for v in range(n):
            comp.setdefault(find(v), []).append(v)
        f = np.full(144, w, dtype=np.int64)
        info = []
        for X in comp.values():
            m = [0, 0, 0]
            for t, v in KE:
                if v in X:
                    m[t] += 1
            T = [t for t in X if t < 3]
            touched = {t for t in range(3) if m[t]} | set(T)
            if not T:
                g = CACHE.setdefault(tuple(m), table(m))
            else:
                g = np.ones(144, dtype=np.int64)
                rays = [np.zeros(144, dtype=int), np.repeat(np.arange(12), 12), np.tile(np.arange(12), 12)]
                for t in T[1:]:
                    g = g * (rays[T[0]] == rays[t])
                for t in range(3):
                    g = g * KM[rays[t], rays[T[0]]] ** m[t]
            f = f * g
            info.append((tuple(X), tuple(m), tuple(T), touched, int(g[0])))
        total += f
        conf[bits] = (w, f, info)
    return direct, total, conf


def link(X, m, T):
    """coefficients (j, k, i) of a cluster touched by exactly two groups"""
    if T:
        t = T[0]
        o = [s for s in range(3) if s != t and m[s]][0]
        return 0, 2 ** m[t], 2 ** m[t] * (2 ** m[o] - 2)
    a, b = [q for q in m if q]
    return 8, 2 ** a + 2 ** b - 4, (2 ** a - 2) * (2 ** b - 2) + 4


counts = dict(graphs=0, configurations=0, triangle=0, pairs=0, weighed=0, above=0)
tight = Fr(0)
good = dict(expand=True, flat=True, lemma3=True, arms=True, explore=True, total=True, aux=True, bound=True)
rng = random.Random(2024)
for trial in range(12 if QUICK else 60):
    n, E, KE = small(rng)
    direct, total, conf = run(n, E, KE)
    good['expand'] &= bool((direct == total).all())
    counts['graphs'] += 1
    psi = {b: int(v[1][0]) for b, v in conf.items()}
    Zpsi = sum(psi.values())
    D = {b for b, (w, f, info) in conf.items() if all(len(c[3]) <= 1 for c in info)}
    PD = Fr(sum(psi[b] for b in D), Zpsi)
    neg = Fr(0)
    pos = Fr(0)
    whole = Fr(0)
    seen = {}
    for bits, (w, f, info) in conf.items():
        counts['configurations'] += 1
        if bits in D:
            good['flat'] &= bool((f == f[0]).all())
        cost = 12 * Fr(int((f.astype(object) * C450).sum()), 450) if BREAK != 'cost' else 12 * sum(int(a) * COST[tuple(r)] for a, r in zip(f, BC.tolist()))
        whole += cost
        links = [c for c in info if len(c[3]) >= 2]
        distinct = all(len(c[2]) <= 1 for c in info)
        kappa = 0
        chosen = None
        if distinct and links:
            ones = [c for c in links if len(c[3]) == 2]
            threes = [c for c in links if len(c[3]) == 3]
            rest = w
            for c in info:
                if len(c[3]) <= 1:
                    rest *= c[4]
            if len(ones) == 3 and not threes and len({tuple(sorted(c[3])) for c in ones}) == 3:
                kappa = rest
                for c in ones:
                    kappa *= link(*c[:3])[1]
                chosen = min(ones, key=lambda c: tuple(sorted(c[3])))
            elif len(ones) == 1 and len(threes) == 1:
                third = ({0, 1, 2} - ones[0][3]).pop()
                X, m, T, _, _ = threes[0]
                k2 = (2 ** m[third] if T == (third,) else 0) if T else 2 ** m[third] - 2
                kappa = rest * link(*ones[0][:3])[1] * k2
                chosen = ones[0]
            if len(links) == 1 and len(ones) == 1:
                pos += cost
                good['lemma3'] &= cost >= Fr(712, 25) * rest * link(*ones[0][:3])[1]
        if kappa:
            counts['triangle'] += 1
            good['lemma3'] &= cost >= Fr(-96, 25) * kappa
            neg += Fr(96, 25) * kappa
            C = chosen[0]
            key = tuple(sorted(C))
            if key not in seen:
                closed = [b for b in conf if all(not on for on, ((u, v), _) in zip(b, E) if u in C or v in C)]
                num = sum(psi[b] for b in closed if b in D)
                seen[key] = Fr(num, sum(psi[b] for b in closed))
                counts['pairs'] += 1
                good['explore'] &= seen[key] >= PD
        else:
            good['lemma3'] &= cost >= 0
        if bits not in D:
            good['aux'] &= sum(int(a) * g for a, g in zip(f, GX)) >= 0
        if not QUICK and trial < 12:
            for p in PATS:
                if p != 'III':
                    good['arms'] &= sum(int(a) * g for a, g in zip(f, G9[p])) >= 0
    coupling = Fr(3, 89) if BREAK != 'coupling' else Fr(3, 89) / 1000
    if neg and PD:
        ratio = neg / ((1 / PD - 1) * pos)
        counts['weighed'] += 1
        tight = max(tight, ratio)
        good['total'] &= ratio <= coupling
    if PD >= Fr(3, 92):
        counts['above'] += 1
        good['bound'] &= whole >= 0
check(good['expand'], '%d graphs, %d configurations: the cluster expansion reproduces the direct sum' % (counts['graphs'], counts['configurations']))
check(good['flat'], 'configurations without a link cluster give independent terminals')
check(good['lemma3'], 'cost of each configuration: >= 0, or >= -(96/25) kappa for the %d triangle configurations' % counts['triangle'])
if not QUICK:
    check(good['arms'], 'the same configurations with the other 26 arm patterns: cost >= 0')
check(good['aux'], 'auxiliary functional >= 0 for every configuration with a link cluster')
check(good['explore'], '%d clusters: closing the edges at the chosen cluster does not lower P_psi(D)' % counts['pairs'])
check(good['total'] and counts['weighed'], '%d graphs: triangle terms <= (3/89)(1/P_psi(D) - 1) x cost of the one-link configurations (largest ratio %.4f of 3/89)' % (counts['weighed'], float(tight / Fr(3, 89))))
check(good['bound'], '%d graphs with P_psi(D) >= 3/92: total cost >= 0' % counts['above'])
print('RESULT: ' + ('FAILED' if FAILED else 'as stated'))
sys.exit(1 if FAILED else 0)
