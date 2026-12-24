#!/usr/bin/env python3
"""Lemmas 8, 9, 10 and the steps of 9.7 on random small graphs of the class G_0 / G, exact arithmetic.

Independent of radial-cone-same-ray-core-bound-check.py: graphs are given by their ORIGINAL edges (x,y,z) (terminal edges are general
cone edges, including z = 0, y = z = 0, parallel edges and edges joining two terminals); the hosts of 9.1 are created by
the program.  The law of the terminals is first computed by summing over all ray assignments of the original vertices.
Then the open sets of the same-ray edges are enumerated and every statement is tested for every open set:
  9.2  the expansion reproduces the direct sum; no chain => constant weight;
  Lemma 8 (all open sets), Lemma 9 (the full lattice condition for all pairs of edges and all open sets),
  Lemma 10 cluster by cluster (negative part, positive part, conditional law, FKG comparison, the final sum),
  9.5  P_psi(D) = N/(144 P_0);  9.7  <G,W> >= 0 with a chain, E'G >= -g N, and the leaf-arm statement.
Prints RESULT: as stated / RESULT: FAILED.
"""
import itertools
import random
import sys
from fractions import Fraction as Fr

import numpy as np

QUICK = '--quick' in sys.argv
SEED = next((int(a.split('=')[1]) for a in sys.argv if a.startswith('--seed=')), 1701)
FAILS = []


def check(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILS.append(text)


rng = random.Random(SEED)
R = np.arange(12)


def relclass(u, v):
    return 0 if u == v else (2 if u // 4 == v // 4 else 1)


REL = np.array([[relclass(u, v) for v in range(12)] for u in range(12)])
K = np.array([2, 1, 0])[REL]
# orbits of terminal rays: a representative (0, b, c) and its size
ORB = {}
for b in range(12):
    for c in range(12):
        key = (REL[0, b], REL[0, c], REL[b, c])
        ORB.setdefault(key, [(0, b, c), 0])[1] += 12
REP = [v[0] for v in ORB.values()]
MUL = [v[1] for v in ORB.values()]
KEY = list(ORB)
E0 = KEY.index((0, 0, 0))
LAM, MU = {0: Fr(1), 1: Fr(0), 2: Fr(-1, 3)}, {0: Fr(1), 1: Fr(-1, 2), 2: Fr(1)}
Lb = [sum(LAM[k] for k in key) / 3 for key in KEY]
Mb = [sum(MU[k] for k in key) / 3 for key in KEY]
COST = [Fr(1, 24) - Fr(17, 200) * l + Fr(73, 300) * m - (key == (2, 2, 2)) for l, m, key in zip(Lb, Mb, KEY)]
GG = [Fr(21, 10) * (l - Fr(1, 25)) + Fr(6, 5) * (m - Fr(1, 100)) + 40 * c - (key == (0, 0, 0)) - Fr(1, 50) for l, m, c, key in zip(Lb, Mb, COST, KEY)]
C450 = [int(c * 450) for c in COST]
WC = [m * c for m, c in zip(MUL, C450)]                        # <c, f> = sum WC f / 450
GD = 18000
WG = [int(m * g * GD) for m, g in zip(MUL, GG)]
assert all((g * GD).denominator == 1 for g in GG)
g0 = Fr(2213, 18000)

# leaf arms: pull back of c through arm types
ARM = {'I': [Fr(1), Fr(0), Fr(0)], 'J': [Fr(1, 12)] * 3, 'K': [Fr(1, 5), Fr(1, 10), Fr(0)]}


def pullback(pat):
    full = np.array([[[COST[KEY.index((REL[a, b], REL[a, c], REL[b, c]))] for c in range(12)] for b in range(12)] for a in range(12)], dtype=object)
    m = [np.array([[ARM[x][REL[u, v]] for v in range(12)] for u in range(12)], dtype=object) for x in pat]
    t = np.tensordot(m[0], full, axes=(1, 0))
    t = np.tensordot(m[1], t, axes=(1, 1)).transpose(1, 0, 2)
    t = np.tensordot(m[2], t, axes=(1, 2)).transpose(1, 2, 0)
    return [t[rep] for rep in REP]


PULL = {''.join(p): pullback(p) for p in itertools.product('IJK', repeat=3)}
assert PULL['III'] == COST
DEN = 450 * 12 ** 3 * 10 ** 3
assert all((m * v * DEN).denominator == 1 for f in PULL.values() for m, v in zip(MUL, f))
WP = {p: [int(m * v * DEN) for m, v in zip(MUL, f)] for p, f in PULL.items()}


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, a):
        while self.p[a] != a:
            a = self.p[a]
        return a

    def join(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.p[a] = b


def direct(n, edges):
    grids = [np.zeros((1,) * (n - 1), dtype=np.int64)] + [R.reshape([12 if j == i else 1 for j in range(n - 1)]) for i in range(n - 1)]
    top = 1
    for _, _, e in edges:
        top *= max(1, *e)
    if top * 12 ** (n - 1) >= 2 ** 62:
        raise OverflowError
    w = np.ones((12,) * (n - 1), dtype=np.int64)
    for u, v, e in edges:
        w = w * np.array(e, dtype=np.int64)[REL][grids[u], grids[v]]
    s = w.reshape(144, -1).sum(1).reshape(12, 12)
    full = {}
    for b in range(12):
        for c in range(12):
            full.setdefault((REL[0, b], REL[0, c], REL[b, c]), set()).add(int(s[b, c]))
    assert all(len(v) == 1 for v in full.values())              # the law depends on the orbit only
    return [next(iter(full[k])) for k in KEY]


def rint(a, b):
    return rng.randint(a, b)


def cone(kind):
    if kind == 'zero':                      # z = 0
        y = rint(1, 3)
        return (2 * y + rng.choice((0, 0, 1, 4)), y, 0)
    if kind == 'glue':
        return (rint(1, 3), 0, 0)
    z = rint(1, 4)
    y = z + rng.choice((0, 1, 2, 4, 8))
    return (2 * y - z + rng.choice((0, 0, 1, 3, 9)), y, z)


def random_graph():
    """original edges; terminals 0,1,2"""
    style = rng.random()
    n = 3 + rng.choice((0, 1, 1, 2, 2, 3))
    edges = []
    hidden = list(range(3, n))
    if style < 0.45 and hidden:
        # planted: hidden vertices tied to one terminal by a z = 0 or strong edge, weak same-ray edges between them
        for v in hidden:
            edges.append((rng.choice((0, 1, 2)), v, cone(rng.choice(('zero', 'zero', 'gen')))))
        for u, v in itertools.combinations(range(n), 2):
            if rng.random() < 0.55:
                y = rng.choice((1, 3, 10, 30))
                e = (y + rint(1, 4), y, y)
                edges.append((u, v, e))
    else:
        for _ in range(rint(2, 5)):
            t = rint(0, 2)
            v = rng.choice([v for v in range(n) if v != t])
            edges.append((t, v, cone(rng.choice(('zero', 'gen', 'gen', 'gen')) if rng.random() < 0.97 else 'glue')))
        for u, v in itertools.combinations(hidden, 2):
            if rng.random() < 0.7:
                y = rint(1, 6)
                edges.append((u, v, (y + rint(0, 9), y, y)))
    return n, edges


def hosts(n, edges):
    """returns constant, number of vertices, open/closed edges (u,v,(open,closed)), identified pairs, host list [(terminal, vertex)]"""
    const, rc, glue, host, nv = Fr(1), [], [], [], n
    for u, v, (x, y, z) in edges:
        if u > 2 and v > 2 or y == z:
            if y == 0:
                const *= x
                glue.append((u, v))
            else:
                const *= y
                if x > y:
                    rc.append((u, v, Fr(x, y) - 1))
            continue
        t, o = (u, v) if u < 3 else (v, u)
        if z:
            const *= Fr(z, 10)
            al, be = Fr(x, 2 * y - z) - 1, Fr(y, z) - 1
            if al:
                rc.append((t, o, al))
            host.append((t, nv))
            rc.append((nv, o, 10 * be))
            nv += 1
        else:
            const *= y
            if x > 2 * y:
                rc.append((t, o, Fr(x, 2 * y) - 1))
            host.append((t, nv))
            glue.append((nv, o))
            nv += 1
    out = []
    for u, v, w in rc:
        const /= w.denominator
        out.append((u, v, w.numerator, w.denominator))
    return const, nv, out, glue, host


KREP = [[[int(K[rep[t], s]) for t in range(3)] for s in range(12)] for rep in REP]


FACT = {}


def factor(T, m):
    """factor of a cluster with terminals T and host numbers m, on the orbit representatives"""
    key = (T, m)
    if key in FACT:
        return FACT[key]
    out = []
    for i, rep in enumerate(REP):
        if T:
            s = rep[T[0]]
            v = int(all(rep[t] == s for t in T))
            for t in range(3):
                v *= int(K[rep[t], s]) ** m[t]
        else:
            v = 0
            for s in range(12):
                p = 1
                for t in range(3):
                    p *= KREP[i][s][t] ** m[t]
                v += p
        out.append(v)
    FACT[key] = out
    return out


def kcoef(T, m):
    """for a cluster with at most one terminal: groups touched and its K coefficients {frozenset of pairs: coefficient}"""
    touched = tuple(t for t in range(3) if m[t] or t in T)
    if len(touched) == 2:
        s, t = touched
        if T:
            return touched, {((s, t),): 2 ** m[T[0]]}
        return touched, {((s, t),): 2 ** m[s] + 2 ** m[t] - 4}
    pair = lambda a, b: (min(a, b), max(a, b))
    if len(touched) == 3:
        if T:
            t = T[0]
            o = [s for s in range(3) if s != t]
            return touched, {tuple(sorted((pair(t, o[0]), pair(t, o[1])))): 2 ** m[t]}
        return touched, {tuple(sorted((pair(t, a), pair(t, b)))): 2 ** m[t] - 2 for t, a, b in ((0, 1, 2), (1, 0, 2), (2, 0, 1))}
    return touched, {}


stat = dict(graphs=0, sets=0, tri=0, tt=0, z0=0, par=0, latt=0, clus=0, fkg=0, above=0, tight=Fr(0), neg=0, leaf=0, tabs=0)
ok = dict(direct=True, flat=True, l8=True, l8one=True, l8oth=True, l9=True, neg=True, pos=True, cond=True, fkg=True, l10=True, id95=True, G=True, EG=True, arms=True, arm15=True, psi=True)
trial = 0
target = 25 if QUICK else 160
while stat['graphs'] < target:
    trial += 1
    n, edges = random_graph()
    const, nv, rc, glue, host = hosts(n, edges)
    if len(rc) > (8 if QUICK else 10):
        continue
    try:
        law = direct(n, edges)
    except OverflowError:
        continue
    if not sum(m * v for m, v in zip(MUL, law)):
        continue
    stat['graphs'] += 1
    stat['tt'] += any(u < 3 and v < 3 for u, v, _ in edges)
    stat['z0'] += bool(glue)
    ends = [tuple(sorted(e[:2])) for e in edges]
    stat['par'] += len(set(ends)) < len(ends)
    ne = len(rc)
    grp = {v: t for t, v in host}
    conf = []
    tot = [0] * len(KEY)
    for bits in range(1 << ne):
        d = DSU(nv)
        for u, v in glue:
            d.join(u, v)
        w = 1
        for i, (u, v, a, b) in enumerate(rc):
            if bits >> i & 1:
                w *= a
                d.join(u, v)
            else:
                w *= b
        cl = {}
        for v in range(nv):
            cl.setdefault(d.find(v), []).append(v)
        fs, chains, single = [1] * len(KEY), [], w
        for X in cl.values():
            T = tuple(v for v in X if v < 3)
            m = [0, 0, 0]
            for v in X:
                if v in grp:
                    m[grp[v]] += 1
            m = tuple(m)
            f = factor(T, m)
            fs = [a * b for a, b in zip(fs, f)]
            touched = {t for t in range(3) if m[t]} | set(T)
            if len(touched) >= 2:
                chains.append((tuple(X), T, m, f[E0]))
            else:
                assert len(set(f)) == 1
                single *= f[0]
        W = [w * a for a in fs]
        tot = [a + b for a, b in zip(tot, W)]
        conf.append((W, chains, single, w))
    stat['sets'] += len(conf)
    ok['direct'] &= all(const * a == b for a, b in zip(tot, law))
    psi = [c[0][E0] for c in conf]
    ok['psi'] &= min(psi) > 0
    D = [not c[1] for c in conf]
    Zpsi = sum(psi)
    PD = Fr(sum(p for p, x in zip(psi, D) if x), Zpsi)
    # Lemma 9: full lattice condition over all open sets and all pairs of further edges
    for S in range(1 << ne):
        free = [i for i in range(ne) if not S >> i & 1]
        for i, j in itertools.combinations(free, 2):
            stat['latt'] += 1
            ok['l9'] &= psi[S | 1 << i | 1 << j] * psi[S] >= psi[S | 1 << i] * psi[S | 1 << j]
    # Lemma 8 and the bookkeeping of Lemma 10
    cost = [Fr(sum(a * b for a, b in zip(WC, c[0])), 450) for c in conf]
    groups = {}
    for S, (W, chains, single, w) in enumerate(conf):
        if D[S]:
            ok['flat'] &= len(set(W)) == 1 and cost[S] == 0
            continue
        kap, chosen = 0, None
        if all(len(T) <= 1 for _, T, _, _ in chains):
            info = [(X, m, *kcoef(T, m), v) for X, T, m, v in chains]
            twos = [c for c in info if len(c[2]) == 2]
            threes = [c for c in info if len(c[2]) == 3]
            if len(twos) == 3 and not threes and len({c[2] for c in twos}) == 3:
                kap = single
                for c in twos:
                    kap *= next(iter(c[3].values()))
                chosen = min(twos, key=lambda c: c[2])
            elif len(twos) == 1 and len(threes) == 1:
                rest = tuple(sorted(set(((0, 1), (0, 2), (1, 2))) - {twos[0][2]}))
                kap = single * next(iter(twos[0][3].values())) * threes[0][3].get(rest, 0)
                chosen = twos[0]
            elif len(info) == 1 and twos:
                k = next(iter(twos[0][3].values()))
                ok['l8one'] &= cost[S] >= Fr(712, 25) * k * single
                chosen = twos[0]
        ok['l8'] &= cost[S] >= -Fr(96, 25) * kap
        ok['G'] &= sum(a * b for a, b in zip(WG, W)) >= 0
        for p in PULL:
            if p != 'III':
                ok['arms'] &= sum(a * b for a, b in zip(WP[p], W)) >= 0
        if kap:
            stat['tri'] += 1
            stat['neg'] += cost[S] < 0
        elif not (chosen and len(chains) == 1):
            ok['l8oth'] &= cost[S] >= 0
        if chosen:
            X = chosen[0]
            inner = tuple(i for i, (u, v, _, _) in enumerate(rc) if (S >> i & 1) and u in X)
            e = groups.setdefault((X, inner), dict(neg=Fr(0), pos=Fr(0), k=next(iter(chosen[3].values()))))
            if kap:
                e['neg'] += Fr(96, 25) * kap
            else:
                e['pos'] += cost[S]
    # cluster by cluster
    for (X, inner), e in groups.items():
        stat['clus'] += 1
        touch = [i for i, (u, v, _, _) in enumerate(rc) if u in X or v in X]
        k = e['k']
        for i in inner:
            k *= rc[i][2]
        inside = [i for i in touch if rc[i][0] in X and rc[i][1] in X]
        for i in touch:
            if i not in inner:
                k *= rc[i][3]                                  # closed edges carry their denominators
        # psi' computed directly from its definition: product over the clusters disjoint from X, edges off X only
        free = [i for i in range(ne) if i not in touch]
        yes = no = 0
        for sub in range(1 << len(free)):
            S = sum(1 << free[j] for j in range(len(free)) if sub >> j & 1)
            d = DSU(nv)
            for u, v in glue:
                d.join(u, v)
            v_ = 1
            for i in free:
                if S >> i & 1:
                    v_ *= rc[i][2]
                    d.join(rc[i][0], rc[i][1])
                else:
                    v_ *= rc[i][3]
            cl = {}
            for v in range(nv):
                if v not in X:
                    cl.setdefault(d.find(v), []).append(v)
            chain = False
            for Y in cl.values():
                T = tuple(v for v in Y if v < 3)
                m = [0, 0, 0]
                for v in Y:
                    if v in grp:
                        m[grp[v]] += 1
                v_ *= factor(T, tuple(m))[E0]
                chain |= len({t for t in range(3) if m[t]} | set(T)) >= 2
            if chain:
                no += v_
            else:
                yes += v_
        ok['neg'] &= e['neg'] <= Fr(24, 25) * k * no
        ok['pos'] &= e['pos'] >= Fr(712, 25) * k * yes
        # conditional law: psi given that all edges touching X are closed
        closed = [S for S in range(1 << ne) if not any(S >> i & 1 for i in touch)]
        cz, cd = sum(psi[S] for S in closed), sum(psi[S] for S in closed if D[S])
        if any(D):
            ok['cond'] &= Fr(cd, cz) == Fr(yes, yes + no)
            stat['fkg'] += 1
            ok['fkg'] &= Fr(cd, cz) >= PD
    total = sum(cost)
    if PD >= Fr(3, 92):
        stat['above'] += 1
        ok['l10'] &= total >= 0
    # 9.5 and 9.7 from the directly summed law
    Z = sum(m * v for m, v in zip(MUL, law))
    P0 = Fr(12 * law[E0], Z)
    N = const * 1728 * sum(psi[S] for S in range(1 << ne) if D[S]) / Z
    ok['id95'] &= PD == N / (144 * P0)
    EG = Fr(sum(a * b for a, b in zip(WG, law)), GD * Z)
    ok['EG'] &= EG >= -g0 * N
    # leaf arms: random arms, near or far from the identity; per open set, the cost through the arms
    for _ in range(2):
        far = rng.random() < 0.5
        arm = []
        for t in range(3):
            if far:
                i_, j_, k_ = (rint(0, 10) for _ in range(3))
                if not (i_ + j_ + k_):
                    i_ = 1
            else:
                i_, j_, k_ = 60, rint(0, 4), rint(0, 4)
            s_ = i_ + j_ + k_
            arm.append({'I': Fr(i_, s_), 'J': Fr(j_, s_), 'K': Fr(k_, s_)})
        xs = [(1 - a['I']) / a['I'] if a['I'] else None for a in arm]
        big = None in xs or sum(xs) >= Fr(15, 109)
        if not big:
            continue
        stat['leaf'] += 1
        combo = [0] * len(KEY)
        for p, wv in WP.items():
            q = arm[0][p[0]] * arm[1][p[1]] * arm[2][p[2]]
            if q:
                combo = [a + q * b for a, b in zip(combo, wv)]
        ok['arm15'] &= all(sum(a * b for a, b in zip(combo, c[0])) >= 0 for c in conf)

s = stat
print('%d graphs (%d with a terminal-terminal edge, %d with an identified point, %d with parallel edges), %d open sets, %d of triangle type (%d of them with negative cost)' % (s['graphs'], s['tt'], s['z0'], s['par'], s['sets'], s['tri'], s['neg']))
check(ok['direct'], '9.1, 9.2: hosts and cluster expansion reproduce the sum over all rays of the original graph, on every orbit')
check(ok['flat'], '9.2: open sets without a chain have constant weight and cost 0')
check(ok['l8'] and ok['l8oth'], 'Lemma 8: cost >= -(96/25) kappa for triangle types, >= 0 otherwise')
check(ok['l8one'], 'Lemma 8: one chain touching two groups costs at least (712/25) k Theta')
check(ok['psi'] and ok['l9'], 'Lemma 9: lattice condition in all %d instances (open set, two further edges)' % s['latt'])
check(ok['neg'], 'Lemma 10: for %d (cluster, inner open set) pairs the triangle terms are at most (24/25) k psi\'(D^c)' % s['clus'])
check(ok['pos'], 'Lemma 10: the one-chain terms are at least (712/25) k psi\'(D)')
check(ok['cond'] and ok['fkg'], 'Lemma 10: psi\' is psi given that the edges touching C are closed, and P_psi\'(D) >= P_psi(D) (%d comparisons)' % s['fkg'])
check(ok['l10'] and s['above'], 'Lemma 10: %d graphs with P_psi(D) >= 3/92, total cost >= 0' % s['above'])
check(ok['id95'], '9.5: P_psi(D) = N/(144 P_0), with P_0 from the direct sum')
check(ok['G'] and ok['EG'], '9.7: <G, W> >= 0 for every open set with a chain, and E\'G >= -g N')
check(ok['arms'], '9.7: the other 26 arm types cost >= 0 on every open set')
check(ok['arm15'] and s['leaf'], '9.7: %d arm triples with x_A+x_B+x_C >= 15/109 (or an arm without identity part): cost >= 0 on every open set' % s['leaf'])
print('RESULT: ' + ('FAILED' if FAILS else 'as stated'))
sys.exit(1 if FAILS else 0)
