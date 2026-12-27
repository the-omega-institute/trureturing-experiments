#!/usr/bin/env python3
"""Second reader, part 5: the certificate of Theorem 7 (one terminal with any number of y>z edges, q < 0.04045), rebuilt from the text.

Only the numbers in radial-cone-one-multi-host-certificate.json are taken over.  The linear functions of the pattern weights are obtained
differently: every pattern is realised by an explicit small graph.  A block with no flag has no host of a, a block "+" has one host; the
flag "*" is (graph with two hosts - graph with one host)/2, because K^n = K + (2^n-2) I.  On these graphs the terminal law is summed over all rays
of all vertices, hosts included, and the comparison measure is summed over all subsets of ghost edges.  A third host is used as a test.
Checked: 47 inequalities, each literally of a form covered by FKG or Lemma 8;  all coefficients of the quadratic form positive (integers);
l > 0;  the two constants 0.18, 0.17;  the counts quoted in the note.
Controls that must fail: --break=bound (0.0403), --break=swap (one inequality with i and k on the wrong side), --break=kappa
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, json, os, sys, time
from fractions import Fraction as Fr
from math import lcm
import numpy as np
BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
OK = True; T0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__))
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)
D = json.load(open(os.path.join(HERE, '..', 'radial-cone-one-multi-host-certificate.json')))
QB = Fr(D['bound']); QB = Fr('0.0403') if BREAK == 'bound' else QB
check('bound in the file is 809/20000', Fr(D['bound']) == Fr(809, 20000))
MARKS = 'abcyz'
def set_partitions(l):
    if not l: yield (); return
    h, t = l[0], l[1:]
    for r in range(len(t) + 1):
        for c in itertools.combinations(t, r):
            for p in set_partitions([x for x in t if x not in c]): yield ((h,) + c,) + p
PARTS = [tuple(''.join(sorted(b)) for b in p) for p in set_partitions(list(MARKS))]      # first block holds a
NAME = lambda p, fl: '|'.join(sorted((b + f for b, f in zip(p, fl)), key=lambda s: min(s.strip('+*'))))
PAT = [(p, ('',) + fl) for p in PARTS for fl in itertools.product(('', '+', '*'), repeat=len(p) - 1)]
IX = {NAME(p, f): i for i, (p, f) in enumerate(PAT)}; N = len(PAT); check('622 patterns', N == 622 == len(IX))
def expand(p, fl):
    """pattern as combination of graphs: list of (coefficient, hosts per block)"""
    out = [(Fr(1), ())]
    for f in fl:
        t = {'': [(1, 0)], '+': [(1, 1)], '*': [(Fr(1, 2), 2), (Fr(-1, 2), 1)]}[f]; out = [(c * a, h + (n,)) for c, h in out for a, n in t]
    return out
# ------------------------------------------------------------------ terminal law of an explicit graph: rays of blocks and hosts
co = np.arange(12) // 4; ID = np.eye(12, dtype=np.int64); SD = (co[:, None] == co[None, :]).astype(np.int64) - ID; K = 2 * ID + 1 - (SD + ID)
def law(p, hosts):
    let = 'pqrst'; where = {m: let[i] for i, b in enumerate(p) for m in b}
    ops = [K, K]; sub = [where['b'] + where['y'], where['c'] + where['z']]; free = 'uvwxyzabcdefgh'; k = 0
    for i, h in enumerate(hosts):                                                            # a host g: K(a,g), g joined to its block by an open edge
        for _ in range(h): ops += [K, ID]; sub += [let[0] + free[k], free[k] + let[i]]; k += 1
    for i in range(len(p)): ops.append(np.ones(12, dtype=np.int64)); sub.append(let[i])
    def tot(extra):
        o = ops + [m for m, _ in extra]; s = sub + [t for _, t in extra]
        return int(np.einsum(','.join(s) + '->', *o, optimize='greedy'))
    pr = [where[u] + where[v] for u, v in ('ab', 'ac', 'bc')]
    Z = tot([]); s0 = [tot([(ID, x)]) for x in pr]; s2 = [tot([(SD, x)]) for x in pr]; q = tot([(SD, x) for x in pr])
    return [Z] + [QB * Z - q] + [Fr(a) - Fr(b, 3) - Fr(Z, 25) for a, b in zip(s0, s2)] + [Fr(3 * (a + b), 2) - Fr(Z, 2) - Fr(Z, 100) for a, b in zip(s0, s2)]
memo = {}
def law_memo(p, h):
    if (p, h) not in memo: memo[p, h] = law(p, h)
    return memo[p, h]
NUM = [[sum(c * law_memo(p, h)[t] for c, h in expand(p, f)) for t in range(8)] for p, f in PAT]
MASS = [r[0] for r in NUM]; check('all masses positive', min(MASS) > 0, '%.0f s' % (time.time() - T0))
three = all(law(p, h)[t] == sum((law_memo(p, tuple(1 if a == 3 else a for a in h))[t] if s == 0 else 6 * Fr(law_memo(p, tuple(2 if a == 3 else a for a in h))[t] - law_memo(p, tuple(1 if a == 3 else a for a in h))[t], 2)) for s in (0, 1))
            for p, h in ((('a', 'by', 'cz'), (0, 3, 1)), (('a', 'bz', 'c', 'y'), (0, 2, 3, 0)), (('ac', 'b', 'yz'), (0, 1, 3))) for t in range(8))
check('a block with three hosts: coefficient 1 of "+" and 6 of "*"', three)
# ------------------------------------------------------------------ comparison measure on an explicit graph
def measure(p, hosts, wiring, extra, apart, ev):
    """weights of (E and F), (neither), (only E), (only F), given apart, summed over all subsets of ghost edges"""
    comp = [set(b) for b in p]; hs = [h for h in hosts]
    for w in wiring:                                                                         # contract the blocks of R
        ids = [i for i, c in enumerate(comp) if c & set(w)]; new = set().union(*[comp[i] for i in ids]); nh = sum(hs[i] for i in ids)
        comp = [c for i, c in enumerate(comp) if i not in ids] + [new]; hs = [h for i, h in enumerate(hs) if i not in ids] + [nh]
    for e in extra:
        i = next(i for i, c in enumerate(comp) if e in c); hs[i] += 1
    ghosts = [i for i, h in enumerate(hs) for _ in range(h)]; ia = next(i for i, c in enumerate(comp) if 'a' in c); out = [0, 0, 0, 0]
    at = {m: i for i, c in enumerate(comp) for m in c}
    for op in itertools.product((0, 1), repeat=len(ghosts)):
        J = {ia} | {g for g, o in zip(ghosts, op) if o}; w = 1                                  # components joined to a
        for i in range(len(comp)):
            if i not in J: w *= (9 if BREAK != 'kappa' else 12) if hs[i] else 12
        cl = lambda m: ia if at[m] in J else at[m]
        if apart and cl(apart[0]) == cl(apart[1]): continue
        r = []
        for u, s, v in ev:
            if v == 'x': r.append((cl(u) == ia or hs[at[u]] > 0) if s == '=' else (at[u] == ia or hs[at[u]] > 0))
            else: r.append(cl(u) == cl(v) if s == '=' else at[u] == at[v])
        out[{(True, True): 0, (False, False): 1, (True, False): 2, (False, True): 3}[tuple(map(bool, r))]] += w
    return out
def covered(q):
    """FKG: two increasing events, no condition.  Lemma 8: i, k in different blocks of R; events on the full clusters; both sides as the lemma says"""
    R = q['wiring'].split('|')
    if sorted(''.join(R)) != sorted(MARKS): return False
    for e in q['extra']:                                                                        # y may be a host of a only if b is wired to a; z likewise with c
        if not any('a' in b and {'y': 'b', 'z': 'c'}[e] in b for b in R): return False
    E, F = q['events']
    if q['kind'] == 'pos': return q['apart'] == ''
    i, k = q['apart']
    if any(i in b and k in b for b in R): return False
    fn = lambda e, m: e[1] == '=' and (e[0] == m or e[2] == m)                                   # function of the cluster of m, ghost edges included
    if q['kind'] == 'neg': return fn(E, i) and fn(F, k)
    return q['kind'] == 'self' and any(fn(E, m) and fn(F, m) for m in (i, k))
INE = [dict(q) for q in D['inequalities']]
if BREAK == 'swap': INE[8]['events'] = ['c=x', 'a=b']
kinds = [q['kind'] for q in INE]
check('47 inequalities: 16 pos, 26 neg, 5 self, 21 comparison measures', (len(INE), kinds.count('pos'), kinds.count('neg'), kinds.count('self'), len({(q['wiring'], q['extra']) for q in INE})) == (47, 16, 26, 5, 21))
check('each is of a form covered by FKG or Lemma 8', all(covered(q) for q in INE)); check('multipliers positive', all(Fr(q['multiplier']) > 0 for q in INE))
SW = str.maketrans('bcyz', 'cbzy'); MIR = [IX[NAME(tuple(''.join(sorted(b.translate(SW))) for b in p), f)] for p, f in PAT]
U = np.zeros((4, N, len(INE)), dtype=object)
for j, q in enumerate(INE):
    W = q['wiring'].split('|'); mm = {}
    for i, (p, f) in enumerate(PAT):
        t = [Fr(0)] * 4
        for c, h in expand(p, f):
            if (p, h) not in mm: mm[p, h] = measure(p, h, W, q['extra'], q['apart'], q['events'])
            t = [a + c * b for a, b in zip(t, mm[p, h])]
        assert all(x.denominator == 1 and x >= 0 for x in t)
        for a in range(4): U[a, i, j] = int(t[a])
print('       comparison measures done, %.0f s' % (time.time() - T0), flush=True)
# ------------------------------------------------------------------ multipliers l, beta, gamma (in units of the masses)
X = [None] * N; short = 0
for row in D['multipliers']:
    i = IX[row[0]]; l = Fr(row[1]); short += len(row) == 2
    v = [l] + ([Fr(x) for x in row[2:]] if len(row) == 8 else [-Fr(17, 600) * l] * 3 + [Fr(73, 900) * l] * 3); assert len(v) == 7 and len(row) in (2, 8)
    m = [v[0], v[2], v[1], v[3], v[5], v[4], v[6]]
    if MIR[i] == i: v = m = [(a + b) / 2 for a, b in zip(v, m)]
    assert X[i] is None; X[i] = v; X[MIR[i]] = m
check('a multiplier for each pattern', all(x is not None for x in X), '%d orbits, %d of them in the default proportion beta=-17/600 l, gamma=73/900 l' % (len(D['multipliers']), short))
check('l > 0, smallest %.4f' % float(min(x[0] for x in X)), min(x[0] for x in X) > 0)
rb = max(abs(x[t]) / x[0] for x in X for t in (1, 2, 3)); rg = max(abs(x[t]) / x[0] for x in X for t in (4, 5, 6))
check('|beta| <= 0.18 l and |gamma| <= 0.17 l', rb <= Fr(18, 100) and rg <= Fr(17, 100), 'largest ratios %.4f, %.4f' % (rb, rg))
# ------------------------------------------------------------------ all coefficients, integers
dx = lcm(*[a.denominator for x in X for a in x]); dn = lcm(*[Fr(a).denominator for r in NUM for a in r]); dm = lcm(*[Fr(q['multiplier']).denominator for q in INE])
XI = np.array([[int(a * dx) * int(MASS[i] * dn) // dn if False else int(a * dx) for a in x] for i, x in enumerate(X)], dtype=object)
MI = np.array([int(m * dn) for m in MASS], dtype=object); NI = np.array([[int(a * dn) for a in r[1:]] for r in NUM], dtype=object)
XM = XI * MI[:, None]                                                                          # times dx*dn
R = XM.dot(NI.T); R = (R + R.T) * dm                                                             # times dx*dn*dn*dm, doubled off the diagonal, twice the form
LAM = np.array([int(Fr(q['multiplier']) * dm) * (-1 if q['kind'] == 'neg' else 1) for q in INE], dtype=object) * (dx * dn * dn)
for s in (list(range(N)), MIR):
    a, b, c, d = [U[t][s] for t in range(4)]; G = (a * LAM).dot(b.T) - (c * LAM).dot(d.T); R = R - (G + G.T)
UNIT = dx * dn * dn * dm
vals = [(Fr(int(R[i, k]), int(MI[i] * MI[k] * UNIT // (dn * dn))), i, k) for i in range(N) for k in range(i, N)]
low, i, k = min(vals)
check('%d coefficients (P <= P\'), all positive' % len(vals), low > 0 and len(vals) == 193753, 'smallest per unit of mass %.4e at %s , %s' % (float(low), NAME(*PAT[i]), NAME(*PAT[k])))
print('       %.0f s' % (time.time() - T0)); print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
