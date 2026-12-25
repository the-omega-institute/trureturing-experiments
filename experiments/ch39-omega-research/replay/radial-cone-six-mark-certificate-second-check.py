#!/usr/bin/env python3
"""Independent reconstruction of the quadratic form of Theorem 11 (radial-cone-four-switch-family.md, section 10.3).

Reads only the multipliers from radial-cone-six-mark-certificate.json; shares no code with radial-cone-six-mark-certificate.py.
Routes that differ from that program:
  - a partition of the six marks is a set of blocks, enumerated by inserting marks one at a time;
  - mass, q, s0, s2 of a partition come from one table of all ray assignments of the six marks
    (built from the definition of the three relation classes), filtered by "constant on every block";
  - each correlation inequality is rebuilt from the statement of Lemma 12 as a difference of products of
    probabilities of explicitly evaluated events on the contracted partition;
  - the quadratic form is assembled as an exact rational bilinear matrix (Python integers).
Prints RESULT: as stated / RESULT: FAILED.
"""
import itertools
import json
import os
import sys
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BREAK = next((a.split('=')[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
FAILS = []


def check(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILS.append(text)


M = 'abcxyz'


# ------------------------------------------------------------- partitions as frozensets of frozensets
def partitions(marks):
    if not marks:
        return [frozenset()]
    out = []
    for p in partitions(marks[1:]):
        out.append(p | {frozenset(marks[0])})
        for b in p:
            out.append((p - {b}) | {b | {marks[0]}})
    return out


PART = sorted(set(partitions(M)), key=lambda p: sorted(''.join(sorted(b)) for b in p))
IDX = {p: i for i, p in enumerate(PART)}
check(len(PART) == 203, 'number of partitions of six marks: %d' % len(PART))


def parse(text):
    p = frozenset(frozenset(b) for b in text.split('|'))
    if sorted(''.join(text.split('|'))) != sorted(M):
        raise ValueError(text)
    return p


def coarsen(p, r):
    """blocks of p joined along the blocks of r"""
    blocks = [set(b) for b in p]
    for b in r:
        hit = [c for c in blocks if c & b]
        new = set().union(*hit)
        blocks = [c for c in blocks if not (c & b)] + [new]
    return frozenset(frozenset(c) for c in blocks)


def together(p, u, v):
    return any(u in b and v in b for b in p)


# ------------------------------------------------------------- ray sums from the definition
def relation(r, s):
    if r == s:
        return 'same ray'
    return 'same coset' if r // 4 == s // 4 else 'other coset'


Kval = {'same ray': 2, 'other coset': 1, 'same coset': 0}
Kmat = np.array([[Kval[relation(r, s)] for s in range(12)] for r in range(12)], dtype=np.int64)
eq = np.array([[relation(r, s) == 'same ray' for s in range(12)] for r in range(12)])
co = np.array([[relation(r, s) == 'same coset' for s in range(12)] for r in range(12)])
check(Kmat.sum(1).tolist() == [10] * 12, 'row sums of (2,1,0) are 10')
# ray assignments of a,b,c,x,y,z with non-zero product of the three (2,1,0) edges, for a fixed ray of a;
# one ray of a is enough by the transitive ray symmetry, which is checked below for a second ray
pairs = [(r, s) for r in range(12) for s in range(12) if Kmat[r, s]]
b_, y_ = np.array(pairs).T
c_, z_ = np.array(pairs).T


def table(a):
    xs = np.nonzero(Kmat[a])[0]
    X, B, C = np.meshgrid(xs, np.arange(len(pairs)), np.arange(len(pairs)), indexing='ij')
    X, B, C = X.ravel(), B.ravel(), C.ravel()
    col = {'a': np.full(X.shape, a), 'x': X, 'b': b_[B], 'y': y_[B], 'c': c_[C], 'z': z_[C]}
    w = Kmat[a, X] * Kmat[b_[B], y_[B]] * Kmat[c_[C], z_[C]]
    return col, w


def sums(p, col, w):
    keep = np.ones(w.shape, bool)
    for blk in p:
        blk = sorted(blk)
        for v in blk[1:]:
            keep &= col[blk[0]] == col[v]
    w = w[keep]
    a, b, c = (col[t][keep] for t in 'abc')
    pr = ((a, b), (a, c), (b, c))
    s0 = [int(w[eq[u, v]].sum()) for u, v in pr]
    s2 = [int(w[co[u, v]].sum()) for u, v in pr]
    q = int(w[co[a, b] & co[a, c] & co[b, c]].sum())
    return [int(w.sum()), q] + s0 + s2


T0 = table(0)
ST = [[12 * v for v in sums(p, *T0)] for p in PART]
T7 = table(7)
check(all(sums(p, *T7) == [v // 12 for v in ST[i]] for i, p in enumerate(PART) if i % 7 == 0), 'the sums do not depend on the ray of the first terminal (every seventh partition)')
mass = [s[0] for s in ST]
check(min(mass) > 0, 'every partition has positive mass (smallest %d)' % min(mass))
check(ST[IDX[parse('a|b|c|x|y|z')]][0] == 12 ** 3 * 1000, 'finest partition: mass 12^3 10^3')

# ------------------------------------------------------------- multipliers
with open(os.path.join(HERE, 'radial-cone-six-mark-certificate.json')) as fh:
    DATA = json.load(fh)
QBAR = Fr(DATA['bound'])
check(QBAR == Fr(40329, 10 ** 6), 'bound read from the file: 40329/1000000')
if BREAK == 'bound':
    QBAR = Fr('0.0403288')
S3 = [dict(zip(M, [M[i] for i in g] + [M[3 + i] for i in g])) for g in itertools.permutations(range(3))]


def act(p, g):
    return frozenset(frozenset(g[v] for v in b) for b in p)


# l: invariant under all six permutations; every partition must receive exactly one value
ell = [None] * 203
for t, v in DATA['l'].items():
    for g in S3:
        i = IDX[act(parse(t), g)]
        if ell[i] is not None and ell[i] != Fr(v):
            raise SystemExit('inconsistent l')
        ell[i] = Fr(v)
check(None not in ell and min(ell) > 0, 'l has a value on all 203 partitions, all positive, between %s and %s' % (min(ell), max(ell)))
# beta, gamma for the pair ab, invariant under a<->b; the other pairs by relabelling
SWAP = [g for g in S3 if g['c'] == 'c']


def pair_forms(name):
    base = [None] * 203
    for t, v in DATA[name].items():
        for g in SWAP:
            i = IDX[act(parse(t), g)]
            if base[i] is not None and base[i] != Fr(v):
                raise SystemExit('inconsistent ' + name)
            base[i] = Fr(v)
    if None in base:
        raise SystemExit('missing ' + name)
    out = {}
    for g in S3:
        pr = ''.join(sorted(g['a'] + g['b']))
        f = [None] * 203
        for i, p in enumerate(PART):
            f[IDX[act(p, g)]] = base[i]
        if out.setdefault(pr, f) != f:
            raise SystemExit('not symmetric ' + name)
    return out


BETA, GAMMA = pair_forms('beta_ab'), pair_forms('gamma_ab')
check(sorted(BETA) == ['ab', 'ac', 'bc'] == sorted(GAMMA), 'beta and gamma defined for the three pairs')

# ------------------------------------------------------------- the inequalities, from the wording of Lemma 12
items = DATA['inequalities']
fam = {'pos': 0, 'neg': 0, 'self': 0}
form_ok = True
seen = set()
for it in items:
    R = parse(it['wiring'])
    (i, j), (k, l) = it['events']
    fam[it['kind']] += 1
    ok = Fr(it['multiplier']) > 0 and i != j and k != l
    if it['kind'] == 'pos':                       # family 1: {i~j}, {k~l} positively correlated
        ok &= set(it) == {'kind', 'wiring', 'events', 'multiplier'}
    elif it['kind'] == 'neg':                     # family 2: given s !~ t, {s~j}, {t~l} negatively correlated
        s, t = it['apart']
        ok &= s != t and i == s and k == t and not together(R, s, t)
    elif it['kind'] == 'self':                    # family 3: given s !~ t, {s~j}, {s~l} positively correlated
        s, t = it['apart']
        ok &= s != t and i == s and k == s and j != l and not together(R, s, t)
    else:
        ok = False
    form_ok &= ok
    seen.add(json.dumps([it['kind'], it['wiring'], it.get('apart'), it['events']]))
check(form_ok and len(seen) == len(items) == 41, 'each of the %d entries is literally an instance of Lemma 12, all distinct: %s' % (len(items), fam))
if BREAK == 'drop':
    items = items[1:]

# common integer scale
SC = 10 ** 24


def big(x):
    x = Fr(x) * SC
    if x.denominator != 1:
        raise SystemExit('scale')
    return x.numerator


Q = np.zeros((203, 203), dtype=object)            # Phi(p) = sum_{ij} Q[i,j] p_i p_j ; everything times 300 * den(qbar) * SC


def addprod(u, v, f=1):
    global Q
    iu = [i for i, a in enumerate(u) if a]
    iv = [i for i, a in enumerate(v) if a]
    if iu and iv:
        Q[np.ix_(iu, iv)] += np.multiply.outer(np.array([u[i] for i in iu], dtype=object) * f, np.array([v[i] for i in iv], dtype=object))


qn, qd = QBAR.numerator, QBAR.denominator
den = 300 * qd
addprod([big(e) * m for e, m in zip(ell, mass)], [300 * (qn * s[0] - qd * s[1]) for s in ST])
for n, pr in enumerate(('ab', 'ac', 'bc')):
    lam = [Fr(s[2 + n]) - Fr(s[5 + n], 3) - Fr(s[0], 25) for s in ST]                                  # N_Lambda - Z/25
    mm = [Fr(1, 2) * (4 * s[5 + n] - s[0] + 3 * (Fr(s[2 + n]) - Fr(s[5 + n], 3))) - Fr(s[0], 100) for s in ST]   # N_M - Z/100
    addprod([big(e) * m for e, m in zip(BETA[pr], mass)], [int(x * den) if (x * den).denominator == 1 else 1 / 0 for x in lam])
    addprod([big(e) * m for e, m in zip(GAMMA[pr], mass)], [int(x * den) if (x * den).denominator == 1 else 1 / 0 for x in mm])


def event_forms(it, g):
    """linear forms in p of the probabilities (times the partition function) needed by the inequality"""
    R = act(parse(it['wiring']), g)
    (i, j), (k, l) = [[g[c] for c in e] for e in it['events']]
    apart = [g[c] for c in it['apart']] if 'apart' in it else None
    P = {'ef': [0] * 203, 'e': [0] * 203, 'f': [0] * 203, '1': [0] * 203}
    for n, p in enumerate(PART):
        c = coarsen(p, R)
        if apart and together(c, *apart):
            continue
        w = 12 ** len(c)
        E, F = together(c, i, j), together(c, k, l)
        P['1'][n] = w
        if E:
            P['e'][n] = w
        if F:
            P['f'][n] = w
        if E and F:
            P['ef'][n] = w
    return P


for it in items:
    mu = big(it['multiplier'])
    for g in S3:
        P = event_forms(it, g)
        sign = -1 if it['kind'] == 'neg' else 1   # B = sign * ( P(ef) P(1) - P(e) P(f) )
        if BREAK == 'sign' and it['kind'] != 'pos':
            sign = -sign
        addprod(P['ef'], P['1'], -sign * mu * den)
        addprod(P['e'], P['f'], sign * mu * den)
SYM = Q + Q.T
low = None
nbad = 0
for i in range(203):
    for j in range(i, 203):
        c = SYM[i, j] if i != j else Q[i, i]
        nbad += c <= 0
        r = Fr(int(c), den * SC * mass[i] * mass[j] * (2 if i != j else 1))
        if low is None or r < low[0]:
            low = (r, i, j)
name = lambda p: '|'.join(sorted(''.join(sorted(b)) for b in p))
check(nbad == 0, 'all 203*204/2 = %d coefficients of Phi are positive (%d are not)' % (203 * 204 // 2, nbad))
if not nbad:
    eps = low[0]
    print('       smallest coefficient relative to the masses: %.4e at (%s, %s)' % (float(eps), name(PART[low[1]]), name(PART[low[2]])))
    # Phi(p) >= eps * Z(p)^2 and l(p) <= max(l) Z(p), hence q <= qbar - eps/max(l) for every graph with exact tables
    print('       uniform version: q <= qbar - %.4e = %.12f' % (float(eps / max(ell)), float(QBAR - eps / max(ell))))
    check(eps > 0 and max(ell) > 0, 'so the supremum is strictly below qbar as well')
# tables that hold only approximately: q <= qbar + C_L sum |Lambda_ts - 1/25| + C_M sum |M_ts - 1/100|
CL = max(abs(b) / e for f in BETA.values() for b, e in zip(f, ell))
CM = max(abs(b) / e for f in GAMMA.values() for b, e in zip(f, ell))
print('       approximate tables: q <= qbar + C_L sum|Lambda-1/25| + C_M sum|M-1/100|, finite because l > 0 on all partitions: C_L = %.1f, C_M = %.1f' % (float(CL), float(CM)))
print('RESULT: ' + ('FAILED' if FAILS else 'as stated'))
sys.exit(1 if FAILS else 0)
