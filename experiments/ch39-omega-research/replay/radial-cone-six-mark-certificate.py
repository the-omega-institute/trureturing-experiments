#!/usr/bin/env python3
"""Exact check of the six-mark certificate: q < 0.040329 for every graph with at most one y>z edge per terminal.

Marks: terminals a,b,c and hosts x,y,z; the edges a-x, b-y, c-z are (2,1,0), every other edge is of same-ray type (x,y,y).
Expanding the same-ray edges into open sets gives a non-negative weight p(P) for each of the 203 ways P in which the
six marks can be connected.  The file radial-cone-six-mark-certificate.json holds multipliers l > 0, mu > 0 and beta, gamma of either sign such that

  l(p) (qbar Z - N_q) + sum over pairs [ beta(p) (N_Lambda - Z/25) + gamma(p) (N_M - Z/100) ] - sum mu_i B_i(p)

is a quadratic form in p with strictly positive coefficients.  Each B_i(p) >= 0 is a correlation inequality.  With exact
tables the middle terms vanish, hence q < qbar.

Everything in parts A-C is integer arithmetic (standard library only).  Parts D, E test the ingredients on small graphs.
usage: radial-cone-six-mark-certificate.py [--quick] [--break=bound|multiplier|sign]
"""
import itertools, json, os, random, sys, time
from fractions import Fraction as Fr
from decimal import Decimal

ARGS = sys.argv[1:]
QUICK = '--quick' in ARGS
BREAK = next((a.split('=')[1] for a in ARGS if a.startswith('--break=')), '')
if any(a not in ('--quick', '--break=bound', '--break=multiplier', '--break=sign') for a in ARGS):
    sys.exit('unknown option; see the docstring')
MARKS = 'abcxyz'
fails = 0


def check(ok, text):
    global fails
    fails += not ok
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)


# ---------------------------------------------------------------- patterns
def canon(labels):
    seen = {}
    return tuple(seen.setdefault(v, len(seen)) for v in labels)


PATTERNS = sorted({canon(t) for t in itertools.product(range(6), repeat=6)})
INDEX = {p: i for i, p in enumerate(PATTERNS)}
N = len(PATTERNS)


def parse(text):
    lab = [None] * 6
    for k, block in enumerate(text.split('|')):
        for ch in block:
            lab[MARKS.index(ch)] = k
    return canon(lab)


def join(p, r):
    """finest pattern coarser than both"""
    lab = list(p)
    for i in range(6):
        for j in range(i):
            if r[i] == r[j] and lab[i] != lab[j]:
                old, new = lab[i], lab[j]
                lab = [new if v == old else v for v in lab]
    return canon(lab)


# ---------------------------------------------------------------- rays
def rel(r, s):
    return 0 if r == s else (2 if r // 4 == s // 4 else 1)


REL = [[rel(r, s) for s in range(12)] for r in range(12)]
K = [[(2, 1, 0)[REL[r][s]] for s in range(12)] for r in range(12)]
PAIRS = ((0, 1), (0, 2), (1, 2))


def stats(p):
    """(mass, number for q, s0 of the three pairs, s2 of the three pairs), summed over the rays of the blocks"""
    m = max(p) + 1
    out = [0] * 8
    order = [(t, p[t], p[3 + t]) for t in range(3)]
    for rest in itertools.product(range(12), repeat=m - 1):
        s = (0,) + rest                     # the symmetry group is transitive on rays: fix the first block
        w = 1
        for _, u, v in order:
            w *= K[s[u]][s[v]]
            if not w:
                break
        if not w:
            continue
        a, b, c = s[p[0]], s[p[1]], s[p[2]]
        r = (REL[a][b], REL[a][c], REL[b][c])
        out[0] += w
        if r == (2, 2, 2):
            out[1] += w
        for k in range(3):
            if r[k] == 0:
                out[2 + k] += w
            elif r[k] == 2:
                out[5 + k] += w
    return tuple(12 * v for v in out)


t0 = time.time()
print('== A. the 203 patterns')
check(N == 203, f'{N} partitions of six marks')
STATS = [stats(p) for p in PATTERNS]
empty = INDEX[(0, 1, 2, 3, 4, 5)]
check(STATS[empty][0] == 12 ** 3 * 10 ** 3 and Fr(STATS[empty][1], STATS[empty][0]) == Fr(1, 24),
      'no merge: mass 12^3*10^3, q = 1/24')
hub = INDEX[parse('a|b|c|xyz')]
check(Fr(STATS[hub][1], STATS[hub][0]) == Fr(6, 125), 'x=y=z: three (2,1,0) arms, q = 6/125')

# ---------------------------------------------------------------- the certificate
DATA = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'radial-cone-six-mark-certificate.json')))
D = 10 ** 30                                # common denominator of all multipliers


def num(text):
    v = Fr(Decimal(text)) * D
    if v.denominator != 1:
        raise ValueError(text)
    return v.numerator


GROUP = [g + tuple(3 + i for i in g) for g in itertools.permutations(range(3))]     # permutations of the terminals


def image(p, g):
    """relabel: mark v becomes mark g[v]"""
    lab = [None] * 6
    for v in range(6):
        lab[g[v]] = p[v]
    return canon(lab)


def spread(table, group):
    f = [None] * N
    for text, value in table.items():
        for g in group:
            i = INDEX[image(parse(text), g)]
            v = num(value)
            if f[i] is not None and f[i] != v:
                raise ValueError('inconsistent value at ' + text)
            f[i] = v
    if None in f:
        raise ValueError('pattern without a value')
    return f


SWAP_AB = [g for g in GROUP if g[2] == 2]
L = spread(DATA['l'], GROUP)
BETA, GAMMA = {}, {}
for name, store in (('beta_ab', BETA), ('gamma_ab', GAMMA)):
    base = spread(DATA[name], SWAP_AB)
    for g in GROUP:
        pair = tuple(sorted((g[0], g[1])))
        f = [None] * N
        for i, p in enumerate(PATTERNS):
            f[INDEX[image(p, g)]] = base[i]
        if pair in store and store[pair] != f:
            raise ValueError('table multipliers are not symmetric')
        store[pair] = f
QBAR = Fr(DATA['bound'])
if BREAK == 'bound':
    QBAR = Fr('0.0403288')                  # just below the value reached by the four-switch family


def forms(item, g):
    """the four linear forms v0..v3 (integer coefficients) with B = v0*v1 - v2*v3 >= 0, after relabelling by g"""
    w = image(parse(item['wiring']), g)
    ev = [tuple(g[MARKS.index(c)] for c in e) for e in item['events']]
    v = [[0] * N for _ in range(4)]
    for i, p in enumerate(PATTERNS):
        j = join(p, w)
        c = 12 ** (max(j) + 1)
        e, f = (j[ev[0][0]] == j[ev[0][1]]), (j[ev[1][0]] == j[ev[1][1]])
        if item['kind'] == 'pos':
            k = 0 if e and f else 1 if not e and not f else 2 if e else 3
        else:
            s, t = (g[MARKS.index(c)] for c in item['apart'])
            if j[s] == j[t]:
                continue
            both, none = e and f, not e and not f
            if item['kind'] == 'self':
                k = 0 if both else 1 if none else 2 if e else 3
            else:
                k = 2 if both else 3 if none else 0 if e else 1
        v[k][i] = c
    return v


def well_formed(item):
    if item['kind'] == 'pos':
        return len(item['events']) == 2
    s, t = item['apart']
    e, f = item['events']
    return (e[0] == s and f[0] == t) if item['kind'] == 'neg' else (e[0] == s and f[0] == s)


print('== B. the quadratic form')
items = DATA['inequalities']
check(all(well_formed(i) for i in items) and all(num(i['multiplier']) > 0 for i in items),
      f"{len(items)} inequalities: " + ', '.join(f"{sum(i['kind'] == k for i in items)} {k}" for k in ('pos', 'neg', 'self')))
if BREAK == 'multiplier':
    items = items[1:]
if BREAK == 'sign':
    items = [dict(i, kind={'neg': 'self', 'self': 'neg', 'pos': 'pos'}[i['kind']]) for i in items]
mass = [s[0] for s in STATS]
check(min(L) > 0, f'l is positive on every pattern, smallest value {float(Fr(min(L), D)):.4g}')
# integer version: multiply the whole form by 300 * den(qbar)
den = 300 * QBAR.denominator
COEF = [[0] * N for _ in range(N)]          # COEF[i][j] = coefficient of p_i p_j as an ordered product


def add(u, v, factor=1):
    vv = [(j, x) for j, x in enumerate(v) if x]
    for i, a in enumerate(u):
        if a:
            row, a = COEF[i], a * factor
            for j, x in vv:
                row[j] += a * x


add([a * m for a, m in zip(L, mass)], [300 * (QBAR.numerator * s[0] - QBAR.denominator * s[1]) for s in STATS])
for k, pair in enumerate(PAIRS):
    # 300(N_Lambda - Z/25) = 300 s0 - 100 s2 - 12 Z ;  300(N_M - Z/100) = 450 s0 + 450 s2 - 153 Z
    add([a * m for a, m in zip(BETA[pair], mass)], [QBAR.denominator * (300 * s[2 + k] - 100 * s[5 + k] - 12 * s[0]) for s in STATS])
    add([a * m for a, m in zip(GAMMA[pair], mass)], [QBAR.denominator * (450 * s[2 + k] + 450 * s[5 + k] - 153 * s[0]) for s in STATS])
for item in items:
    mu = num(item['multiplier'])
    for g in GROUP:
        v = forms(item, g)
        add(v[0], v[1], -mu * den)
        add(v[2], v[3], mu * den)
bad, small = 0, None
for i in range(N):
    for j in range(i, N):
        c = COEF[i][j] + COEF[j][i] if i != j else COEF[i][i]
        bad += c <= 0
        r = Fr(c, den * D * mass[i] * mass[j] * (2 if i != j else 1))
        small = r if small is None or r < small else small
check(bad == 0, f'{N * (N + 1) // 2} coefficients, {bad} not positive; smallest, relative to the masses, {float(small):.3e}')
if not bad:
    print(f'       hence exact tables imply q < {DATA["bound"]}')


print('== C. the four-switch point')
s, sw = Fr('213.4257609277874'), Fr('0.3250276579847382')
p = [Fr(0)] * N
switch = [(parse('a|b|c|xyz'), s), (parse('ayz|b|c|x'), sw), (parse('a|bxz|c|y'), sw), (parse('a|b|cxy|z'), sw)]
for on in itertools.product((0, 1), repeat=4):
    w, pat = Fr(1), (0, 1, 2, 3, 4, 5)
    for o, (r, x) in zip(on, switch):
        if o:
            w, pat = w * x, join(pat, r)
    p[INDEX[pat]] += w
Z = sum(st[0] * w for st, w in zip(STATS, p))
q = sum(st[1] * w for st, w in zip(STATS, p)) / Z
lam = sum((st[2] - Fr(st[5], 3)) * w for st, w in zip(STATS, p)) / Z
mu_ = sum(Fr(3 * (st[2] + st[5]) - st[0], 2) * w for st, w in zip(STATS, p)) / Z
check(abs(lam - Fr(1, 25)) < Fr(1, 10 ** 11) and abs(mu_ - Fr(1, 100)) < Fr(1, 10 ** 11) and Fr('0.04032882') < q < Fr('0.04032883'),
      f'(s, p) = ({float(s)}, {float(sw)}): Lambda = {float(lam):.12f}, M = {float(mu_):.12f}, q = {float(q):.10f}')
check(q < QBAR and QBAR - q < Fr(2, 10 ** 7), f'the bound exceeds it by {float(QBAR - q):.2e}')

print('== D. the correlation inequalities on small graphs (exact)')
rng = random.Random(20261224)


def weights(edges, nv):
    """p for a same-ray graph on the marks 0..5 and hidden vertices 6..nv-1; edges (u, v, weight)"""
    p = [Fr(0)] * N
    for on in itertools.product((0, 1), repeat=len(edges)):
        lab, w = list(range(nv)), Fr(1)
        for o, (u, v, x) in zip(on, edges):
            if o:
                w *= x
                if lab[u] != lab[v]:
                    old, new = lab[u], lab[v]
                    lab = [new if t == old else t for t in lab]
        p[INDEX[canon(lab[:6])]] += w * 12 ** (len(set(lab)) - len(set(lab[:6])))
    return p


ALL = []                                    # every member of the three families, one per event pair and wiring
for w in PATTERNS:
    for e in itertools.combinations(range(6), 2):
        for f in itertools.combinations(range(6), 2):
            if e < f:
                ALL.append(('pos', w, None, e, f))
    for a, b in itertools.permutations(range(6), 2):
        if w[a] == w[b]:
            continue
        for u in range(6):
            for v in range(6):
                if u not in (a, b) and v not in (a, b):
                    if a < b:
                        ALL.append(('neg', w, (a, b), (a, u), (b, v)))
                    if u < v:
                        ALL.append(('self', w, (a, b), (a, u), (a, v)))
JOIN = {}


def test(p, member):
    kind, w, apart, e, f = member
    if w not in JOIN:
        JOIN[w] = [join(q, w) for q in PATTERNS]
    v = [0, 0, 0, 0]
    for x, j in zip(p, JOIN[w]):
        if not x or (apart and j[apart[0]] == j[apart[1]]):
            continue
        a, b = j[e[0]] == j[e[1]], j[f[0]] == j[f[1]]
        v[0 if a and b else 1 if not a and not b else 2 if a else 3] += x * 12 ** (max(j) + 1)
    d = v[0] * v[1] - v[2] * v[3]
    return -d if kind == 'neg' else d


graphs, tested, worst, same, lowest = (6 if QUICK else 30), 0, None, True, None
FORMS = [(i, num(i['multiplier']), g, forms(i, g)) for i in items for g in GROUP]
for _ in range(graphs):
    nv = rng.choice((6, 7, 8))
    pool = list(itertools.combinations(range(nv), 2))
    edges = [(u, v, Fr(rng.choice((1, 1, 2, 5, 20, 100)), rng.choice((1, 3, 10, 30)))) for u, v in rng.sample(pool, rng.randint(6, 9))]
    p = weights(edges, nv)
    tot = sum(p)
    p = [x / tot for x in p]
    used = [m for m in ALL if rng.random() < (0.01 if QUICK else 0.03)]
    for m in used:
        d = test(p, m)
        tested += 1
        worst = d if worst is None or d < worst else worst
    z = sum(st[0] * w for st, w in zip(STATS, p))
    # the identity behind part B, evaluated at p: left side from the tables, right side from the coefficients
    dot = lambda f: sum(x * y for x, y in zip(f, p) if y)
    lp = dot([x * m for x, m in zip(L, mass)])
    left = lp * (QBAR * z - dot([st[1] for st in STATS]))
    for k, pair in enumerate(PAIRS):
        s0, s2 = dot([st[2 + k] for st in STATS]), dot([st[5 + k] for st in STATS])
        left += dot([x * m for x, m in zip(BETA[pair], mass)]) * (s0 - s2 / 3 - z / 25)
        left += dot([x * m for x, m in zip(GAMMA[pair], mass)]) * (Fr(3, 2) * (s0 + s2) - z / 2 - z / 100)
    right = Fr(sum(p[i] * p[j] * COEF[i][j] for i in range(N) if p[i] for j in range(N) if p[j]), den)
    for item, mu, g, v in FORMS:
        w = [dot(f) for f in v]
        right += mu * (w[0] * w[1] - w[2] * w[3])
    same = same and left == right
    lowest = left / (z * lp) if lowest is None else min(lowest, left / (z * lp))
check(worst >= 0, f'{graphs} random graphs with up to two hidden vertices, {tested} inequalities, none violated')
check(same, 'the identity of part B holds exactly on these graphs')
check(lowest > 0, f'qbar - q + (table terms) is positive on them, smallest value {float(lowest):.2e}')

print('== E. patterns against a direct sum over rays (exact)')
for trial in range(1 if QUICK else 3):
    edges = [(u, v, Fr(rng.randint(1, 9), rng.randint(1, 4))) for u, v in rng.sample(list(itertools.combinations(range(6), 2)), 6)]
    hidden = [(u, 6, Fr(rng.randint(1, 9), rng.randint(1, 4))) for u in rng.sample(range(6), 3)] if trial == 2 else []
    p = weights(edges + hidden, 6 + bool(hidden))
    want = [sum(st[k] * w for st, w in zip(STATS, p)) for k in range(8)]
    got = [0] * 8
    scale = 1
    for _, _, x in edges + hidden:
        scale *= x.denominator
    ints = [(u, v, x.denominator + x.numerator, x.denominator) for u, v, x in edges]
    outer = [(u, x.denominator + x.numerator, x.denominator) for u, _, x in hidden]
    for rest in itertools.product(range(12), repeat=5):
        r = (0,) + rest
        w = K[r[0]][r[3]]
        if w:
            w *= K[r[1]][r[4]]
        if w:
            w *= K[r[2]][r[5]]
        if not w:
            continue
        for u, v, same, other in ints:
            w *= same if r[u] == r[v] else other
        if outer:                           # sum over the ray of the hidden vertex
            total = 0
            for ray in range(12):
                y = 1
                for u, same, other in outer:
                    y *= same if r[u] == ray else other
                total += y
            w *= total
        t = (REL[r[0]][r[1]], REL[r[0]][r[2]], REL[r[1]][r[2]])
        got[0] += w
        if t == (2, 2, 2):
            got[1] += w
        for k in range(3):
            if t[k] == 0:
                got[2 + k] += w
            elif t[k] == 2:
                got[5 + k] += w
    check(all(Fr(12 * g, scale) == w for g, w in zip(got, want)), f"graph {trial + 1}{' with a hidden vertex' if hidden else ''}: mass, q, same-ray and same-coset sums agree")

print(f'time {time.time() - t0:.0f} s')
print('RESULT: ' + ('as stated' if not fails else 'FAILED'))
sys.exit(1 if fails else 0)
