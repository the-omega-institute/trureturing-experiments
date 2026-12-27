"""Checks for the note ch39-regge-zero-coupling-sign-certificate.md: zero-coupling shape means of the 4^4 Regge lattice.

    python3 checks.py                  run every check, one line per check, last line RESULT
    python3 checks.py --control        same checks with one deliberately wrong constant per family;
                                       every altered check has to fail, the last line is RESULT: FAILED

Needs numpy, sympy, mpmath, the modules pair_ratio.py and leaf_check.py and these data files next to it:
    ais_runs.txt      log weights of the sixteen annealed runs
    simp.i32 val.i32  the lattice those runs read (written by ../mk_lattice.py)
    ais_second.txt    log weights of the second annealing program (ais_second.py)
    cert_run.txt      one line per slice of the certificate run
    base_points.f64   accepted base points, ten doubles each (this and the next two are written by ../cert3/mk_final.py)
    logw0.f64         their log weights from the first program
    xbar.f64          averaged ratio of every pair
    leaves.f64        a random sample of leaves with their envelopes (written by ../cert3/bin/dumpleaf)
Checks marked exact use integers, fractions or sympy.
"""
import math
import os
import random
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from itertools import combinations, permutations, product

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CONTROL = '--control' in sys.argv
RESULTS = []
ALTERED = []


def report(name, ok, text, altered=False):
    """altered: this check uses a deliberately wrong constant when the program runs with --control"""
    RESULTS.append(bool(ok))
    if CONTROL and altered:
        ALTERED.append(not ok)
    print(f"[{'ok' if ok else 'FAILED'}]{' (altered)' if CONTROL and altered else ''} {name}: {text}", flush=True)


# ------------------------------------------------------------------ lattice (own construction)
L = 4
SITES = list(product(range(L), repeat=4))
RANK = {s: i for i, s in enumerate(SITES)}
GEN = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (3, 3, 3, 3)]  # five steps, sum zero mod 4
PAIRS = list(combinations(range(5), 2))
SHORT_PAIRS = {(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)}


def add(a, b):
    return tuple((x + y) % L for x, y in zip(a, b))


def build(length=4):
    sites = list(product(range(length), repeat=4))
    simp = []
    for s in sites:
        for p in permutations(range(4)):
            path = [s]
            for ax in p:
                t = list(path[-1])
                t[ax] = (t[ax] + 1) % length
                path.append(tuple(t))
            simp.append(tuple(path))
    return simp


SIMP = build()
EDGE = {}
SE = []            # ten edge indices per simplex, order of PAIRS
KIND = {}          # edge -> True when short
for path in SIMP:
    row = []
    for i, j in PAIRS:
        key = frozenset((path[i], path[j]))
        e = EDGE.setdefault(key, len(EDGE))
        KIND[e] = (i, j) in SHORT_PAIRS
        row.append(e)
    SE.append(row)
INC = defaultdict(list)
for s, row in enumerate(SE):
    for e in row:
        INC[e].append(s)


def check_lattice():
    hinge = Counter()
    for path in SIMP:
        for t in combinations(range(5), 3):
            hinge[frozenset(path[k] for k in t)] += 1
    val = Counter(hinge.values())
    short = [e for e in KIND if KIND[e]]
    long_ = [e for e in KIND if not KIND[e]]
    inc = (set(len(INC[e]) for e in short), set(len(INC[e]) for e in long_))
    nb = (set(len({f for s in INC[e] for f in SE[s]}) - 1 for e in short),
          set(len({f for s in INC[e] for f in SE[s]}) - 1 for e in long_))
    ok = (len(SIMP), len(EDGE), len(short), len(long_)) == (6144, 3840, 1280, 2560)
    ok &= val == Counter({4: 7680, 6: 5120}) and inc == ({24}, {12}) and nb == ({64}, {34})
    report('lattice (exact)', ok, f'6144 simplices, 3840 edges = {len(short)} short + {len(long_)} long, hinges by valence {dict(val)}, '
           f'simplices per edge {inc}, neighbours per edge {nb}')


def check_symmetry():
    def matrix_action(images):
        """linear map of (Z/4)^4 sending the first four steps to the given vectors"""
        def f(x):
            out = (0, 0, 0, 0)
            for c, v in zip(x, images):
                out = add(out, tuple(c * t for t in v))
            return out
        return f
    simp_sets = {frozenset(p): k for k, p in enumerate(SIMP)}
    linear = []
    for p in permutations(range(5)):
        for sgn in (1, 3):
            linear.append([tuple(sgn * t % L for t in GEN[p[k]]) for k in range(4)])
    distinct = len({tuple(m) for m in linear})
    base = SIMP[0]
    preserved = True
    orbit = set()
    stab = set()
    for m in linear:
        f = matrix_action(m)
        img = [f(x) for x in SITES]
        table = dict(zip(SITES, img))
        # the linear part has to preserve the set of simplices; translations do so by construction
        for q in SIMP[:24]:                      # one simplex for every coordinate order, all others are translates
            preserved &= frozenset(table[x] for x in q) in simp_sets
        im0 = [table[x] for x in base]
        for c in SITES:
            im = [add(x, c) for x in im0]
            k = simp_sets.get(frozenset(im))
            orbit.add(k)
            if k == 0:
                stab.add(tuple(base.index(x) for x in im))
    dihedral = set()
    for r in range(5):
        for refl in (1, -1):
            dihedral.add(tuple((refl * k + r) % 5 for k in range(5)))
    ok = preserved and distinct == 240 and len(orbit) == 6144 and None not in orbit and stab == dihedral
    report('symmetry (exact)', ok, f'{distinct} linear maps x 256 translations = {distinct * 256} symmetries, orbit of one simplex {len(orbit)}, '
           f'stabiliser = dihedral group of the 5-cycle 0-1-2-3-4, order {len(stab)}')


# ------------------------------------------------------------------ route 1: concavity
def check_route1():
    q = {p: sp.Symbol('q%d%d' % p, positive=True) for p in PAIRS}
    E = lambda i, j: 0 if i == j else q[(min(i, j), max(i, j))]
    G = sp.Matrix(4, 4, lambda a, b: (E(0, a + 1) + E(0, b + 1) - E(a + 1, b + 1)) / 2)
    d = sp.expand(G.det())
    t = q[(0, 1)]
    x, y, z = q[(2, 3)], q[(2, 4)], q[(3, 4)]
    A2 = (2 * (x * y + y * z + z * x) - x ** 2 - y ** 2 - z ** 2) / 16
    lead = sp.Poly(d, t).coeffs()[0]
    dp = sp.diff(d, t)
    K = d + dp ** 2 / (4 * A2)
    sign = 1 if not CONTROL else -1
    ok = sp.Poly(d, t).degree() == 2 and sp.simplify(lead + A2) == 0
    ok &= sp.simplify(sp.diff(K, t)) == 0
    diff = sp.diff(sp.sqrt(d), t, 2) + sign * A2 * K / d ** sp.Rational(3, 2)
    point = {v: 1 + sp.Rational(k, 97) for k, v in enumerate(q.values())}
    ok &= abs(sp.N(diff.subs(point), 30)) < sp.Float('1e-20') and sp.simplify(diff) == 0      # numerical screen first
    report('route 1 identity (exact)', ok, "det G = K - 4A^2(c-t/2)^2 in one squared edge t, (sqrt det)'' = -A^2 K/det^(3/2), K = det + det'^2/(4A^2) >= det", altered=True)
    one = {s: 1 for s in q.values()}
    f = sp.sqrt(d) / 24
    f1 = sp.simplify(sp.diff(f, t).subs(one))
    f2 = sp.simplify(sp.diff(f, t, 2).subs(one))
    p = sp.Symbol('p', real=True)
    disc = sp.simplify(sp.discriminant(sp.expand(24 * (p ** 2 * (f1 + f2) - p * f1) + p - 1), p))
    ok = f1 == sp.sqrt(5) / 480 and f2 == -sp.sqrt(5) / 150 and disc == sp.Rational(81, 80) - 27 * sp.sqrt(5) / 50 and disc < 0
    report('route 1 at equal edges (exact)', ok, f"f'(1) = {f1}, f''(1) = {f2}; coordinates q = y^p on short edges: discriminant {disc} = {float(disc):.4f} < 0")


# ------------------------------------------------------------------ route 2: elimination width
def edge_graph(length):
    simp = build(length)
    rank = {x: k for k, x in enumerate(product(range(length), repeat=4))}
    n = 15 * len(rank)
    adj = [0] * n
    for path in simp:
        es = []
        for i, j in PAIRS:           # edge = (set of crossed axes, start vertex)
            mask = sum(1 << k for k in range(4) if path[i][k] != path[j][k])
            es.append((mask - 1) * len(rank) + rank[path[i]])
        m = 0
        for e in es:
            m |= 1 << e
        for e in es:
            adj[e] |= m
    return [adj[e] & ~(1 << e) for e in range(n)]


def contraction_degeneracy(adj):
    """repeatedly contract a vertex of minimum degree into the neighbour with fewest common neighbours"""
    adj = list(adj)
    alive = (1 << len(adj)) - 1
    best_lb = 0
    for _ in range(len(adj) - 1):
        a, bd, bv = alive, None, None
        while a:
            v = (a & -a).bit_length() - 1
            a &= a - 1
            dv = adj[v].bit_count()
            if bd is None or dv < bd:
                bd, bv = dv, v
        best_lb = max(best_lb, bd)
        nb = adj[bv]
        if nb:
            x, bc, bu = nb, None, None
            while x:
                u = (x & -x).bit_length() - 1
                x &= x - 1
                c = (adj[u] & nb).bit_count()
                if bc is None or c < bc:
                    bc, bu = c, u
            merged = (adj[bu] | nb) & ~(1 << bu) & ~(1 << bv)
            x = nb
            while x:
                w = (x & -x).bit_length() - 1
                x &= x - 1
                adj[w] &= ~(1 << bv)
                if w != bu:
                    adj[w] |= 1 << bu
            adj[bu] = merged
        adj[bv] = 0
        alive &= ~(1 << bv)
    return best_lb


def check_route2():
    out = []
    for length, want in ((2, 57), (3, 105), (4, 175)):
        adj = edge_graph(length)
        out.append((length, len(adj), contraction_degeneracy(adj), want))
    report('route 2 (exact)', all(a >= b for *_, a, b in out), 'treewidth of the edge-interaction graph is at least '
           + ', '.join(f'{lb} for L={le} ({n} edges)' for le, n, lb, _ in out))


# ------------------------------------------------------------------ route 3: conditional laws
def det4(G):
    a, b, c, d = G
    m = lambda r, s, i, j: r[i] * s[j] - r[j] * s[i]
    return (m(a, b, 0, 1) * m(c, d, 2, 3) - m(a, b, 0, 2) * m(c, d, 1, 3) + m(a, b, 0, 3) * m(c, d, 1, 2)
            + m(a, b, 1, 2) * m(c, d, 0, 3) - m(a, b, 1, 3) * m(c, d, 0, 2) + m(a, b, 2, 3) * m(c, d, 0, 1))


def admissible(q):
    """exact admissibility of one simplex, ten squared lengths in the order of PAIRS"""
    M = [[Fr(0)] * 5 for _ in range(5)]
    for (i, j), v in zip(PAIRS, q):
        M[i][j] = M[j][i] = Fr(v)
    G = [[(M[0][a] + M[0][b] - M[a][b]) / 2 for b in range(1, 5)] for a in range(1, 5)]
    m1 = G[0][0]
    m2 = G[0][0] * G[1][1] - G[0][1] ** 2
    m3 = (G[0][0] * (G[1][1] * G[2][2] - G[1][2] ** 2) - G[0][1] * (G[0][1] * G[2][2] - G[1][2] * G[0][2])
          + G[0][2] * (G[0][1] * G[1][2] - G[1][1] * G[0][2]))
    d = det4(G)
    return m1 > 0 and m2 > 0 and m3 > 0 and d > 0 and d >= max(Fr(v) for v in q) ** 4 / 16


def exp_neg_bounds(x):
    """rational bounds of exp(-x) for a rational 0 <= x < 1"""
    s, term = Fr(1), Fr(1)
    lo = hi = Fr(1)
    for k in range(1, 14):
        term *= -x / k
        s += term
        lo, hi = min(s, s - term), max(s, s - term)
    return lo, hi


def check_route3():
    e = next(k for k in range(3840) if KIND[k])
    nb = sorted({f for s in INC[e] for f in SE[s]} - {e})

    def conf_ok(t, j=None, v=None, sims=None):
        val = lambda f: t if f == e else (v if f == j else Fr(1))
        return all(admissible([val(f) for f in SE[s]]) for s in (INC[e] if sims is None else sims))
    lo_t, hi_t = Fr(27, 200), Fr(3, 2)
    base = conf_ok(lo_t) and conf_ok(hi_t) and conf_ok(Fr(1))
    small = Fr(1, 6)
    a, b = Fr(69, 100), Fr(107, 100)
    good = 0
    for j in nb:
        whole = conf_ok(Fr(1), j, small, sorted(set(INC[e]) | set(INC[j])))
        good += whole and not conf_ok(a, j, small) and not conf_ok(b, j, small)
    report('route 3 supports (exact)', base and good == len(nb) == 64,
           f'equal background: t = q_e is admissible at 27/200, 1, 3/2; after moving any one of the {len(nb)} neighbours from 1 to 1/6 the configuration '
           f'stays admissible at t = 1 but not at 69/100 and 107/100 ({good} of {len(nb)}): both ends move inwards, no stochastic order')
    # all other edges one: 24 simplices, density exp(-sqrt(8t-3t^2)/4); mass of the window (a,b) from above, total mass from below
    r = Fr(20227, 10000)
    assert r * r <= 8 * a - 3 * a * a                       # sqrt(8t-3t^2) >= r on the window (increasing up to 4/3)
    s3 = Fr(577351, 1000000)
    assert 3 * s3 * s3 >= 1                                 # sqrt(8t-3t^2)/4 <= 1/sqrt3 <= s3 everywhere
    window = (b - a) * exp_neg_bounds(r / 4)[1]
    total = (hi_t - lo_t) * exp_neg_bounds(s3)[0]
    tv = 1 - window / total
    need = Fr(7, 10) if not CONTROL else Fr(8, 10)
    report('route 3 total variation (exact)', tv >= need, f'each single-neighbour influence is at least {float(tv):.4f} >= {float(need)}, '
           f'row sum of the interdependence matrix at least {float(64 * tv):.1f} > 1', altered=True)


# ------------------------------------------------------------------ threshold lemmas
def check_threshold():
    mp.iv.dps = 30
    ev = mp.exp(mp.loggamma(mp.mpf('1920.5')) - mp.loggamma(1920))
    g_ok, g_bad = mp.iv.mpf('0.84'), mp.iv.mpf('0.83')
    if CONTROL:
        g_ok = g_bad
    lhs = lambda g: g ** 3 * mp.iv.exp(g)
    bound = 27 * mp.iv.exp(-3)
    ok = lhs(g_ok).a > bound.b and lhs(g_bad).b < bound.a and abs(ev - mp.mpf('43.81495')) < mp.mpf('1e-5')
    report('free-energy criterion', ok, f'g^3 e^g > 27 e^-3 = {float(mp.mpf(bound.mid)):.5f} at g = {float(mp.mpf(g_ok.mid)):.2f} ({float(mp.mpf(lhs(g_ok).mid)):.5f}), fails at 0.83; E sqrt V = {mp.nstr(ev, 9)}', altered=True)
    # random laws of T: whenever E exp(aT) <= exp(-0.84), both E T and E T^3 have to be negative
    rng = np.random.default_rng(1)
    worst1 = worst3 = -1e300
    tested = 0
    g_test = 0.84 if not CONTROL else 0.2
    for _ in range(4000):
        n = int(rng.integers(2, 7))
        a = 10 ** rng.uniform(-1.5, 1.5)
        w = rng.dirichlet(np.full(n, rng.uniform(.2, 2)))
        x = rng.normal(size=n) * 10 ** rng.uniform(-1, 1) / a
        x += (-g_test - np.log(np.sum(w * np.exp(a * x)))) / a       # now E exp(aT) = exp(-g)
        worst1 = max(worst1, a * np.sum(w * x))
        worst3 = max(worst3, a ** 3 * np.sum(w * x ** 3))
        tested += 1
    # extremal two-point family: mass at -g' and at 3/a
    for up in np.linspace(.5, 6, 200):
        for p in np.logspace(-6, -.01, 200):
            rest = np.exp(-g_test) - p * np.exp(up)
            if rest <= 0:
                continue
            dn = np.log(rest / (1 - p))
            worst1 = max(worst1, p * up + (1 - p) * dn)
            worst3 = max(worst3, p * up ** 3 + (1 - p) * dn ** 3)
            tested += 1
    report('free-energy criterion on test laws', worst1 < 0 and worst3 < 0, f'{tested} laws with E exp(aT) = exp(-{g_test}): largest a E T {worst1:.4f}, largest a^3 E T^3 {worst3:.4f}', altered=True)
    # probability form: Pr(T > -a) < a^3/(98^3+a^3) forces both signs because T < 98
    rows = []
    ok = True
    for a in (27, 10, 5, 1):
        p = Fr(a ** 3, 98 ** 3 + a ** 3)
        q = p if not CONTROL else 2 * p
        third = -a ** 3 * (1 - q) + 98 ** 3 * q
        first = -a * (1 - q) + 98 * q
        ok &= third <= 0 and first <= 0
        rows.append(f'a={a}: {float(p):.3g}')
    report('probability criterion (exact)', ok, 'allowed Pr(T > -a), ' + ', '.join(rows) + '; at the threshold the extremal two-point law has E T^3 = 0 and E T < 0', altered=True)


def check_third_moment():
    rng = np.random.default_rng(2)
    worst = -1e300
    for _ in range(4000):
        n = int(rng.integers(2, 6))
        w = rng.dirichlet(np.ones(n))
        x = 98 - rng.exponential(size=n) * 10 ** rng.uniform(0, 2.3)
        m, v = np.sum(w * x), 0.0
        v = np.sum(w * (x - m) ** 2)
        u = 98 - m
        if v < 1e-9:
            continue
        bound = m ** 3 + 3 * m * v + u * v - v * v / u * (1 if not CONTROL else 3)
        worst = max(worst, (np.sum(w * x ** 3) - bound) / (1 + abs(bound)))
    report('third moment from mean and variance', worst < 1e-9, f'E T^3 <= m^3 + 3 m s2 + u s2 - s2^2/u with u = 98 - m on 4000 random laws below 98 (largest relative excess {worst:.2e})', altered=True)


# ------------------------------------------------------------------ block bounds
def families():
    fam = {'simplex': defaultdict(list), 'facet': defaultdict(list), 'hinge4': defaultdict(list),
           'hinge6': defaultdict(list), 'long star': defaultdict(list), 'short star': defaultdict(list)}
    hinge = defaultdict(list)
    for s, path in enumerate(SIMP):
        fam['simplex'][s].append(s)
        for f in combinations(range(5), 4):
            fam['facet'][frozenset(path[k] for k in f)].append(s)
        for f in combinations(range(5), 3):
            hinge[frozenset(path[k] for k in f)].append(s)
        for e in SE[s]:
            fam['short star' if KIND[e] else 'long star'][e].append(s)
    for h, ss in hinge.items():
        fam['hinge4' if len(ss) == 4 else 'hinge6'][h] = ss
    return fam


COVER = {'simplex': (6144, 24, 12, 1), 'facet': (15360, 84, 42, 5), 'hinge4': (7680, 54, 30, 5), 'hinge6': (5120, 56, 26, 5),
         'long star': (2560, 32, 19, 5)}


def check_cover():
    fam = families()
    ok = True
    text = []
    for name, (nb, cs, cl, m) in COVER.items():
        cov = Counter()
        per = Counter()
        for ss in fam[name].values():
            for e in {e for s in ss for e in SE[s]}:
                cov[e] += 1
            for s in ss:
                per[s] += 1
        S = {cov[e] for e in KIND if KIND[e]}
        Lg = {cov[e] for e in KIND if not KIND[e]}
        if CONTROL and name == 'hinge4':
            cl += 1
        ok &= len(fam[name]) == nb and S == {cs} and Lg == {cl} and set(per.values()) == {m}
        text.append(f'{name} {len(fam[name])} blocks, S {sorted(S)} L {sorted(Lg)}, {sorted(set(per.values()))} per simplex')
    report('block coverage (exact)', ok, 'every short edge is covered c_S times and every long edge c_L times: ' + '; '.join(text), altered=True)


def check_nested_shearer():
    """log Z <= sum_B (1/c_S) log sum_S (sum_L prod W^(c_L/m))^(c_S/c_L) on random finite systems"""
    rng = np.random.default_rng(3)
    worst = 1e300
    broken = 0
    for trial in range(300):
        k = 3                                       # states per variable
        # variables: short 0,1,2 on a cycle; long 3,4,5; cells {i, i+1, 3+i, 3+(i+1)}; blocks = pairs of cells
        cells = [(i, (i + 1) % 3, 3 + i, 3 + (i + 1) % 3) for i in range(3)]
        W = [np.exp(rng.normal(size=(k,) * 4) * rng.uniform(.2, 2.5)) * (rng.random((k,) * 4) > .2) for _ in cells]
        full = np.einsum('abde,bcef,cafd->', W[0], W[1], W[2])
        if full <= 0:
            continue
        total = 0.0
        cS = cL = m = 2                             # single cells: every variable in two cells, every cell once
        # family 1: single cells
        for w in W:
            inner = np.sum(w ** (cL / 1), axis=(2, 3)) ** (cS / cL)
            total += np.log(np.sum(inner)) / cS
        worst = min(worst, total - np.log(full))
        # family 2: pairs of neighbouring cells, every short and long variable in three pairs, every cell in two
        tot2 = 0.0
        for i in range(3):
            j = (i + 1) % 3
            A, B = W[i] ** (3 / 2), W[j] ** (3 / 2)  # c_L/m = 3/2
            J = np.einsum('abde,bcef->abc', A, B)
            tot2 += np.log(np.sum(J)) / 3
        worst = min(worst, tot2 - np.log(full))
        wrong = sum(np.log(np.sum(np.sum(w ** 1, axis=(2, 3)))) / 2 for w in W)
        broken += wrong < np.log(full)
    limit = -1e-9 if not CONTROL else 5.0
    report('nested Shearer bound on finite systems', worst > limit, f'600 bounds hold, smallest margin {worst:.4f}; with the exponent c_L/m left out {broken} of 300 fail', altered=True)


# ------------------------------------------------------------------ curvature of the action under one moving vertex
def simplex_action(P, val):
    """F = sum over triangles of area * (2 pi/n - dihedral angle), points P (5 x 4)"""
    tot = mp.mpf(0)
    for (i, j), n in val.items():
        a, b, c = [k for k in range(5) if k not in (i, j)]
        area, nd, ne = hinge_data(P, a, b, c, i, j)
        th = mp.acos(dot(nd, ne) / mp.sqrt(dot(nd, nd) * dot(ne, ne)))
        tot += area * (2 * mp.pi / n - th)
    return tot


def dot(x, y):
    return mp.fsum(a * b for a, b in zip(x, y))


def sub(x, y):
    return [a - b for a, b in zip(x, y)]


def axpy(x, t, y):
    return [a + t * b for a, b in zip(x, y)]


def hinge_data(P, a, b, c, d, e):
    u, v = sub(P[b], P[a]), sub(P[c], P[a])
    l = mp.sqrt(dot(u, u))
    e1 = [x / l for x in u]
    v2 = axpy(v, -dot(v, e1), e1)
    h = mp.sqrt(dot(v2, v2))
    e2 = [x / h for x in v2]
    out = []
    for k in (d, e):
        w = sub(P[k], P[a])
        w = axpy(w, -dot(w, e1), e1)
        w = axpy(w, -dot(w, e2), e2)
        out.append(w)
    return l * h / 2, out[0], out[1]


def valence():
    out = {}
    for i, j in PAIRS:
        out[(i, j)] = 6 if (i, j) in SHORT_PAIRS else 4
    return out


def curvature_formula(P, x, u, val, sign=1):
    tot, low = mp.mpf(0), mp.mpf(0)
    for (i, j), n in val.items():
        if x in (i, j):
            continue
        b, c = [k for k in range(5) if k not in (i, j, x)]
        # b c is the edge of the hinge opposite x
        bc = sub(P[c], P[b])
        l = mp.sqrt(dot(bc, bc))
        e1 = [t / l for t in bc]
        w = sub(P[x], P[b])
        w = axpy(w, -dot(w, e1), e1)
        H = mp.sqrt(dot(w, w))
        e2 = [t / H for t in w]
        _, nd, ne = hinge_data(P, b, c, x, i, j)
        nd = [t / mp.sqrt(dot(nd, nd)) for t in nd]
        ne = [t / mp.sqrt(dot(ne, ne)) for t in ne]
        th = mp.acos(dot(nd, ne))
        bis = [s + t for s, t in zip(nd, ne)]
        bis = [t / mp.sqrt(dot(bis, bis)) for t in bis]
        uN = axpy(axpy(u, -dot(u, e1), e1), -dot(u, e2), e2)
        n2 = dot(uN, uN)
        cos2b = 2 * dot(uN, bis) ** 2 / n2 - 1
        fac = l * n2 / (2 * H)
        tot += fac * (2 * mp.pi / n - th + sign * mp.sin(th) * cos2b)
        low -= fac * (mp.pi - 2 * mp.pi / n)
    return tot, low


def check_curvature():
    mp.mp.dps = 40
    rnd = random.Random(5)
    val = valence()
    worst = mp.mpf(0)
    slack = mp.inf
    sign = 1 if not CONTROL else -1
    for _ in range(40):
        P = [[mp.mpf(rnd.gauss(0, 1)) for _ in range(4)] for _ in range(5)]
        x = rnd.randrange(5)
        u = [mp.mpf(rnd.gauss(0, 1)) for _ in range(4)]
        h = mp.mpf(10) ** -9

        def f(t):
            Q = [list(p) for p in P]
            Q[x] = axpy(P[x], t, u)
            return simplex_action(Q, val)
        num = (f(h) - 2 * f(0) + f(-h)) / h ** 2
        form, low = curvature_formula(P, x, u, val, sign)
        worst = max(worst, abs(num - form) / (1 + abs(form)))
        slack = min(slack, form - low)
    report('curvature of F along a moving vertex', worst < mp.mpf('1e-12') and slack >= 0,
           f'40 random simplices, finite differences with 40 digits: largest relative error {mp.nstr(worst, 3)}; F\'\' - lower bound >= {mp.nstr(slack, 3)}', altered=True)
    mp.mp.dps = 15


# ------------------------------------------------------------------ lower bound of log Z_0 from the annealed runs
def kth_bound(vals, eta):
    """largest log of the k-th largest weight minus its allowance (Lemma 6), error probability eta split over k"""
    vals = sorted(vals, reverse=True)
    M = len(vals)
    return max((vals[k - 1] - (math.log(math.comb(M, k)) + math.log(M / eta)) / k, k) for k in range(1, M + 1))


def check_ais():
    vals = sorted((float(x) for x in open(os.path.join(HERE, 'ais_runs.txt')).read().split()), reverse=True)
    M, eta = len(vals), 1e-10
    best = kth_bound(vals, eta)
    ok = M == 16 and abs(best[0] - 1718.287) < 2e-3 and best[1] == 14
    report('lower bound of log Z_0 (statistical)', ok, f'{M} independent unbiased weights, log w from {vals[-1]} to {vals[0]}: log Z_0 >= {best[0]:.3f} '
           f'(k = {best[1]}) unless an event of probability <= {eta:g} occurred; both signs need log Z(lambda) <= {best[0] - .84:.2f}')


def check_table():
    """the incidence table read by the annealed runs is the Freudenthal-Kuhn lattice, every simplex once"""
    T = np.fromfile(os.path.join(HERE, 'simp.i32'), dtype=np.int32).reshape(-1, 10)
    val = np.fromfile(os.path.join(HERE, 'val.i32'), dtype=np.int32).tolist()
    if CONTROL:
        T[1234, 5] += 1
    fits = []
    for order in (1, -1):                              # which end of the coordinates the lowest axis bit refers to
        seen, good = set(), len(T) == 6144
        for row in T.tolist():
            e = {p: (x % 256, x // 256 + 1) for p, x in zip(PAIRS, row)}        # base vertex, set of axes as bits
            steps = [e[k, k + 1][1] for k in range(4)]
            good = good and sorted(steps) == [1, 2, 4, 8]
            if not good:
                break
            v = [SITES[e[0, 1][0]][::order]]
            for s in steps:
                v.append(tuple((x + (s >> a & 1)) % L for a, x in enumerate(v[-1])))
            good = all(SITES[site][::order] == v[i] and mask == sum(steps[i:j]) for (i, j), (site, mask) in e.items())
            seen.add((v[0], tuple(steps)))
        fits.append(good and len(seen) == 6144)
    ok = any(fits) and val == [6 if p in SHORT_PAIRS else 4 for p in PAIRS]
    report('incidence table of the annealed runs (exact)', ok, f'{len(T)} rows decode to one simplex each (base vertex, order of the four axes), all different; '
           f'valence of the hinge opposite to a pair: {val}', altered=True)


# ------------------------------------------------------------------ reduced block functional (Proposition 9)
def check_reduced_block():
    """one class T of short edges is integrated first; the blocks are the stars of the valence-four hinges that contain a T edge"""
    axis = {(1, 0, 0, 0), (3, 0, 0, 0)}
    cls = {e: tuple((b - a) % L for a, b in zip(*sorted(key))) in axis for key, e in EDGE.items()}
    per_simplex = Counter(sum(cls[e] for e in row) for row in SE)
    hinge = defaultdict(list)
    for s, path in enumerate(SIMP):
        for f in combinations(range(5), 3):
            edges = [SE[s][PAIRS.index(p)] for p in combinations(f, 2)]
            if any(cls[e] for e in edges):
                hinge[frozenset(path[k] for k in f)].append(s)
    want = 4 if not CONTROL else 6
    blocks = [ss for ss in hinge.values() if len(ss) == want]
    per = Counter(s for ss in blocks for s in ss)
    cov, shape = Counter(), Counter()
    for ss in blocks:
        es = {e for s in ss for e in SE[s]}
        shape[(sum(cls[e] for e in es), sum(KIND[e] and not cls[e] for e in es), sum(not KIND[e] for e in es))] += 1
        cov.update(es)
    t = [e for e in KIND if cls[e]]
    cs = {cov[e] for e in KIND if KIND[e] and not cls[e]}
    cl = {cov[e] for e in KIND if not KIND[e]}
    ct = {cov[e] for e in t}
    ok = len(t) == 256 and per_simplex == Counter({1: 6144}) and len(blocks) == 1536 and set(per.values()) == {1} and len(per) == 6144
    ok &= shape == Counter({(1, 8, 10): 1536}) and cs == {12} and cl == {6} and ct == {6}
    report('reduced blocks (exact)', ok, f'{len(t)} T edges, one in every simplex; {len(blocks)} blocks of {want} simplices with (T, other short, long) edges {dict(shape)}; '
           f'every simplex in {sorted(set(per.values()))} block, T edges in {sorted(ct)}, other short edges in {sorted(cs)}, long edges in {sorted(cl)}: exponents 1/6, 1/6, 1/12, factor 1536/12 = 128', altered=True)


# ------------------------------------------------------------------ one squared edge (Lemma 11)
def gram_data(q):
    """inverse metric b_ij = grad(lambda_i).grad(lambda_j), dihedral angles and F from the ten squared edges"""
    idx = {p: k for k, p in enumerate(PAIRS)}
    qq = lambda i, j: mp.mpf(0) if i == j else q[idx[(min(i, j), max(i, j))]]
    G = mp.matrix(4, 4)
    for i in range(4):
        for j in range(4):
            G[i, j] = (qq(0, i + 1) + qq(0, j + 1) - qq(i + 1, j + 1)) / 2
    I = G ** -1
    b = [[mp.mpf(0)] * 5 for _ in range(5)]
    for i in range(4):
        for j in range(4):
            b[i + 1][j + 1] = I[i, j]
    for i in range(1, 5):
        b[0][i] = b[i][0] = -mp.fsum(b[i][1:])
    b[0][0] = -mp.fsum(b[0][1:])
    ang = {}
    F = mp.mpf(0)
    for (i, j) in PAIRS:
        ang[(i, j)] = mp.acos(-b[i][j] / mp.sqrt(b[i][i] * b[j][j]))
        x, y, z = [k for k in range(5) if k not in (i, j)]
        t = qq(x, y) * qq(x, z) - (qq(x, y) + qq(x, z) - qq(y, z)) ** 2 / 4
        F += mp.sqrt(t) / 2 * ((mp.pi / 3 if (i, j) in SHORT_PAIRS else mp.pi / 2) - ang[(i, j)])
    return mp.det(G), b, ang, F, qq


def check_single_edge():
    mp.mp.dps = 40
    rnd = random.Random(11)
    worst = worst_t = mp.mpf(0)
    ratio = mp.mpf(0)
    n = 0
    h = mp.mpf(10) ** -10
    while n < 30:
        q = [mp.mpf(rnd.uniform(.6, 1.4)) for _ in PAIRS]
        try:
            D, b, ang, F, qq = gram_data(q)
        except (ValueError, ZeroDivisionError):
            continue
        if D < .02 or any(b[i][i] <= 0 for i in range(5)) or isinstance(F, mp.mpc):
            continue
        n += 1
        e = rnd.randrange(10)
        a, c = PAIRS[e]
        up, dn = list(q), list(q)
        up[e] += h
        dn[e] -= h
        U, W = gram_data(up), gram_data(dn)
        form = mp.mpf(0)
        t = q[e]
        for x in range(5):
            if x in (a, c):
                continue
            y, z = [k for k in range(5) if k not in (a, c, x)]
            de = mp.pi / 3 if (y, z) in SHORT_PAIRS else mp.pi / 2
            qa, qc = qq(a, x), qq(c, x)
            th2 = qa * qc - (qa + qc - t) ** 2 / 4
            dth = (U[2][(y, z)] - W[2][(y, z)]) / (2 * h)
            s = mp.sin(ang[(y, z)])
            exact = (-(b[y][a] * b[z][c] + b[y][c] * b[z][a]) / (2 * mp.sqrt(b[y][y] * b[z][z])) + b[y][z] / (2 * mp.sqrt(b[y][y] * b[z][z]))
                     * (b[y][a] * b[y][c] / b[y][y] + b[z][a] * b[z][c] / b[z][z])) / -s
            worst_t = max(worst_t, abs(dth - exact))
            bound = s / 2 * mp.sqrt((b[a][a] - qc / th2) * (b[c][c] - qa / th2))
            ratio = max(ratio, abs(exact) / bound)
            form += (de - ang[(y, z)]) * (-qa * qc / (8 * th2 ** mp.mpf(1.5))) - exact * (qa + qc - t) / (8 * mp.sqrt(th2)) * (1 if not CONTROL else -1)
        num = (U[3] - 2 * F + W[3]) / h ** 2
        worst = max(worst, abs(num - form) / (1 + abs(form)))
    ok = worst < mp.mpf('1e-8') and worst_t < mp.mpf('1e-12') and ratio <= 1 + mp.mpf('1e-20')
    report('F along one squared edge', ok, f'30 random simplices, finite differences with 40 digits: F_tt formula within {mp.nstr(worst, 2)}, angle derivative within {mp.nstr(worst_t, 2)}, '
           f'|theta_t| <= (sin theta/2) sqrt((b_aa - q_cx/t_h)(b_cc - q_ax/t_h)) with largest quotient {mp.nstr(ratio, 6)}', altered=True)
    mp.mp.dps = 15


# ------------------------------------------------------------------ bounds on a box of squared edges (Lemma 12)
def np_data(q):
    """arrays: det G, extended inverse b, dihedral angles, F for rows of ten squared edges"""
    n = len(q)
    idx = {p: k for k, p in enumerate(PAIRS)}
    d = np.zeros((n, 5, 5))
    for (i, j), k in idx.items():
        d[:, i, j] = d[:, j, i] = q[:, k]
    G = (d[:, 0, 1:, None] + d[:, 0, None, 1:] - d[:, 1:, 1:]) / 2
    pd = np.linalg.eigvalsh(G)[:, 0] > 1e-9
    I = np.linalg.inv(np.where(pd[:, None, None], G, np.eye(4)))
    b = np.zeros((n, 5, 5))
    b[:, 1:, 1:] = I
    b[:, 0, 1:] = b[:, 1:, 0] = -I.sum(1)
    b[:, 0, 0] = I.sum((1, 2))
    th = np.stack([np.arccos(np.clip(-b[:, i, j] / np.sqrt(b[:, i, i] * b[:, j, j]), -1, 1)) for i, j in PAIRS], 1)
    F = np.zeros(n)
    t2 = np.zeros((n, 10))
    for k, (i, j) in enumerate(PAIRS):
        x, y, z = [v for v in range(5) if v not in (i, j)]
        t2[:, k] = d[:, x, y] * d[:, x, z] - (d[:, x, y] + d[:, x, z] - d[:, y, z]) ** 2 / 4
        F += np.sqrt(np.maximum(t2[:, k], 0)) / 2 * ((np.pi / 3 if (i, j) in SHORT_PAIRS else np.pi / 2) - th[:, k])
    return pd, np.linalg.det(G), b, th, t2, F, d


def check_box_lemma():
    rng = np.random.default_rng(12)
    corners = np.array(list(product((0, 1), repeat=10)), float)
    boxes = 0
    worst = dict(det=np.inf, height=np.inf, angle=np.inf, majorant=np.inf, foot=np.inf)
    while boxes < 60:
        mid = np.exp(rng.uniform(-.45, .1, 10))
        w = mid * rng.uniform(.02, .3, 10)
        lo = mid - w / 2
        pd, D, b, th, t2, F, _ = np_data(lo + corners * w)
        if not pd.all() or D.min() < .01:
            continue
        boxes += 1
        q = lo + rng.random((400, 10)) * w
        pdq, Dq, bq, thq, t2q, Fq, dq = np_data(q)
        worst['det'] = min(worst['det'], (Dq.min() / D.min() - 1) if pdq.all() else -1)
        diag = np.array([b[:, i, i].max() for i in range(5)])
        worst['height'] = min(worst['height'], min(1 - bq[:, i, i].max() / diag[i] for i in range(5)))
        c = mid
        _, _, _, _, tc, _, _ = np_data(c[None])
        M = np.zeros(10)
        low = np.zeros(10)
        rate = {}
        tmin, tmax = t2.min(0), np.zeros(10)
        idx = {p: k for k, p in enumerate(PAIRS)}
        e = lambda i, j: idx[(min(i, j), max(i, j))]
        for k, (y, z) in enumerate(PAIRS):
            h = [v for v in range(5) if v not in (y, z)]
            tri = [e(h[0], h[1]), e(h[0], h[2]), e(h[1], h[2])]
            r = np.sqrt(tc[0, k])
            up = r + sum(abs(c[tri[(m + 1) % 3]] + c[tri[(m + 2) % 3]] - c[tri[m]]) * w[tri[m]] for m in range(3)) / (8 * r)
            tmax[k] = up * up
            red = 0.0
            for a, bb in combinations(h, 2):
                x = [v for v in h if v not in (a, bb)][0]
                f = e(a, bb)
                rate[(k, f)] = .5 * math.sqrt(max(diag[a] - lo[e(bb, x)] / tmax[k], 0) * max(diag[bb] - lo[e(a, x)] / tmax[k], 0))
                red += w[f] / 2 * rate[(k, f)]
            low[k] = min(np.minimum(th[:, k], np.pi / 2).min(), np.pi / 2) - red * (1 if not CONTROL else -3)
        worst['angle'] = min(worst['angle'], (thq - low).min())
        hi = lo + w
        for f, (a, bb) in enumerate(PAIRS):
            for x in range(5):
                if x in (a, bb):
                    continue
                y, z = [v for v in range(5) if v not in (a, bb, x)]
                k = e(y, z)
                de = np.pi / 3 if (y, z) in SHORT_PAIRS else np.pi / 2
                ia, ib = e(a, x), e(bb, x)
                s = math.sqrt(tmin[k])
                At = max(abs(hi[ia] + hi[ib] - lo[f]), abs(lo[ia] + lo[ib] - hi[f])) / (8 * s)
                M[f] += max(de - low[k], 0) * hi[ia] * hi[ib] / (8 * tmin[k] * s) + At * rate[(k, f)]
        g = rng.normal(0, .3, 10)
        a0 = (F - (lo + corners * w - c) @ g).max() + (M * w * w).sum() / 8
        worst['majorant'] = min(worst['majorant'], (a0 + (q - c) @ g - Fq).min())
        # height of vertex 0 over the triangle 1 3 4 with arbitrary affine weights
        mu = rng.dirichlet((2, 2, 2)) * 1.4 - .4 / 3
        v = (1, 3, 4)
        bound = sum(mu[i] * dq[:, 0, v[i]] for i in range(3)) - sum(mu[i] * mu[j] * dq[:, v[i], v[j]] for i, j in combinations(range(3), 2))
        gram3 = np.linalg.det((dq[:, 0, v][:, :, None] + dq[:, 0, v][:, None, :] - dq[:, v][:, :, v]) / 2)
        area = t2q[:, idx[(0, 2)]]
        worst['foot'] = min(worst['foot'], (bound - gram3 / area).min())
    ok = all(x >= -1e-12 for x in worst.values())
    report('bounds on boxes of squared edges', ok, f'{boxes} random boxes, 400 points each: ' + ', '.join(f'{k} {v:.2e}' for k, v in worst.items())
           + ' (smallest margins; none may be negative)', altered=True)


# ------------------------------------------------------------------ certificate (section 6.6)
LAM, NU = 1.5, 24.0
LOG_Z0 = 1718.287
CLAIM_ET = -1.263                                 # stated bound of E T


def check_envelope():
    """envelope and mass of leaves dumped from the certificate tree, against densities computed from Cayley-Menger determinants"""
    import leaf_check
    st = leaf_check.run(os.path.join(HERE, 'leaves.f64'), LAM, seed=1, rounds=30, shift=0.0 if not CONTROL else 12.0)
    report('envelope on leaves of the tree', st['bad'] == 0 and st['mass'] >= 0,
           f"{st['leaves']} leaves, {st['points']} random points inside the cone: density above the envelope at {st['bad']}, largest log ratio {st['best']:.2f}; "
           f"F above its affine majorant at {st['badF']}; stated mass / integral of the envelope >= {math.exp(st['mass']):.3f}", altered=True)


def slices():
    rows = []
    for line in open(os.path.join(HERE, 'cert_run.txt')):
        if line.startswith('boxes'):
            w = line.replace('..', ' ').split()
            rows.append(dict(i0=int(w[1]), nb=int(w[4]), nxt=int(w[6]), leaves=int(w[w.index('leaves') + 1]), mass=float(w[w.index('mass') + 1]),
                             trials=int(w[w.index('trials') + 1]), acc=int(w[w.index('accepted') + 1]), viol=int(w[w.index('violations') + 1]),
                             top=float(w[w.index('ratio') + 1])))
    return rows


def upper_mean(X, alpha):
    """largest mu with prod (1 + mu - X_i) < 1/alpha; the product has mean one at the true mean"""
    lo, hi = 0.0, 1.0
    for _ in range(100):
        m = (lo + hi) / 2
        if np.log1p(m - X).sum() >= -math.log(alpha):
            hi = m
        else:
            lo = m
    return hi


def upper_poisson(A, alpha):
    lo, hi = float(A), 3.0 * A + 300
    for _ in range(100):
        m = (lo + hi) / 2
        if -m + A + A * math.log(m / A) <= math.log(alpha):
            hi = m
        else:
            lo = m
    return hi


def final_numbers(A, X, alpha):
    logI = 2 * math.log(2 * upper_poisson(A, alpha) / NU) + math.log(upper_mean(X, alpha))
    g = LOG_Z0 - 128 * logI
    return logI, g


def check_certificate():
    rows = slices()
    chain = rows[0]['i0'] == 0 and all(r['nxt'] == s['i0'] for r, s in zip(rows, rows[1:])) and rows[-1]['nxt'] == rows[0]['nb']
    A = sum(r['acc'] for r in rows)
    X = np.fromfile(os.path.join(HERE, 'xbar.f64'))
    B = np.fromfile(os.path.join(HERE, 'base_points.f64')).reshape(-1, 10)
    logI, g = final_numbers(A, X, 5e-11)
    m = float(mp.gamma(mp.mpf('1920.5')) / mp.gamma(1920))
    ET = -g / (m * LAM)
    ET3 = (27 * math.exp(-3 - g) - g ** 3) / (m * LAM) ** 3
    ok = chain and len(B) == A and len(X) == A // 2 and sum(r['viol'] for r in rows) == 0 and X.min() >= 0 and X.max() <= 1
    ok &= g > (.84 if not CONTROL else 400) and abs(ET - CLAIM_ET) < 5e-3
    report('certificate, first half (statistical)', ok, f"{len(rows)} slices cover all {rows[0]['nb']} top boxes, {sum(r['leaves'] for r in rows)} leaves, {sum(r['trials'] for r in rows):.3e} trials, "
           f"{A} accepted, envelope violated 0 times (largest log ratio {max(r['top'] for r in rows):.2f}); mean X {X.mean():.4e}; "
           f"log I <= {logI:.3f}, 128 log I <= {128 * logI:.1f}, g >= {g:.1f}, E T <= {ET:.3f}, E T^3 <= {ET3:.2f}, Pr(T >= 0) <= exp(-{g:.1f}), Pr(T > -1) <= exp(-{g - m * LAM:.1f}); error probability 1e-10 + 1e-10", altered=True)
    # Lemma 6 once more, with the weights of the second annealing program
    vals = [float(x) for x in open(os.path.join(HERE, 'ais_second.txt')).read().split()]
    lb, k = kth_bound(vals, 1e-10)
    report('lower bound of log Z_0, second implementation (statistical)', len(vals) >= 8 and lb < LOG_Z0 + 3 and lb - 128 * logI > (.84 if not CONTROL else 400),
           f'{len(vals)} independent weights, log w from {min(vals):.2f} to {max(vals):.2f}: log Z_0 >= {lb:.2f} (k = {k}); with the bound of log Z(3/2) alone this gives g >= {lb - 128 * logI:.1f}', altered=True)
    # second implementation, own random numbers
    import pair_ratio as pr
    lw = np.fromfile(os.path.join(HERE, 'logw0.f64'))
    lw2 = np.concatenate([pr.logw0(B[i:i + 20000], LAM) for i in range(0, len(B), 20000)])
    defined = len(lw) == len(B) and np.isfinite(lw2).all() and bool((B[:, 6] <= B[:, 5]).all())
    dev0 = np.abs(lw - lw2).max() if defined else np.inf
    rng = np.random.default_rng(20)
    S = B.copy()
    mask = rng.random(len(S)) < .5
    S[mask] = S[mask][:, [4, 1, 8, 7, 0, 6, 5, 3, 2, 9]]
    S = S[rng.permutation(len(S))]
    n = len(S) // 2
    Y = np.zeros(n)
    dev = 0.0
    for lo in range(0, n, 20000):
        y, d = pr.ratioX(S[lo:min(lo + 20000, n)], S[n + lo:n + min(lo + 20000, n)], LAM, rng)
        Y[lo:lo + len(y)] = y
        dev = max(dev, d)
    logI2, g2 = final_numbers(A, Y, 5e-11)
    err = math.sqrt(Y.var() / n + X.var() / len(X))
    ok = defined and dev0 < 1e-7 and dev < 1e-9 and Y.max() <= 1 and abs(Y.mean() - X.mean()) < 5 * err and g2 > (.84 if not CONTROL else 400)
    report('certificate, second implementation (numpy, own random numbers)', ok, f'log w0 of all {len(B)} base points agrees within {dev0:.1e}; {n} new pairs, one fill-in each: mean X {Y.mean():.4e} (first program {X.mean():.4e}, combined error {err:.1e}), '
           f'mean of the four log densities = log prod f within {dev:.1e}, 0 <= X <= {Y.max():.3f}; log I <= {logI2:.3f}, g >= {g2:.1f}', altered=True)


if __name__ == '__main__':
    t0 = time.time()
    for fn in (check_lattice, check_symmetry, check_route1, check_route2, check_route3, check_threshold, check_third_moment,
               check_cover, check_nested_shearer, check_curvature, check_table, check_ais, check_reduced_block, check_single_edge, check_box_lemma, check_envelope, check_certificate):
        fn()
    print(f'{sum(RESULTS)} of {len(RESULTS)} checks passed, {time.time() - t0:.0f} s')
    if CONTROL:
        print(f'control: {sum(ALTERED)} of {len(ALTERED)} altered checks failed as they should')
    print('RESULT: as stated' if all(RESULTS) else 'RESULT: FAILED')
    sys.exit(0 if all(RESULTS) else 1)
