#!/usr/bin/env python3
"""Second check of radial-cone-lower-end-gluing.md.  Shares no code with radial-cone-lower-end-gluing-certificate.py.

    python3 radial-cone-lower-end-gluing-second-reader-check.py                 everything (about one minute of processor time)
    python3 radial-cone-lower-end-gluing-second-reader-check.py --quick         without the reduced pieces with five hidden vertices
    python3 radial-cone-lower-end-gluing-second-reader-check.py --mutate NAME   broken input, has to end with RESULT: FAILED
                                                                                NAME is one of  weight  sign  generator  bound

Methods, chosen to differ from the first program:
  facets      every set of eleven generators, by depth-first elimination; the list has to have the same fingerprint as the
              list found by double description in the first program
  closure     products of two generators and sums over a hidden vertex with three neighbours: membership in the cone by
              explicit nonnegative rational coefficients (exact simplex method)
  pieces      canonical codes and direct sums over rays; membership by explicit coefficients, not by inequalities
  larger      random connected pieces with six to nine hidden vertices, class values by sums over subsets
  relations   the twelve class values against sums over coset colourings, for every simple graph with at most five vertices
  sectors     every term of the sector expansion with at most two active hidden vertices, by summing over labels
  leaves      a (2,1,0) edge attached to every terminal: T' = 8 T, Xi' = 2 T - 8 Xi, by summing over all rays
  networks    random networks with arbitrary cone edges, built from cliques of at most three vertices and small pieces,
              with up to twelve hidden vertices; small ones also by brute force
  coupling    exact edge percolation for the lower bound on a, and the positive correlation question on small graphs
  endpoints   the two mixtures that reproduce the three tables with q = 7/240 and q = 41/1000

Python standard library and a C compiler; integers and fractions only; the executable lives in a temporary directory.
The last line is 'RESULT: as stated' (exit status 0) or 'RESULT: FAILED' (exit status 1).
"""
import hashlib
import math
import os
import random
import subprocess
import sys
import tempfile
from fractions import Fraction as Fr
from itertools import combinations, permutations, product

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = sys.argv[sys.argv.index('--mutate') + 1] if '--mutate' in sys.argv else None
QUICK = '--quick' in sys.argv or MUT is not None
if MUT not in (None, 'weight', 'sign', 'generator', 'bound'):
    sys.exit('unknown mutation ' + str(MUT))
FINGERPRINT = '54c76826597fa3db'            # printed by the first program for its list of 108 inequalities
bad = []


def say(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        bad.append(text)


# a ray is a pair (coset, label); classes are found by comparing pairs, not by numbering
RAY = [(c, l) for c in range(3) for l in range(4)]
ORDER = 'E FAB FAC FBC O GAB GAC GBC HAB HAC HBC J'.split()


def cone_edge(al, be, ga):
    """alpha*delta + beta*1 + gamma*W as a dictionary on pairs of rays"""
    k = {}
    for r in RAY:
        for s in RAY:
            k[r, s] = al + be + 2 * ga if r == s else be if r[0] == s[0] else be + ga
    return k


W = cone_edge(0, 0, 1)
if MUT == 'weight':
    W[(0, 0), (0, 0)] = 3


def kind(t):
    same = [i for i, (p, q) in enumerate(((0, 1), (0, 2), (1, 2))) if t[p][0] == t[q][0]]
    eq = [i for i, (p, q) in enumerate(((0, 1), (0, 2), (1, 2))) if t[p] == t[q]]
    nm = ('AB', 'AC', 'BC')
    if len(same) == 3:
        return 'E' if len(eq) == 3 else 'F' + nm[eq[0]] if eq else 'O'
    if not same:
        return 'J'
    return ('G' if eq else 'H') + nm[same[0]]


SIZE = {k: 0 for k in ORDER}
FIRST = {}
for _t in product(RAY, repeat=3):
    SIZE[kind(_t)] += 1
    FIRST.setdefault(kind(_t), _t)
CN = [SIZE[k] for k in ORDER]
RP = [FIRST[k] for k in ORDER]
IX = {k: i for i, k in enumerate(ORDER)}


def forms(w):
    """T, (B_AB, B_AC, B_BC), Xi, Z L, Z, Z (U - 34 b), from the class values; Z b = 48 sum w_F - 144 w_O"""
    e, f, o, g, h, j = w[0], w[1:4], w[4], w[5:8], w[8:11], w[11]
    p1, p2, p3, q, p5, p6 = 12 * e, 36 * sum(f), 96 * sum(g), 72 * o, 288 * sum(h), 384 * j
    return (e - sum(f) + 2 * o, [o - f[i] + g[i] - h[i] for i in range(3)], o + 2 * j - sum(h),
            p1 - 3 * p2 + p3 + 7 * q - p5 + p6, sum(c * x for c, x in zip(CN, w)), 24 * p1 + 32 * p2 + 2 * p3 + 6 * p5 - 84 * q - 9 * p6 - 34 * (48 * sum(f) - 144 * o))


# ------------------------------------------------------------------ the 19 generators and exact membership
def star(x, y, z):
    return sum(W[h, x] * W[h, y] * W[h, z] for h in RAY)


def build_generators():
    G = {}
    dl = lambda r, s: int(r == s)
    pat = {'1': lambda a, b, c: 1, 'WAB': lambda a, b, c: W[a, b], 'WAC': lambda a, b, c: W[a, c], 'WBC': lambda a, b, c: W[b, c],
           'WAB*WAC': lambda a, b, c: W[a, b] * W[a, c], 'WAB*WBC': lambda a, b, c: W[a, b] * W[b, c], 'WAC*WBC': lambda a, b, c: W[a, c] * W[b, c],
           'WAB*WAC*WBC': lambda a, b, c: W[a, b] * W[a, c] * W[b, c],
           'DAB': lambda a, b, c: dl(a, b), 'DAC': lambda a, b, c: dl(a, c), 'DBC': lambda a, b, c: dl(b, c),
           'DAB*WAC': lambda a, b, c: dl(a, b) * W[a, c], 'DAC*WAB': lambda a, b, c: dl(a, c) * W[a, b], 'DBC*WAB': lambda a, b, c: dl(b, c) * W[a, b],
           'DABC': lambda a, b, c: dl(a, b) * dl(b, c)}
    for n, fn in pat.items():
        G[n] = [Fr(fn(*t)) for t in RP]
    r = [Fr(star(*t) - 6, 2) for t in RP]
    if MUT == 'generator':
        r[IX['O']] += 1
    G['R'] = r
    for n in ('WAB', 'WAC', 'WBC'):
        G['R*' + n] = [x * y for x, y in zip(r, G[n])]
    return G


def solve_basis(rows, rhs):
    """solve sum x_i rows_i = rhs for 12 independent rows; exact"""
    n = 12
    M = [[rows[j][i] for j in range(n)] + [rhs[i]] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c])
        M[c], M[p] = M[p], M[c]
        q = M[c][c]
        M[c] = [x / q for x in M[c]]
        for i in range(n):
            if i != c and M[i][c]:
                q = M[i][c]
                M[i] = [x - q * y for x, y in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]


def simplex(gens, f):
    """nonnegative x with sum x_i gens_i = f (first phase, smallest-index rule); None if there is none.  f >= 0."""
    n, m = len(gens), 12
    T = [[gens[j][i] for j in range(n)] + [Fr(int(i == k)) for k in range(m)] + [Fr(f[i])] for i in range(m)]
    basis = [n + i for i in range(m)]
    cost = [-sum(T[i][j] for i in range(m)) for j in range(n)] + [Fr(0)] * m + [-sum(T[i][-1] for i in range(m))]
    while True:
        j = next((j for j in range(n) if cost[j] < 0), None)
        if j is None:
            break
        rows = [(T[i][-1] / T[i][j], basis[i], i) for i in range(m) if T[i][j] > 0]
        i = min(rows)[2]
        q = T[i][j]
        T[i] = [x / q for x in T[i]]
        for k in range(m):
            if k != i and T[k][j]:
                q = T[k][j]
                T[k] = [x - q * y for x, y in zip(T[k], T[i])]
        q = cost[j]
        cost = [x - q * y for x, y in zip(cost, T[i])]
        basis[i] = j
    if cost[-1] != 0:
        return None
    return {basis[i]: T[i][-1] for i in range(m) if basis[i] < n and T[i][-1] != 0}


class Cone:
    """membership with explicit coefficients; bases that worked once are tried first"""

    def __init__(self, G):
        self.names, self.g = list(G), [G[n] for n in G]
        self.bases = []

    def independent(self, idx):
        rows, out = [], []
        for i in idx:
            v = list(self.g[i])
            for p, r in rows:
                if v[p]:
                    q = v[p]
                    v = [x - q * y for x, y in zip(v, r)]
            p = next((k for k, x in enumerate(v) if x), None)
            if p is not None:
                q = v[p]
                rows.append((p, [x / q for x in v]))
                out.append(i)
        return out

    def add_basis(self, support):
        idx = self.independent(list(support) + [i for i in range(len(self.g)) if i not in support])
        inv = [solve_basis([self.g[i] for i in idx], [Fr(int(k == c)) for k in range(12)]) for c in range(12)]
        den = 1
        for r in inv:
            for x in r:
                den = den * x.denominator // math.gcd(den, x.denominator)
        self.bases.append([idx, den, [[int(inv[c][i] * den) for c in range(12)] for i in range(12)], 0])

    def coefficients(self, f):
        for b in self.bases:
            idx, den, mat, _ = b
            x = [sum(p * q for p, q in zip(row, f)) for row in mat]
            if min(x) >= 0:
                b[3] += 1
                # multiply back: the printed claim is an equality of vectors
                if all(sum(x[i] * self.g[idx[i]][k] for i in range(12)) == den * f[k] for k in range(12)):
                    return idx, x, den
                return None
        s = simplex(self.g, f)
        if s is None:
            return None
        self.add_basis(sorted(s))
        self.bases.sort(key=lambda b: -b[3])
        return self.coefficients(f)


# ------------------------------------------------------------------ facets of the cone, from all sets of eleven generators
def primitive(v):
    g = math.gcd(*v)
    return tuple(x // g for x in v)


def facets(G):
    gen = [tuple(int(x) for x in v) for v in G.values()]
    found = set()
    leaves = 0

    def deeper(start, left, basis):
        # basis: integer basis of the space orthogonal to the generators chosen so far
        nonlocal leaves
        if left == 0:
            leaves += 1
            v = basis[0]
            val = [sum(a * b for a, b in zip(v, g)) for g in gen]
            if min(val) >= 0:
                found.add(primitive(v))
            elif max(val) <= 0:
                found.add(primitive(tuple(-x for x in v)))
            return
        for i in range(start, len(gen) - left + 1):
            val = [sum(a * b for a, b in zip(v, gen[i])) for v in basis]
            k = next((k for k, x in enumerate(val) if x), None)
            if k is None:
                continue                        # dependent on the earlier choices
            rest = [primitive([val[k] * a - val[j] * b for a, b in zip(v, basis[k])]) if val[j] else v for j, v in enumerate(basis) if j != k]
            deeper(i + 1, left - 1, rest)

    deeper(0, 11, [tuple(int(i == k) for i in range(12)) for k in range(12)])
    mark = hashlib.sha256('\n'.join(' '.join(map(str, r)) for r in sorted(found)).encode()).hexdigest()[:16]
    say(len(found) == 108 and mark == FINGERPRINT, 'facets from %d independent sets of eleven generators: %d inequalities, fingerprint %s' % (leaves, len(found), mark))
    return found


# ------------------------------------------------------------------ closure under products and under elimination
def closure(cone, G):
    miss = 0
    for x, y in [(a, b) for a in G.values() for b in G.values()]:
        miss += cone.coefficients([int(p * q) for p, q in zip(x, y)]) is None
    say(miss == 0, 'products of two generators: %d of %d without nonnegative coefficients' % (miss, len(G) ** 2))
    r = {t: (star(*t) - 6) // 2 + (MUT == 'generator' and kind(t) == 'O') for t in product(RAY, repeat=3)}
    one = lambda *a: 1
    dl = lambda h, x: int(h == x)
    n = miss = 0
    for rs in product((0, 1), repeat=3):                 # R on (h,x,y), (h,x,z), (h,y,z) or nothing
        for ws in product((one, dl, lambda h, x: W[h, x]), repeat=3):
            f = []
            for x, y, z in RP:
                s = 0
                for h in RAY:
                    p = ws[0](h, x) * ws[1](h, y) * ws[2](h, z)
                    if p:
                        p *= (r[h, x, y] if rs[0] else 1) * (r[h, x, z] if rs[1] else 1) * (r[h, y, z] if rs[2] else 1)
                    s += p
                f.append(s)
            n += 1
            miss += cone.coefficients(f) is None
    say(miss == 0, 'sums over a hidden vertex with three neighbours: %d of %d without nonnegative coefficients' % (miss, n))


# ------------------------------------------------------------------ random larger pieces, sums over subsets
def by_subsets(m, adj, at):
    """class values of a piece: adj[i] neighbours of i as a mask, at[t] hidden vertices joined to terminal t"""
    full = (1 << m) - 1
    comps = [[] for _ in range(full + 1)]
    e = [0] * (full + 1)
    for S in range(1, full + 1):
        i = S.bit_length() - 1
        low = S & ~(1 << i)
        e[S] = e[low] + bin(adj[i] & low).count('1')
        new, rest = 1 << i, []
        for c in comps[low]:
            if c & adj[i]:
                new |= c
            else:
                rest.append(c)
        comps[S] = rest + [new]

    def value(S, ts):
        """weights of S together with the terminals ts in one coset: all partitions of ts by equal rays"""
        free = sum(1 for c in comps[S] if not any(c & at[t] for t in ts))
        w = 2 ** (e[S] + sum(bin(S & at[t]).count('1') for t in ts)) * 4 ** free
        lab = {t: t for t in ts}
        for c in comps[S]:
            on = [t for t in ts if c & at[t]]
            for t in on[1:]:
                a, b = lab[on[0]], lab[t]
                for k in lab:
                    if lab[k] == b:
                        lab[k] = a
        return w, lab

    def conv(f, g):
        out = [0] * (full + 1)
        for S in range(full + 1):
            X, s = S, 0
            while True:
                s += f[X] * g[S & ~X]
                if X == 0:
                    break
                X = (X - 1) & S
            out[S] = s
        return out

    single = {t: [value(S, (t,))[0] for S in range(full + 1)] for t in range(3)}
    none = [value(S, ())[0] for S in range(full + 1)]
    two = conv(none, none)
    out = [0] * 12
    free = {t: conv(single[t], none) for t in range(3)}
    for S in range(full + 1):
        R = full & ~S
        w, lab = value(S, (0, 1, 2))
        w *= two[R]
        parts = len(set(lab.values()))
        out[IX['E']] += w
        for nm, (i, j), k in (('AB', (0, 1), 2), ('AC', (0, 2), 1), ('BC', (1, 2), 0)):
            if lab[k] != lab[i] and lab[k] != lab[j]:
                out[IX['F' + nm]] += w                    # i, j on one ray, k on another ray of the coset
            v, l2 = value(S, (i, j))
            v *= free[k][R]
            out[IX['G' + nm]] += v
            if l2[i] != l2[j]:
                out[IX['H' + nm]] += v
        if parts == 3:
            out[IX['O']] += w
    bc = conv(single[1], single[2])
    out[IX['J']] = sum(single[0][S] * bc[full & ~S] for S in range(full + 1))
    return out


def random_piece(m, rnd):
    """random connected hidden graph (tree plus extra edges) and nonempty attachment sets"""
    adj = [0] * m
    order = list(range(m))
    rnd.shuffle(order)
    for k in range(1, m):
        a, b = order[k], order[rnd.randrange(k)] if rnd.random() < .5 else order[max(0, k - rnd.randint(1, 3))]
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    p = rnd.choice((.1, .25, .4, .6))
    for a, b in combinations(range(m), 2):
        if rnd.random() < p:
            adj[a] |= 1 << b
            adj[b] |= 1 << a
    q = rnd.choice((.15, .3, .5, .8))
    at = []
    for _ in range(3):
        s = sum(1 << i for i in range(m) if rnd.random() < q)
        at.append(s or 1 << rnd.randrange(m))
    return adj, at


def larger(cone, trials, rnd):
    ok, n = True, 0
    for _ in range(60):                                       # the subset method against sums over rays
        m = rnd.randint(1, 3)
        adj, at = random_piece(m, rnd)
        E = [(3 + i, 3 + j) for i, j in combinations(range(m), 2) if adj[i] >> j & 1] + [(t, 3 + i) for t in range(3) for i in range(m) if at[t] >> i & 1]
        ok = ok and by_rays(3 + m, E) == by_subsets(m, adj, at)
        n += 1
    say(ok, 'sums over subsets against sums over rays on %d random pieces' % n)
    for m in (6, 7, 8, 9):
        k = trials if m < 9 else trials // 3
        miss, fn = 0, set()
        for _ in range(k):
            f = tuple(by_subsets(m, *random_piece(m, rnd)))
            T, B, Xi, ZL, Z, up = forms(f)
            fn.add(f)
            miss += cone.coefficients(f) is None or min(T, Xi, up, *B) < 0 or ZL < 12 * T
        say(miss == 0, 'random connected pieces, m = %d hidden%s: %d drawn, %d distinct functions, %d without nonnegative coefficients' % (m, '' if m < 8 else ' (outside the theorem)', k, len(fn), miss))


# ------------------------------------------------------------------ pieces
def orbits(m):
    """number of simple pieces with m hidden vertices up to hidden permutations (orbit counting)"""
    tot = 0
    for p in permutations(range(m)):
        seen, cyc = set(), 0
        for i in range(m):
            if i not in seen:
                cyc += 1
                while i not in seen:
                    seen.add(i)
                    i = p[i]
        es, ec = set(), 0
        for e in combinations(range(m), 2):
            if e not in es:
                ec += 1
                while e not in es:
                    es.add(e)
                    e = tuple(sorted((p[e[0]], p[e[1]])))
        tot += 8 ** cyc * 2 ** ec
    return tot // math.factorial(m)


def pieces(cone):
    seen = {}
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, 'en')
        subprocess.run([os.environ.get('CC', 'cc'), '-O2', '-o', exe, os.path.join(HERE, 'radial-cone-lower-end-gluing-second-reader-enumerate.c')], check=True)
        for m, mode in ((1, 0), (2, 0), (3, 0), (4, 0), (5, 1)):
            if mode and QUICK:
                continue
            out = subprocess.run([exe, str(m), str(mode)], capture_output=True, text=True, check=True).stdout.split('\n')
            rows = [tuple(map(int, l.split())) for l in out if l]
            want = orbits(m) if mode == 0 else 18815
            miss, fn = 0, set()
            for r in rows:
                f = r[m + 2:]
                if f in fn:
                    continue
                fn.add(f)
                if f not in seen:
                    seen[f] = cone.coefficients(f) is not None
                miss += not seen[f]
            label = 'all pieces' if mode == 0 else 'connected pieces that meet A, B, C, hidden degrees at least 3, up to terminal permutations'
            say(len(rows) == want and miss == 0, '%s, m = %d hidden: %d classes, %d distinct functions, %d without nonnegative coefficients; %d simplicial cones in use'
                % (label, m, len(rows), len(fn), miss, len(cone.bases)))
            if mode == 0:
                correlation(rows, m)
    return [f for f in seen]


# ------------------------------------------------------------------ positive correlation on small simple graphs
def pair_connection(w):
    """12 T and, for each pair, the weight of 'the pair is connected in T', from the class values"""
    e, f, o, g, h = w[0], w[1:4], w[4], w[5:8], w[8:11]
    return 12 * (e - sum(f) + 2 * o), [12 * e + 36 * f[i] - 12 * (sum(f) - f[i]) - 24 * o + 96 * (g[i] - h[i]) for i in range(3)]


TERM_EDGES = []
for _s in range(8):
    TERM_EDGES.append([math.prod(W[t[p], t[q]] for i, (p, q) in enumerate(((0, 1), (0, 2), (1, 2))) if _s >> i & 1) for t in RP])


def correlation(rows, m):
    low, tight, n = None, 0, 0
    for r in rows:
        for te in TERM_EDGES:
            w = [x * y for x, y in zip(r[m + 2:], te)]
            tau, pi = pair_connection(w)
            z = sum(c * x for c, x in zip(CN, w))
            for i, j in ((0, 1), (0, 2), (1, 2)):
                d = tau * z - pi[i] * pi[j]
                n += 1
                tight += d == 0
                low = d if low is None else min(low, d)
    say(low >= 0, 'tau Z >= pi pi on every simple graph with %d vertices: %d comparisons, %d equalities, least difference %d' % (m + 3, n, tight, low))


# ------------------------------------------------------------------ relations with coset colourings
def by_rays(N, edges):
    out = []
    for t in RP:
        s = 0
        for h in product(RAY, repeat=N - 3):
            r = t + h
            p = 1
            for u, v in edges:
                p *= W[r[u], r[v]]
                if not p:
                    break
            s += p
        out.append(s)
    return out


def blocks(N, edges):
    lab = list(range(N))
    for u, v in edges:
        a, b = lab[u], lab[v]
        if a != b:
            lab = [a if x == b else x for x in lab]
    return lab


def by_colours(N, edges):
    """tau, b, t, c, d, j: sums of 4^components 2^edges over colourings, sorted by the terminals"""
    tau, t, j, b, c, d = 0, 0, 0, [0] * 3, [0] * 3, [0] * 3
    for col in product(range(3), repeat=N):
        mono = [(u, v) for u, v in edges if col[u] == col[v]]
        lab = blocks(N, mono)
        w = 4 ** len(set(lab)) * 2 ** len(mono)
        co = [col[p] == col[q] for p, q in ((0, 1), (0, 2), (1, 2))]
        jo = [lab[p] == lab[q] for p, q in ((0, 1), (0, 2), (1, 2))]
        if all(co):
            if all(jo):
                tau += w
            elif any(jo):
                b[jo.index(True)] += w
            else:
                t += w
        elif any(co):
            i = co.index(True)
            if jo[i]:
                c[i] += w
            else:
                d[i] += w
        else:
            j += w
    return tau, b, t, c, d, j


def relations():
    n = miss = 0
    zero = {}
    for N in (3, 4, 5):
        P = list(combinations(range(N), 2))
        for g in range(1 << len(P)):
            E = [e for i, e in enumerate(P) if g >> i & 1]
            w = by_rays(N, E)
            tau, b, t, c, d, j = by_colours(N, E)
            T, B, Xi, ZL, Z, _ = forms(w)
            ok = tau == 12 * T and t == 192 * w[4] and j == 384 * w[11]
            ok = ok and all(b[i] == 48 * (w[1 + i] - w[4]) and c[i] == 96 * (w[5 + i] - w[8 + i]) and d[i] == 384 * w[8 + i] for i in range(3))
            ok = ok and Fr(ZL) == tau - 2 * sum(b) + t + sum(c) - Fr(sum(d), 2) + j and Z == tau + sum(b) + t + sum(c) + sum(d) + j
            ok = ok and ZL == 12 * T + 96 * sum(B) + 192 * Xi and T >= 0 and min(B) >= 0 and Xi >= 0 and all(w[11] >= x for x in w[8:11])
            lab = blocks(N, E)
            ok = ok and (ZL == 0) == (T == 0) == (not lab[0] == lab[1] == lab[2])
            zero[N] = zero.get(N, 0) + (ZL == 0)
            miss += not ok
            n += 1
    say(miss == 0, 'class values, colour sums, signs and the equality case on all %d labelled simple graphs with 3, 4, 5 vertices: %d mismatches; L = 0 on %s graphs' % (n, miss, ', '.join(str(zero[k]) for k in sorted(zero))))


# ------------------------------------------------------------------ sector expansion
def sectors(m):
    """every choice delete / contract / charge on the pairs of 3 terminals and m hidden vertices, even charge at hidden vertices"""
    n = 3 + m
    P = list(combinations(range(n), 2))
    diff = []
    for l in product(range(4), repeat=n - 1):
        lab = (0,) + l
        diff.append((lab[:3], sum(1 << i for i, (u, v) in enumerate(P) if lab[u] != lab[v])))
    inc = [sum(1 << i for i, e in enumerate(P) if v in e) for v in range(n)]
    pt = {(1, 1, 1): 0, (1, 0, 0): 1, (0, 1, 0): 2, (0, 0, 1): 3, (0, 0, 0): 4}
    H = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1), (-1, -1, -1)]        # H_AB, H_AC, H_BC on the five label patterns
    D = [tuple((x + 1) // 2 for x in r) for r in H]
    three = [r[0] * r[1] for r in D]
    allowed = {(): [three, [r[0] for r in D], [r[1] for r in D], [r[2] for r in D], [1] * 5, [r[0] * r[1] * r[2] for r in H]]}
    for i, pr in enumerate(((0, 1), (0, 2), (1, 2))):
        a, b = [k for k in range(3) if k != i]
        allowed[pr] = [three, [r[i] for r in D], [D[k][a] * H[k][i] for k in range(5)], [D[k][b] * H[k][i] for k in range(5)], [r[i] for r in H], [r[a] * r[b] for r in H]]
    cnt = miss = 0
    met = set()
    full = (1 << len(P)) - 1
    for q in range(1 << len(P)):
        if any(bin(q & inc[v]).count('1') & 1 for v in range(3, n)):
            continue
        S = tuple(v for v in range(3) if bin(q & inc[v]).count('1') & 1)
        rest = full & ~q
        k = rest
        while True:
            val = {}
            for lab, df in diff:
                key = pt[int(lab[0] == lab[1]), int(lab[0] == lab[2]), int(lab[1] == lab[2])], lab
                val[key] = val.get(key, 0) + (0 if df & k else -1 if bin(df & q).count('1') & 1 else 1)
            v = [None] * 5
            ok = len(S) != 1 and len(S) != 3
            for (p, _), x in val.items():
                ok = ok and v[p] in (None, x)
                v[p] = x
            if MUT == 'sign':
                v[3] = -v[3]           # flipping v[4] instead would only exchange listed functions
            hit = [i for i, f in enumerate(allowed.get(S, [])) if v[0] > 0 and v == [v[0] * x for x in f]]
            miss += not (ok and hit)
            if hit:
                met.add((S, hit[0]))
            cnt += 1
            if k == 0:
                break
            k = (k - 1) & rest
    say(miss == 0, 'sector expansion, active hidden vertices: %d; %d terms with even hidden charge, %d not a positive multiple of a listed function; %d of 24 functions met' % (m, cnt, miss, len(met)))


# ------------------------------------------------------------------ random networks with general cone edges
def table(fn):
    return [fn(*t) for t in RP]


CODE = {t: IX[kind(t)] for t in product(RAY, repeat=3)}


def random_edge(rnd):
    while True:
        c = [rnd.choice((0, 0, 1, 2, 3, 5)) for _ in range(3)]
        if rnd.random() < .15:
            c = [0, rnd.choice((1, 2)), 0]
        if any(c):
            return tuple(c)


def networks(cone, functions, trials, rnd):
    stats = dict(networks=0, separated=0, brute=0, hidden=0, pieces=0)
    small = [f for f in functions if max(f) < 10 ** 5]
    ok_all, why = True, ''
    for it in range(trials):
        m = rnd.randint(0, 12) if it % 3 else rnd.randint(0, 2)
        cliques = [(0, 1, 2)]
        factor = {}                   # frozenset of vertices -> list of (ordered triple, class values)
        edges = []

        def attach(a, b):
            e = random_edge(rnd)
            edges.append((a, b, e))

        for a, b in ((0, 1), (0, 2), (1, 2)):
            if rnd.random() < .4:
                attach(a, b)
        order = []
        for v in range(3, 3 + m):
            q = rnd.choice(cliques)
            nb = [x for x in q if rnd.random() < .85]
            for x in nb:
                attach(x, v)
                if rnd.random() < .15:
                    attach(x, v)
            order.append((v, q))
            for p in combinations(q, 2):
                cliques.append(p + (v,))
        glued = []
        if rnd.random() < .4:
            glued.append((rnd.choice(cliques), rnd.choice(small)))
            stats['pieces'] += 1
        # exact elimination in reverse order of construction
        live = [((a, b), cone_edge(*e)) for a, b, e in edges]
        tri = [(q, f) for q, f in glued]
        const = 1
        for v, q in reversed(order):
            here2 = [(p, k) for p, k in live if v in p]
            live = [(p, k) for p, k in live if v not in p]
            here3 = [(p, f) for p, f in tri if v in p]
            tri = [(p, f) for p, f in tri if v not in p]
            vals = []
            for t in RP:
                at = dict(zip(q, t))
                s = 0
                for r in RAY:
                    at[v] = r
                    x = 1
                    for (a, b), k in here2:
                        x *= k[at[a], at[b]]
                        if not x:
                            break
                    if x:
                        for p, f in here3:
                            x *= f[CODE[tuple(at[y] for y in p)]]
                    s += x
                vals.append(s)
            g = math.gcd(*vals)
            if g > 1:
                vals = [x // g for x in vals]
                const *= g
            tri.append((q, vals))
        w = []
        for t in RP:
            at = dict(enumerate(t))
            x = 1
            for (a, b), k in live:
                x *= k[at[a], at[b]]
            for p, f in tri:
                x *= f[CODE[tuple(at[y] for y in p)]]
            w.append(x * const)
        if max(w) == 0:
            continue
        stats['networks'] += 1
        stats['hidden'] = max(stats['hidden'], m)
        if m <= 2 and not glued:
            stats['brute'] += 1
            K = [(a, b, cone_edge(*e)) for a, b, e in edges]
            direct = []
            for t in RP:
                s = 0
                for h in product(RAY, repeat=m):
                    r = t + h
                    x = 1
                    for a, b, k in K:
                        x *= k[r[a], r[b]]
                        if not x:
                            break
                    s += x
                direct.append(s)
            if direct != w:
                ok_all, why = False, 'elimination and brute force differ'
        T, B, Xi, ZL, Z, up = forms(w)
        g = math.gcd(*w)
        if T < 0 or min(B) < 0 or Xi < 0 or ZL < 12 * T or up < 0 or cone.coefficients([x // g for x in w]) is None:
            ok_all, why = False, 'a sign statement fails'
        if not glued:
            lab = blocks(3 + m, [(a, b) for a, b, (al, be, ga) in edges if al or ga])
            sep = not lab[0] == lab[1] == lab[2]
            stats['separated'] += sep
            if (ZL == 0) != sep or (T == 0) != sep:
                ok_all, why = False, 'the equality case fails'
    say(ok_all, 'random networks with general cone edges: %d tested, up to %d hidden vertices, %d also by brute force, %d with a glued piece, %d with a separated terminal %s'
        % (stats['networks'], stats['hidden'], stats['brute'], stats['pieces'], stats['separated'], why))


# ------------------------------------------------------------------ a leaf at every terminal
def leaves(trials, rnd):
    ok = True
    for _ in range(trials):
        m = rnd.choice((0, 1))
        E = [(p, cone_edge(*random_edge(rnd))) for p in combinations(range(3 + m), 2) if rnd.random() < .75]
        f = {}
        for t in product(RAY, repeat=3):
            s = 0
            for h in product(RAY, repeat=m):
                r = t + h
                x = 1
                for (a, b), k in E:
                    x *= k[r[a], r[b]]
                s += x
            f[t] = s
        old = forms([f[t] for t in RP])
        new = forms([sum(W[r[0], t[0]] * W[r[1], t[1]] * W[r[2], t[2]] * x for t, x in f.items()) for r in RP])
        ok = ok and new[0] == 8 * old[0] and new[2] == 2 * old[0] - 8 * old[2]
    say(ok, "a leaf at every terminal, %d random graphs with general cone edges: T' = 8 T, Xi' = 2 T - 8 Xi" % trials)


# ------------------------------------------------------------------ coupling bound for a, correlation with general weights
def coupling(trials, rnd):
    n, ok, low = 0, True, None
    while n < trials:
        N = rnd.choice((3, 4, 4, 5))
        P = list(combinations(range(N), 2))
        E = [(rnd.choice(P), random_edge(rnd)) for _ in range(rnd.randint(2, min(8, 2 * len(P))))]
        K = [(p, cone_edge(*e)) for p, e in E]
        w = []
        for t in RP:
            s = 0
            for h in product(RAY, repeat=N - 3):
                r = t + h
                x = 1
                for (a, b), k in K:
                    x *= k[r[a], r[b]]
                    if not x:
                        break
                s += x
            w.append(s)
        Z = sum(c * x for c, x in zip(CN, w))
        if Z == 0:
            continue
        n += 1
        tau, pi = pair_connection(w)
        top = math.prod(al + be + 2 * ga for _, (al, be, ga) in E)               # weight of a constant assignment
        chance = [Fr(al + 2 * ga, al + be + 2 * ga) for _, (al, be, ga) in E]     # 1 - z/x
        single, both = [Fr(0)] * 3, Fr(0)
        for pick in product((0, 1), repeat=len(E)):
            pr = Fr(1)
            for s, c in zip(pick, chance):
                pr *= c if s else 1 - c
            if pr:
                lab = blocks(N, [E[i][0] for i in range(len(E)) if pick[i]])
                con = [lab[p] == lab[q] for p, q in ((0, 1), (0, 2), (1, 2))]
                for i in range(3):
                    single[i] += pr * con[i]
                both += pr * all(con)
        bound = Fr(12, 12 ** N) * (13 if MUT == 'bound' else 1)
        ok = ok and all(single[i] >= Fr(pi[i], Z) for i in range(3)) and all(both >= single[i] * single[j] for i, j in ((0, 1), (0, 2), (1, 2)))
        ok = ok and Fr(tau, Z) >= Fr(12 * top, Z) * both and Fr(12 * top, Z) >= bound
        ok = ok and all(Fr(tau, Z) >= bound * Fr(pi[i], Z) * Fr(pi[j], Z) for i, j in ((0, 1), (0, 2), (1, 2)))
        for i, j in ((0, 1), (0, 2), (1, 2)):
            if pi[i] * pi[j]:
                r = Fr(tau * Z, pi[i] * pi[j])
                low = r if low is None else min(low, r)
    say(ok, 'coupling bound a >= 12^(1-N) pi pi / Z^2 on %d random multigraphs with general cone edges' % n)
    say(low >= 1, 'tau Z >= pi pi on the same multigraphs: least ratio %s' % low)


def endpoints():
    """the two mixtures of section 8 of the note: equal rays, orthogonal rays for each pair, q, and the forms"""
    pairs = ((0, 1), (0, 2), (1, 2))

    def law(fn):
        v = [Fr(fn(*t)) for t in RP]
        z = sum(c * x for c, x in zip(CN, v))
        return [x / z for x in v]

    def mean(laws):
        return [sum(v) / len(laws) for v in zip(*laws)]

    free = law(lambda a, b, c: 1)
    equal = mean([law(lambda *t: int(t[i] == t[j])) for i, j in pairs])          # one (1,0,0) edge, the third terminal free
    hard = mean([law(lambda *t: W[t[i], t[j]]) for i, j in pairs])               # one (2,1,0) edge, the third terminal free
    tree, triangle = law(star), law(lambda a, b, c: W[a, b] * W[a, c] * W[b, c])
    out = []
    for parts in (((Fr(7, 10), free), (Fr(3, 40), equal), (Fr(9, 40), hard)), ((Fr(12, 25), free), (Fr(7, 16), tree), (Fr(33, 400), triangle))):
        mix = [sum(c * v[i] for c, v in parts) for i in range(12)]
        same = [sum(CN[k] * mix[k] for k, t in enumerate(RP) if t[i] == t[j]) for i, j in pairs]
        orth = [sum(CN[k] * mix[k] for k, t in enumerate(RP) if t[i][0] == t[j][0] and t[i] != t[j]) for i, j in pairs]
        ok = sum(c * x for c, x in zip(CN, mix)) == 1 and same == [Fr(23, 200)] * 3 and orth == [Fr(9, 40)] * 3
        out.append((ok, CN[4] * mix[4], forms(mix)))
    return out


def main():
    if MUT:
        print('deliberately broken input: ' + MUT)
    rnd = random.Random(20260917)
    say(CN == [12, 36, 36, 36, 72, 96, 96, 96, 288, 288, 288, 384], 'sizes of the twelve classes: ' + ' '.join(map(str, CN)))
    G = build_generators()
    say(len(G) == 19 and all(min(v) >= 0 for v in G.values()) and [star(*t) for t in RP] == [6 + 2 * x for x in G['R']], '19 generators, star = 6 + 2 R')
    low = {n: forms(v) for n, v in G.items()}
    say(all(f[0] >= 0 and min(f[1]) >= 0 and f[2] >= 0 and f[3] >= 12 * f[0] and f[5] >= 0 for f in low.values()), 'T, B, Xi, L - a and U - 34 b on the generators')
    facets(G)
    cone = Cone(G)
    closure(cone, G)
    fs = pieces(cone)
    larger(cone, 20 if QUICK else 120, rnd)
    relations()
    for m in (0, 1, 2):
        sectors(m)
    leaves(20 if QUICK else 60, rnd)
    networks(cone, fs, 300 if QUICK else 3000, rnd)
    coupling(100 if QUICK else 600, rnd)
    (ok1, q1, f1), (ok2, q2, f2) = endpoints()
    say(ok1 and q1 == Fr(7, 240) and f1[3] == 0 == f1[0], 'lower mixture: the three tables hold, q = %s, L = %s' % (q1, f1[3]))
    say(ok2 and q2 == Fr(41, 1000) and f2[5] == 0, 'upper mixture: the three tables hold, q = %s, U - 34 b = %s' % (q2, f2[5]))
    if bad:
        print('failed checks: %d' % len(bad))
    print('RESULT: ' + ('FAILED' if bad else 'as stated'))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
