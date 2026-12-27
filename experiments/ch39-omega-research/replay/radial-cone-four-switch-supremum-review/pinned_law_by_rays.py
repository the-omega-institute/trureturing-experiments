#!/usr/bin/env python3
"""Second reader, part 1: Lemmas 4, 5, 6 of the note, by definition, in integers, on small graphs of class G_0.

Everything is recomputed from the raw cone edges (x,y,z); nothing is taken from the programs of the note.
For every graph
  a. law of the three near terminals: sum over all rays of all other vertices (integers);
  b. host conversion, then the configurations (omega, sigma) of the PINNED graph.  The weight of a configuration is obtained by
     summing over the rays of the non-terminal vertices (graphs with at most 3 of them) or, in the larger graphs, by the
     cluster formula kappa in {1,9,12}, which part a.-b. verifies on the small ones;
  c. Lemma 5:  law = sum psi * product of normalised kernels;
  d. Lemma 4:  the lattice condition for every configuration and every pair of coordinates;
  e. Lemma 6 (1), (2), and inside the proof of (2): for every vertex set X and every inner configuration which makes X a cluster of
     type K_p, the conditional probability of a further chain with a tight arm is at most P(L);  plus monotonicity of L, A_t.
     The same with "chain" in place of "chain with a tight arm" (this is how the proposed book text words it).
Edge types are placed on the borders of the cone:  x=y=z, y=z, z=0, x+z=2y, y=z=0, and double edges are included.
Control that must fail:  --break=unpinned  (the K weighted law without pinning in place of the pinned law, part d).
"""
import itertools, sys, random, time
from fractions import Fraction as Fr
from math import prod

BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
OK = True; T0 = time.time()
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)

co = [r // 4 for r in range(12)]
def rel(r, s): return 0 if r == s else (1 if co[r] != co[s] else 2)          # same ray / other coset / same coset
KV = (2, 1, 0); LV = (1, 1, 0); IV = (1, 0, 0)
K = [[KV[rel(r, s)] for s in range(12)] for r in range(12)]
I = [[IV[rel(r, s)] for s in range(12)] for r in range(12)]

class Graph:
    """n vertices, 0,1,2 are the near terminals; raw edges (u,v,(x,y,z)) with integers"""
    def __init__(g, n, edges, owner=None):
        g.n = n; g.raw = edges
        for u, v, (x, y, z) in edges:
            assert x >= y >= z >= 0 and x + z >= 2 * y and x > 0
            assert u < 3 or v < 3 or y == z
        # contraction of (x,0,0)
        par = list(range(n))
        def f(i):
            while par[i] != i: i = par[i]
            return i
        for u, v, (x, y, z) in edges:
            if y == 0:
                a, b = sorted((f(u), f(v))); par[b] = a
        lab = {}; g.at = [lab.setdefault(f(i), len(lab)) for i in range(n)]; N = len(lab)
        g.term = [g.at[t] for t in range(3)]
        g.rc = []; g.kd = []; g.den = Fr(1)                                   # same-ray edges (u,v,closed,open), K edges (group, vertex)
        for j, (u, v, (x, y, z)) in enumerate(edges):
            if y == 0: g.den *= Fr(x); continue
            U, V = g.at[u], g.at[v]
            if y == z:
                if x > y: g.rc.append((U, V, y, x - y))
                else: g.den *= y
                continue
            if u < 3 and v < 3 and owner and owner.get(j): t, w = v, u         # an edge between two near terminals: whose group?
            else: t, w = (u, v) if u < 3 else (v, u)
            W = g.at[w]
            if z == 0:
                g.den *= Fr(1, 2); g.kd.append((t, W))
                if x > 2 * y: g.rc.append((g.at[t], W, 2 * y, x - 2 * y))
                else: g.den *= 2 * y
            else:
                h = N; N += 1; g.kd.append((t, h)); g.rc.append((h, W, z, 10 * (y - z)))
                if x > 2 * y - z: g.rc.append((g.at[t], W, 2 * y - z, x - 2 * y + z)); g.den /= 10 * (2 * y - z)
                else: g.den /= 10
        g.N = N; g.ne = len(g.rc); g.nk = len(g.kd); g.m = g.ne + g.nk

    def law_direct(g):
        """relation class of the terminals -> sum over all other rays, terminal 0 on ray 0"""
        out = {}
        hid = g.n - 3
        rays = [0] * g.n
        inc = [[] for _ in range(g.n)]                                         # edges closed off when vertex i is assigned
        for u, v, w in g.raw: inc[max(u, v)].append((min(u, v), w))
        def go(i):
            if i == g.n: return 1
            s = 0
            for r in range(12):
                rays[i] = r; p = 1
                for u, w in inc[i]:
                    p *= w[rel(rays[u], r)]
                    if not p: break
                if p: s += p * go(i + 1)
            return s
        for r1 in range(12):
            for r2 in range(12):
                rays[0], rays[1], rays[2] = 0, r1, r2
                p = 1
                for i in (1, 2):
                    for u, w in inc[i]: p *= w[rel(rays[u], rays[i])]
                out[(0, r1, r2)] = p * go(3) if p else 0
        return out

    def clusters(g, om):
        par = list(range(g.N))
        def f(i):
            while par[i] != i: i = par[i]
            return i
        for b, (u, v, c, o) in zip(om, g.rc):
            if b:
                a, b2 = f(u), f(v)
                if a != b2: par[max(a, b2)] = min(a, b2)
        cl = {}
        for i in range(g.N): cl.setdefault(f(i), []).append(i)
        return list(cl.values())

    def weight_formula(g, om, si, cl=None):
        w = prod(o if b else c for b, (u, v, c, o) in zip(om, g.rc))
        for X in cl or g.clusters(om):
            ent = [si[j] for j, (t, v) in enumerate(g.kd) if v in X]
            w *= 1 if any(t in X for t in g.term) or any(ent) else (9 if ent else 12)
        return w

    def weight_rays(g, om, si, pinned=True):
        """sum over the rays of all vertices, terminals on ray 0 (pinned) -- by definition, not by clusters"""
        free = [i for i in range(g.N) if i not in g.term]; tot = 0
        for rs in itertools.product(range(12), repeat=len(free)):
            ray = [0] * g.N
            for i, r in zip(free, rs): ray[i] = r
            p = 1
            for b, (u, v, c, o) in zip(om, g.rc):
                p *= (o if ray[u] == ray[v] else 0) if b else c
                if not p: break
            if not p: continue
            for b, (t, v) in zip(si, g.kd):
                p *= (IV if b else LV)[rel(0, ray[v])]
                if not p: break
            tot += p
        return tot

def kernel(v):
    """k_v as a function on triples of rays, by summation over the centre"""
    fn = {0: lambda r, s: 1, 1: lambda r, s: K[r][s], 2: lambda r, s: I[r][s]}
    memo = {}
    def k(rs):
        key = (rel(rs[0], rs[1]), rel(rs[0], rs[2]), rel(rs[1], rs[2]))
        if key not in memo: memo[key] = sum(prod(fn[v[t]](rs[t], s) for t in range(3)) for s in range(12))
        return memo[key]
    return k
KER = {v: kernel(v) for v in itertools.product(range(3), repeat=3)}
PAIRS = ((0, 1), (0, 2), (1, 2))

def analyse(g, small):
    """returns dictionary of verdicts for one graph"""
    res = {}
    conf = {}; info = {}
    for om in itertools.product((0, 1), repeat=g.ne):
        cl = g.clusters(om)
        ent = [[[j for j, (t, v) in enumerate(g.kd) if t == s and v in X] for s in range(3)] for X in cl]
        for si in itertools.product((0, 1), repeat=g.nk):
            w = g.weight_formula(om, si, cl)
            if small: res['kappa'] = res.get('kappa', True) and w == g.weight_rays(om, si)
            conf[om + si] = w
            chains = []
            for X, en in zip(cl, ent):
                v = tuple(0 if (g.term[s] not in X and not en[s]) else 2 if (g.term[s] in X or any(si[j] for j in en[s][1:])) else 1 for s in range(3))
                if sum(a > 0 for a in v) >= 2: chains.append((v, tuple(X)))
            info[om + si] = chains
    Z = sum(conf.values())
    # Lemma 5
    D = g.law_direct(); S = {}
    fam = {}
    for c, w in conf.items():
        k = tuple(sorted(v for v, X in info[c])); fam[k] = fam.get(k, 0) + w
    good = True
    for rs, d in D.items():
        s = sum(Fr(w) * prod(Fr(KER[v](rs), KER[v]((0, 0, 0))) for v in k) for k, w in fam.items()) * g.den
        good &= s == d
    res['lemma5'] = good
    # Lemma 4, all configurations and pairs of coordinates (only the kappa part matters, the edge weights cancel)
    if g.m <= 11:
        good = True
        for c in conf:
            zero = [i for i in range(g.m) if not c[i]]
            for a, b in itertools.combinations(zero, 2):
                ca = c[:a] + (1,) + c[a + 1:]; cb = c[:b] + (1,) + c[b + 1:]; cab = ca[:b] + (1,) + ca[b + 1:]
                if conf[cab] * conf[c] < conf[ca] * conf[cb]: good = False
        res['lattice'] = good
    # events
    def flags(ch):
        L = any(2 in v for v, X in ch); A = tuple(any(min(v) >= 1 and v[t] == 2 for v, X in ch) for t in range(3))
        n = sum(2 in v for v, X in ch); link = [0, 0, 0]
        for v, X in ch:
            T = tuple(t for t in range(3) if v[t])
            if len(T) == 2 and sorted(v[t] for t in T) == [1, 2]: link[PAIRS.index(T)] += 1
        return L, A, n, link
    FL = {c: flags(info[c]) for c in conf}
    mono = True
    for c in conf:
        for i in range(g.m):
            if not c[i]:
                d = c[:i] + (1,) + c[i + 1:]
                if FL[c][0] and not FL[d][0]: mono = False
                if any(x and not y for x, y in zip(FL[c][1], FL[d][1])): mono = False
    res['monotone'] = mono
    PL = sum(w for c, w in conf.items() if FL[c][0])
    s1 = s2 = True; tight1 = tight2 = None
    for t in range(3):
        a = sum(w for c, w in conf.items() if FL[c][1][t]); b = sum(w for c, w in conf.items() if any(FL[c][1][s] for s in range(3) if s != t))
        ab = sum(w for c, w in conf.items() if FL[c][1][t] and any(FL[c][1][s] for s in range(3) if s != t))
        s1 &= ab * Z >= a * b
        if a and b: q = Fr(a * b, ab * Z) if ab else None; tight1 = max(tight1 or 0, q) if q is not None else 99
    for p in range(3):
        k1 = sum(w for c, w in conf.items() if FL[c][3][p] and FL[c][2] == 1); k2 = sum(w for c, w in conf.items() if FL[c][3][p] and FL[c][2] >= 2)
        s2 &= (Z - PL) * k2 <= PL * k1
        n1 = sum(w * FL[c][3][p] for c, w in conf.items() if FL[c][2] == 1); n2 = sum(w * FL[c][3][p] for c, w in conf.items() if FL[c][2] >= 2)
        s2 &= (Z - PL) * n2 <= PL * n1                                         # the stronger form with N_p
        if PL * k1: tight2 = max(tight2 or 0, Fr((Z - PL) * k2, PL * k1))
    res['lemma6.1'] = s1; res['lemma6.2'] = s2; res['r1'] = tight1; res['r2'] = tight2
    # the step inside the proof: fix X, its inner open edges and the lit edges entering it
    tab = {}
    for c, w in conf.items():
        for v, X in info[c]:
            if sorted(v) == [0, 1, 2]:
                inner = tuple(c[i] for i, (a, b, _, _) in enumerate(g.rc) if a in X and b in X) + tuple(c[g.ne + j] for j, (t, u) in enumerate(g.kd) if u in X)
                e = tab.setdefault((X, inner), [0, 0]); e[0] += w; e[1] += w if FL[c][2] >= 2 else 0
    res['step'] = all(b * Z <= PL * a for a, b in tab.values()); res['nX'] = len(tab)
    # the sentence of the book text: given one cluster that links two (or three) near terminals, another one elsewhere is not more likely
    tab = {}; PC = sum(w for c, w in conf.items() if info[c])
    for c, w in conf.items():
        for v, X in info[c]:
            inner = tuple(c[i] for i, (a, b, _, _) in enumerate(g.rc) if a in X and b in X) + tuple(c[g.ne + j] for j, (t, u) in enumerate(g.kd) if u in X)
            e = tab.setdefault((X, inner), [0, 0]); e[0] += w; e[1] += w if len(info[c]) >= 2 else 0
    res['book'] = all(b * Z <= PC * a for a, b in tab.values()); res['nY'] = len(tab)
    return res

BORDER = {'K': (2, 1, 0), 'K+I': (5, 1, 0), 'x+z=2y': (3, 2, 1), 'x+z=2y, nearly K': (19, 10, 1), 'inside': (4, 2, 1), 'y=z': (2, 1, 1), 'y=z strong': (31, 1, 1), 'x=y=z': (1, 1, 1), 'contract': (1, 0, 0)}
def size(edges):
    s = 0
    for u, v, (x, y, z) in edges:
        if y == 0: continue
        if y == z: s += x > y
        elif z == 0: s += 1 + (x > 2 * y)
        else: s += 2 + (x > 2 * y - z)
    return s
def main():
    global OK
    # ------------------------------------------------------------------------------------------------ graphs
    rng = random.Random(194)
    def hosts(n, edges): return n - 3 + sum(1 for u, v, (x, y, z) in edges if y > z > 0) - sum(1 for u, v, w in edges if w[1] == 0)

    GRAPHS = []
    # (i) every multiset of three terminal edges on one hidden vertex: 4 vertices, all border types, double edges included
    opts4 = [(u, v, t) for u, v in ((0, 1), (0, 2), (1, 2), (0, 3), (1, 3), (2, 3)) for t in ('K', 'K+I', 'x+z=2y', 'inside', 'y=z')]
    fam4 = list(itertools.combinations_with_replacement(opts4, 3))
    rng.shuffle(fam4)
    for e in fam4[:170]: GRAPHS.append((4, [(u, v, BORDER[t]) for u, v, t in e]))
    # (ii) five vertices, two hidden ones joined by a same-ray edge of weight 0, 1, 30 or contracted; four or five terminal edges
    pairs5 = [(0, 1), (0, 2), (1, 2)] + [(t, h) for t in range(3) for h in (3, 4)]
    for _ in range(170):
        e = [(u, v, BORDER[rng.choice(['K', 'K', 'K', 'K+I', 'x+z=2y', 'x+z=2y, nearly K', 'inside', 'y=z', 'y=z strong', 'contract'] if rng.random() < .5 else ['K', 'K+I', 'y=z strong'])]) for u, v in (rng.choice(pairs5) for _ in range(rng.choice((4, 5, 6))))]
        e.append((3, 4, rng.choice([(1, 1, 1), (2, 1, 1), (31, 1, 1), (1, 0, 0)]))); GRAPHS.append((5, e))
    # (iii) hand made: two stars centred at two near terminals; doubled edges; the ring of four K edges with diagonals
    k = BORDER['K']; s = (8, 1, 1)
    GRAPHS += [(5, [(0, 3, k), (1, 3, k), (2, 3, k), (0, 4, k), (1, 4, k), (2, 4, k), (3, 4, (3, 1, 1))]),
               (5, [(0, 3, k), (1, 4, k), (0, 4, k), (1, 3, k), (3, 4, (5, 1, 1)), (0, 1, (5, 1, 1))]),
               (4, [(0, 3, k), (0, 3, k), (1, 3, k), (1, 3, k), (2, 3, k), (2, 3, k)]),
               (3, [(0, 1, k), (0, 2, k), (1, 2, k), (0, 1, k)]), (3, [(0, 1, k), (0, 2, k), (1, 2, k), (0, 1, s), (0, 2, s), (1, 2, s)]),
               (5, [(0, 1, k), (1, 0, k), (0, 3, k), (1, 3, k), (2, 4, k), (3, 4, s), (2, 3, k)]),
               (6, [(0, 3, k), (1, 4, k), (2, 5, k), (3, 4, s), (4, 5, s), (3, 5, s), (0, 4, s), (1, 5, s), (2, 3, s)]),
               (6, [(0, 3, k), (0, 4, k), (1, 4, k), (1, 5, k), (2, 5, k), (2, 3, k), (3, 4, s), (4, 5, s), (3, 5, s)])]

    if BREAK == 'unpinned':
        # ring a - 3 - b - 4 - a of K edges with same-ray diagonals a-b and 3-4: open-edge law WITHOUT pinning
        def Z(op):                                                                 # number of proper colourings weighted by K with the open diagonals identified
            s = 0
            for a, h, b, l in itertools.product(range(12), repeat=4):
                if (op[0] and a != b) or (op[1] and h != l): continue
                s += K[a][h] * K[h][b] * K[b][l] * K[l][a]
            return s
        z = {op: Z(op) for op in itertools.product((0, 1), repeat=2)}
        print('       weights without pinning', z); check('lattice condition without pinning on the ring of four K edges', z[1, 1] * z[0, 0] >= z[1, 0] * z[0, 1], '%d < %d ; covariance %s = %.5f' % (z[1, 1] * z[0, 0], z[1, 0] * z[0, 1], Fr(z[1, 1], z[0, 0]) - Fr(z[1, 0] * z[0, 1], z[0, 0] ** 2), float(Fr(z[1, 1], z[0, 0]) - Fr(z[1, 0] * z[0, 1], z[0, 0] ** 2))))
        print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)

    verd = {}; cnt = 0; nsmall = 0; r1 = r2 = Fr(0); nX = nY = 0; skipped = 0; nconf = 0
    for n, e in GRAPHS:
        if size(e) > 12: skipped += 1; continue
        own = {j: rng.random() < .5 for j in range(len(e))}
        g = Graph(n, e, own)
        small = (g.N - len(set(g.term)) <= 2 and g.m <= 8)
        r = analyse(g, small); cnt += 1; nsmall += small; nconf += 2 ** g.m
        if r['r1'] is not None: r1 = max(r1, r['r1'])
        if r['r2'] is not None: r2 = max(r2, r['r2'])
        nX += r['nX']; nY += r['nY']
        for key, v in r.items():
            if isinstance(v, bool):
                a = verd.setdefault(key, [0, 0]); a[0] += 1; a[1] += not v
                if not v: print('   violated', key, n, e, own)
    print('       %d graphs (%d with more than 12 coordinates left out), %d configurations, %.0f s' % (cnt, skipped, nconf, time.time() - T0))
    NAME = {'kappa': 'weights kappa = 1, 9, 12: equal to the sum over rays for every configuration', 'lemma5': 'Lemma 5: law of the near terminals = mixture of normalised products, exactly', 'lattice': 'Lemma 4: lattice condition at every configuration and pair of coordinates',
            'monotone': 'L and A_t are increasing', 'lemma6.1': 'Lemma 6 (1)', 'lemma6.2': 'Lemma 6 (2), with the indicator of K_p and with N_p', 'step': 'step of the proof: P(another tight chain | X, inner configuration) <= P(L)',
            'book': 'sentence of the book text: P(another chain | X is a chain, inner configuration) <= P(some chain)'}
    for key in NAME: check(NAME[key], verd[key][1] == 0, '%d graphs%s' % (verd[key][0], {'step': ', %d sets X with inner configuration' % nX, 'book': ', %d sets X with inner configuration' % nY}.get(key, '')))
    print('       largest P(A_t)P(B_t)/P(A_t and B_t) = %.6f ; largest (1-P(L))P(K_p,n>=2)/(P(L)P(K_p,n=1)) = %.6f' % (float(r1), float(r2)))
    # the ring again, pinned: near terminals 0 and 1 are opposite corners
    g = Graph(5, [(0, 3, k), (1, 3, k), (0, 4, k), (1, 4, k), (0, 1, (2, 1, 1)), (3, 4, (2, 1, 1))])
    w = {om: sum(g.weight_formula(om, si) for si in itertools.product((0, 1), repeat=g.nk)) for om in itertools.product((0, 1), repeat=2)}
    check('ring of four K edges, terminals pinned: open-edge law satisfies the lattice condition', w[1, 1] * w[0, 0] >= w[0, 1] * w[1, 0], str(w) + ' (equality: %s)' % (w[1, 1] * w[0, 0] == w[0, 1] * w[1, 0]))
    # Lemma 6 (2) itself needs the pinning.  a-b: 1+40I ; a-h: one K ; b-h: two K, so K^2 = K + 2I at h.  States of (edge a-b, arm of b at h):
    #   closed,loose: no tight chain | closed,tight: K_ab, n=1 | open,loose: n=1, not K_ab | open,tight: K_ab, n=2      (open: {a,b} is a chain with two tight arms)
    def four(rays):
        s = {k: 0 for k in itertools.product((0, 1), repeat=2)}
        for ra, rb in rays:
            for op in (0, 1):
                f = 40 * I[ra][rb] if op else 1
                s[op, 0] += f * sum(K[ra][h] * K[rb][h] for h in range(12)); s[op, 1] += f * sum(K[ra][h] * 2 * I[rb][h] for h in range(12))
        return s, (s[0, 0] * s[1, 1], (s[0, 1] + s[1, 0] + s[1, 1]) * s[0, 1])             # (1-P(L)) P(K,n>=2)  against  P(L) P(K,n=1)
    fr, un = four(itertools.product(range(12), repeat=2)); pi, pn = four([(0, 0)])
    check('Lemma 6 (2) is false without pinning, true with it, on one hidden vertex', un[0] > un[1] and pn[0] <= pn[1], 'summed over the rays of a, b: %s, %d > %d ; pinned: %s, %d <= %d' % (list(fr.values()), un[0], un[1], list(pi.values()), pn[0], pn[1]))
    print('       time %.0f s' % (time.time() - T0))
    print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)


if __name__ == '__main__': main()
