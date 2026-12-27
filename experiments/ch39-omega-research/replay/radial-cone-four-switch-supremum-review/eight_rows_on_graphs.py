#!/usr/bin/env python3
"""Second reader, part 8: the eight rows of 3.5, averaged over real graphs of class G (end to end, exact fractions).

For a graph:  E<f>  comes from the law of the near terminals summed over all rays (no expansion), composed with the leaf arms;
the probabilities of L, A_t, K_p, n come from the definition of the pinned measure (pinned_law_by_rays.py).  The rows were proved
configuration by configuration on a finite list; here both sides are computed on the graph itself, so a mismatch between the two
definitions (tight/loose arms, which pair, which terminal, normalisation of the law) would show.
Also: with l = P(L) and x_t = P(A_t) of the graph itself, E h_p(l) <= 0 and E j_t(x_t) >= 0.
Control that must fail: --break=flags (terminals b and c exchanged in the events only)
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, random, sys, time
from fractions import Fraction as Fr
BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
sys.argv = sys.argv[:1]
import pinned_law_by_rays as G
import eight_steps_own as R
OK = True; T0 = time.time(); rng = random.Random(8194)
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)
W = [R.weights(r) for r in R.ROWS]; PAIRS = ((0, 1), (0, 2), (1, 2))
def flags(ch):
    star = tuple(int(any(min(v) >= 1 and v[t] == 2 for v, X in ch)) for t in range(3)); n = min(2, sum(2 in v for v, X in ch))
    link = tuple(int(any(v[3 - a - b] == 0 and sorted((v[a], v[b])) == [1, 2] for v, X in ch)) for a, b in PAIRS)
    if BREAK == 'flags': star = (star[0], star[2], star[1]); link = (link[1], link[0], link[2])
    return star, link, n
B = G.BORDER; names = ['K', 'K', 'K', 'K+I', 'x+z=2y', 'x+z=2y, nearly K', 'inside', 'y=z', 'y=z strong', 'contract']
low = [None] * 8; ng = 0; good = [True] * 8; hj = True; strong = 0
while ng < 260:
    n = rng.choice((3, 4, 4, 5, 5)); prs = [(u, v) for u in range(3) for v in range(u + 1, n)]
    e = [(u, v, B[rng.choice(names)]) for u, v in (rng.choice(prs) for _ in range(rng.randint(2, 6)))]
    if n == 5: e.append((3, 4, rng.choice([(1, 1, 1), (2, 1, 1), (31, 1, 1), (1, 0, 0)])))
    if G.size(e) > 9: continue
    g = G.Graph(n, e, {j: rng.random() < .5 for j in range(len(e))}); ng += 1; fam = {}; Z = 0
    for om in itertools.product((0, 1), repeat=g.ne):
        cl = g.clusters(om); ent = [[[j for j, (t, v) in enumerate(g.kd) if t == s and v in X] for s in range(3)] for X in cl]
        for si in itertools.product((0, 1), repeat=g.nk):
            w = g.weight_formula(om, si, cl); Z += w; ch = []
            for X, en in zip(cl, ent):
                v = tuple(0 if (g.term[s] not in X and not en[s]) else 2 if (g.term[s] in X or any(si[j] for j in en[s][1:])) else 1 for s in range(3))
                if sum(a > 0 for a in v) >= 2: ch.append((v, X))
            k = flags(ch); fam[k] = fam.get(k, 0) + w
    D = g.law_direct(); val = [Fr(D[(0,) + R.REP[i]]) / (g.den * Z) for i in range(R.NC)]            # average of the normalised law on the 12 classes
    pr = lambda f: Fr(sum(w for k, w in fam.items() if f(*k)), Z); PL = pr(lambda s, l, m: m >= 1); strong += PL > 0
    for p in range(3): hj &= (1 - PL) * pr(lambda s, l, m: l[p] and m >= 2) - PL * pr(lambda s, l, m: l[p] and m == 1) <= 0
    for t in range(3):
        o = [s for s in range(3) if s != t]; a = pr(lambda s, l, m: s[t]); hj &= pr(lambda s, l, m: s[t] and (s[o[0]] or s[o[1]])) - a * pr(lambda s, l, m: s[o[0]] or s[o[1]]) >= 0
    for r, row in enumerate(R.ROWS):
        ev = sum(Fr(w, Z) * R.flagpart(row, k) for k, w in fam.items()); V, den = W[r]
        x = min(ev + sum(a * b for a, b in zip(w, val)) / den for w in V); good[r] &= x >= R.NOTE[r] * Fr(9, 10); low[r] = x if low[r] is None else min(low[r], x)
for r in range(8): check('row %d on %d graphs, all arm vertices: positive, not below the minimum of the finite list' % (r + 1, ng), good[r] and low[r] > 0, 'smallest %.4e' % float(low[r]))
check('E h_p(P(L)) <= 0 and E j_t(P(A_t)) >= 0 on the same graphs', hj, '%d of them with P(L) > 0' % strong)
print('       %.0f s' % (time.time() - T0)); print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
