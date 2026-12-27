#!/usr/bin/env python3
"""Second reader, part 7: sections 5 and 6 of the note and the finite statements quoted in the proposed book text.  Exact (integers, fractions).

A  cone algebra: pointwise products and compositions of I, J, K; (2,1,0) in series with itself; random series-parallel networks stay in the cone
B  Theorem 9: 27 products f_ab f_ac f_bc; the inequality; the mixture that attains 3/80; random graphs with a same-ray terminal c, by ray sums
C  what goes wrong when a hypothesis of Theorem 9 or Proposition 10 is dropped
D  the star inequality quoted in the book text, its cases of equality, and the phases with two near terminals on one ray
E  the logic of the corollary in section 6 (assignment of y>z edges to terminals), all multigraphs with at most four y>z edges
Controls that must fail: --break=class (Theorem 9 with one (2,1,0) edge at c), --break=coeff (1/12 replaced by 1/13)
Last line: RESULT: as stated / RESULT: FAILED
"""
import itertools, random, sys, time
from fractions import Fraction as Fr
import numpy as np
BREAK = next((a.split('=', 1)[1] for a in sys.argv[1:] if a.startswith('--break=')), None)
OK = True; T0 = time.time(); rng = random.Random(1946)
def check(name, cond, info=''):
    global OK; OK = OK and bool(cond); print(('[ok]   ' if cond else '[FAIL] ') + name + ('   ' + info if info else ''), flush=True)
co = np.arange(12) // 4; ID = np.eye(12, dtype=np.int64); SAME = (co[:, None] == co[None, :]).astype(np.int64); SD = SAME - ID; OT = 1 - SAME
mat = lambda e: e[0] * ID + e[1] * OT + e[2] * SD
def val(M): v = (int(M[0, 0]), int(M[0, 4]), int(M[0, 1])); assert (M == mat(v)).all(); return v
cone = lambda e: e[0] >= e[1] >= e[2] >= 0 and e[0] + e[2] >= 2 * e[1]
I, J, K = (1, 0, 0), (1, 1, 1), (2, 1, 0)
par = lambda a, b: tuple(x * y for x, y in zip(a, b)); ser = lambda a, b: val(mat(a).dot(mat(b)))
lin = lambda *t: tuple(sum(c * e[i] for c, e in t) for i in range(3))
# ------------------------------------------------------------------ A
check('pointwise: I e = e(o,o) I, J e = e, K K = K + 2 I, I K = 2 I', par(I, K) == lin((2, I)) and par(K, K) == lin((1, K), (2, I)) and all(par(J, e) == e for e in (I, J, K)))
check('in series: J J = 12 J, J K = 10 J, K K = 8 J + 4 I = (12,8,8), I neutral', ser(J, J) == lin((12, J)) and ser(J, K) == ser(K, J) == lin((10, J)) and ser(K, K) == lin((8, J), (4, I)) == (12, 8, 8) and all(ser(I, e) == e for e in (I, J, K)))
check('cone edges are the non-negative combinations: (x,y,z) = (x+z-2y) I + z J + (y-z) K', all(lin((x + z - 2 * y, I), (z, J), (y - z, K)) == (x, y, z) for x in range(6) for y in range(6) for z in range(6)))
def edge():
    c = [rng.choice((0, 0, 1, 2, 5)) for _ in range(3)]
    return lin((c[0], I), (c[1], J), (c[2], K)) if any(c) else K
def net(d): return edge() if d == 0 or rng.random() < .25 else (par if rng.random() < .5 else ser)(net(d - 1), net(d - 1))
check('2000 random series-parallel networks of cone edges combine to a cone edge', all(cone(net(4)) for _ in range(2000)))
half = Fr(3, 2); w = (Fr(12, 8), 1, 1); check('(12,8,8) is 8 times (3/2,1,1)', w == (half, 1, 1))
# ------------------------------------------------------------------ B
R0, R1, R2 = np.ix_(range(12), range(12), range(12)); rel = np.where(ID == 1, 0, np.where(OT == 1, 1, 2)); RP = [rel[R0, R1] + 0 * R2, rel[R0, R2] + 0 * R1, rel[R1, R2] + 0 * R0]
def stats(T):
    Z = int(T.sum()); s = [[Fr(int(T[r == k].sum()), Z) for k in range(3)] for r in RP]
    return Z, [a[0] - a[2] / 3 for a in s], [(3 * (a[0] + a[2]) - 1) / 2 for a in s], Fr(int(T[(RP[0] == 2) & (RP[1] == 2) & (RP[2] == 2)].sum()), Z)
tri = lambda f, g, h: mat(f)[R0, R1] * mat(g)[R0, R2] * mat(h)[R1, R2]
cm = Fr(1, 13) if BREAK == 'coeff' else Fr(1, 12)
def gap9(T): Z, L, M, q = stats(T); return Fr(1, 24) - L[0] / 8 + cm * M[0] - q                # pair 0 is {a,b}
P27 = {(f, g, h): gap9(tri(dict(I=I, J=J, K=K)[f], dict(I=I, J=J, K=K)[g], dict(I=I, J=J, K=K)[h])) for f in 'IJK' for g in 'IJK' for h in 'IJK'}
check('27 products: 1/24 - Lambda_ab/8 + M_ab/12 - q >= 0', min(P27.values()) >= 0, 'zero at ' + ' '.join(''.join(k) for k, v in P27.items() if v == 0))
U, V, T = tri(J, J, J), tri(I, I, I), tri(K, K, K); mix = [(Fr(9, 10), U), (Fr(7, 400), V), (Fr(33, 400), T)]; S = [(c, stats(x)) for c, x in mix]
check('mixture 9/10 U + 7/400 V + 33/400 T: tables 1/25, 1/100, reading 3/80', sum(c for c, _ in mix) == 1 and all(sum(c * s[1][p] for c, s in S) == Fr(1, 25) and sum(c * s[2][p] for c, s in S) == Fr(1, 100) for p in range(3)) and sum(c * s[3] for c, s in S) == Fr(3, 80))
check('value for the three tables', Fr(1, 24) - Fr(1, 200) + Fr(1, 1200) == Fr(3, 80) and Fr(3, 80) < Fr(40328827, 10 ** 9))
def law(n, edges):
    let = 'abcdefgh'; T = np.einsum(','.join(let[u] + let[v] for u, v, _ in edges) + ''.join(',' + let[i] for i in range(n)) + '->abc', *([mat(e) for _, _, e in edges] + [np.ones(12, dtype=np.int64)] * n), optimize='greedy'); return T
def redge(same):
    x, y, z = rng.choice([(1, 0, 0), (2, 1, 1), (5, 1, 1), (3, 2, 2)]) if same else rng.choice([K, K, (3, 1, 0), (3, 2, 1), (4, 2, 1), (9, 5, 1), (2, 1, 1), (1, 0, 0)]); return (x, y, z)
good = True; mg = 9; ng = 0
for _ in range(120):
    n = rng.choice((3, 4, 5)); ed = [(0, 1, redge(False)), (0, 2, redge(True)), (1, 2, redge(True))][:rng.choice((1, 2, 3))]
    for _ in range(rng.choice((3, 5, 7))):
        u, v = sorted(rng.sample(range(n), 2)); ed.append((u, v, redge(u == 2 or v == 2 or u > 2)))
    if BREAK == 'class': ed = [(0, 3, K), (1, 3, K), (2, 3, K)]; n = 4
    x = gap9(law(n, ed)); good &= x >= 0; mg = min(mg, x); ng += 1
check('Theorem 9 on %d random graphs (ray sums; borders of the cone, multiple edges, contractions, a-b edges)' % ng, good, 'smallest gap %.6f' % float(mg))
# ------------------------------------------------------------------ C
star = law(4, [(0, 3, K), (1, 3, K), (2, 3, K)]); Z, L, M, q = stats(star)
print('       star of three (2,1,0) arms: Lambda=%s M=%s q=%s, right side of Theorem 9 is %s: gap %s' % (L[0], M[0], q, Fr(1, 24) - L[0] / 8 + M[0] / 12, gap9(star)))
check('without "c has only same-ray edges" Theorem 9 fails', Fr(1, 24) - L[0] / 8 + M[0] / 12 < q)
star2 = law(5, [(0, 3, K), (1, 3, K), (4, 3, K), (2, 4, (200, 1, 1))]); Z, L, M, q = stats(star2)
check('without "edges between hidden vertices are same-ray" Theorem 9 fails although c has only a same-ray edge', Fr(1, 24) - L[0] / 8 + M[0] / 12 < q, 'gap %.5f' % float(Fr(1, 24) - L[0] / 8 + M[0] / 12 - q))
def sep(edges, n):                                                                             # all y>z edges can be given to different terminals they meet
    big = [(u, v) for u, v, (x, y, z) in edges if y > z]
    return any(all(t in e for t, e in zip(p, big)) for p in itertools.permutations(range(3), len(big))) if len(big) <= 3 else False
path = [(3, 5, K), (5, 4, K)]; direct = [(3, 4, (12, 8, 8))]; base = [(0, 3, K), (1, 4, K), (2, 3, (3, 1, 1)), (0, 4, (5, 1, 1))]
A_, B_ = law(6, base + path), law(5, base + direct)
check('a same-ray edge replaced by two (2,1,0) edges in series: same law, but the graph is outside class H', (A_ == B_).all() and sep(base + direct, 5) and not sep(base + path, 6))
one = base + [(3, 4, K)]; check('a same-ray edge replaced by a network that combines to (2,1,0): the simplified graph is outside class H', not sep(one, 5))
ring = lambda x, y: np.einsum('ij,jk,kl,li,ik,jl->', mat(K), mat(K), mat(K), mat(K), mat(x), mat(y))
z, s1, s2, b = [int(ring(x, y)) for x, y in ((J, J), (I, J), (J, I), (I, I))]
check('there the correlation used in the proof can fail: four (2,1,0) edges in a ring, opposite corners', b * z < s1 * s2, 'Z=%d single %d %d both %d, covariance %s = %.6f' % (z, s1, s2, b, Fr(b, z) - Fr(s1 * s2, z * z), b / z - s1 * s2 / z / z))
# ------------------------------------------------------------------ D
def gapE(T): Z, L, M, q = stats(T); return Fr(1, 24) - Fr(17, 200) * sum(L) / 3 + Fr(73, 300) * sum(M) / 3 - q
AR = dict(I=I, J=J, K=K); G = {}
for a in itertools.product('IJK', repeat=3): G[a] = gapE(law(4, [(t, 3, AR[x]) for t, x in enumerate(a)]))
check('q <= 1/24 - 17/200 mean(Lambda) + 73/300 mean(M) for stars with arms I, J, K, hence (multilinear) for every star with cone arms', min(G.values()) >= 0, 'zero at ' + ' '.join(''.join(k) for k, v in sorted(G.items()) if v == 0))
check('its value for the three tables is 407/10000', Fr(1, 24) - Fr(17, 5000) + Fr(73, 30000) == Fr(407, 10000))
check('equality: three independent terminals; star of (2,1,0) arms centred at a hidden vertex; the same centred at a terminal', gapE(U) == gapE(star) == gapE(law(3, [(0, 1, K), (0, 2, K)])) == 0)
two = {n: gapE(law(3, [(0, 1, I), (0, 2, e)])) for n, e in (('independent third', J), ('third by one (2,1,0)', K), ('all three', I))}
check('two terminals on one ray: strictly inside', min(two.values()) > 0, ', '.join('%s: %s = %.4f' % (k, v, float(v)) for k, v in two.items()))
print('       smallest nonzero gap of a star with arms I, J, K: %.5f' % min(float(v) for v in G.values() if v))
# ------------------------------------------------------------------ E
bad = 0; n = 0; verts = range(5)
ALL = [(u, v) for u in verts for v in verts if u < v]
for m in range(1, 5):
    for es in itertools.combinations_with_replacement(ALL, m):
        n += 1; assign = m <= 3 and any(all(t in e for t, e in zip(p, es)) for p in itertools.permutations(range(3), m))
        away = any(min(e) >= 3 for e in es); twice = any(sum(t in e for e in es) >= 2 for t in range(3)); bad += (not assign) and not (away or twice)
check('no assignment to different terminals => an edge away from the terminals, or a terminal with two', bad == 0, '%d multigraphs' % n)
extra = [es for es in ([(0, 1), (0, 2), (1, 2)], [(0, 1), (0, 3)], [(0, 1), (1, 2)]) if any(all(t in e for t, e in zip(p, es)) for p in itertools.permutations(range(3), len(es)))]
print('       graphs of class H in which some terminal meets two y>z edges (so the class is larger than "each terminal meets at most one"): %s' % extra)
print('       %.0f s' % (time.time() - T0)); print('RESULT: ' + ('as stated' if OK else 'FAILED')); sys.exit(0 if OK else 1)
