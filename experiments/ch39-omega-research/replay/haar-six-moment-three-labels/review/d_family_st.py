"""Second reading, part D, addition: rational labels anywhere in S T, S = rotations about i, T = the 12 Hurwitz rays.
Every ray of S T is g k h^e with g = a+bi, k in {1, j}, e in {0,1,2}.  Statement checked (theorem 3' of the review):
  for three rational unit labels y_x = g_x k_x h^{e_x} (norm a^2+b^2 a square, a b != 0) a law exists iff the e_x are
  pairwise different and the angles are pairwise different mod pi; every law then has total weight 2 b_{x,m} on
  g_x h^m K and its inverse (m != 0), b_{x,0} on {g_x j, g_x k}, with b the closed form, one of them negative.
Exact arithmetic (ranks modulo a 61-bit prime for the many patterns, exact forms over Q for the weights).
Nothing is read or written.  Last line: RESULT: as stated / RESULT: FAILED"""
import sys, random
from fractions import Fraction as Fr
from itertools import product, permutations
from math import lcm, isqrt
from base import *
from closed_form import coset_weights
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
random.seed(1962); P = (1 << 61) - 1
Q4 = lambda g: (g[0], g[1], 0, 0)
def gm(g, h): return (g[0]*h[0] - g[1]*h[1], g[0]*h[1] + g[1]*h[0])
def gc(g): return (g[0], -g[1])
def lab(g, kap, e): return ray(qmul(qmul(Q4(g), J if kap else ONE), HP[e]))
def same(g, h): t = gm(g, gc(h)); return t[0] == 0 or t[1] == 0
def int_row(r):
    d = 1
    for t in r: d = lcm(d, t.denominator)
    return [int(t * d) for t in r]
cache = {}
def row(r):
    if r not in cache: cache[r] = int_row(moment_vector(r))
    return cache[r]
HR = int_row(HAAR)
def law(A):
    M = [row(r) for r in A]; r0 = rank_mod(M, P); return rank_mod(M + [HR], P) == r0
g5, g5c, g13, g17 = (4, 3), (4, -3), (12, 5), (15, 8)
trip = [(g13, g5, g5c), (g5, g13, gm(g5, g13)), (g5, g13, gm(g5, gc(g13))), (g5, (-3, 4), g13), (g5, (-4, -3), g17), (g17, g5, (3, 4)), (gm(g5, g5), g5, g13), (g13, gc(g13), gm(g13, g13))]
assert all(isqrt(a*a + b*b)**2 == a*a + b*b and a*b != 0 for t in trip for a, b in t)
good = True; n = npos = 0; seen = {}
for gs in trip:
    for kap in product((0, 1), repeat=3):
        for es in product(range(3), repeat=3):
            new = [lab(g, k, e) for g, k, e in zip(gs, kap, es)]
            if len(set(new)) < 3: continue
            pred = len(set(es)) == 3 and not any(same(gs[a], gs[b]) for a, b in ((0, 1), (0, 2), (1, 2)))
            A = tuple(address_rays(list(OLD) + new))
            if A not in seen: seen[A] = law(A)
            good &= seen[A] == pred; n += 1; npos += pred
check("law iff e pairwise different and angles pairwise different mod pi, for rational labels in S T", good, '%d label sets (%d different address sets), %d with a law' % (n, len(seen), npos))
# for a permutation e the address set is that of a label set of the note (after conjugation by j when the number of j's is odd)
g2 = True; turn = lambda g, t: gm(g, (0, 1)) if t % 2 else g
for gs in trip[:3]:
    for kap in product((0, 1), repeat=3):
        for es in permutations(range(3)):
            A = set(address_rays(list(OLD) + [lab(g, k, e) for g, k, e in zip(gs, kap, es)])); hs = gs; ks = kap
            if sum(kap) % 2: A = {ray(qmul(qmul(J, r), qbar(J))) for r in A}; hs = tuple(gc(g) for g in gs); ks = tuple(1 - k for k in kap)
            # the label with exponent e, e+1, e+2: shift of the angle by pi * (kappa of the label with exponent e_x - 1)
            pos = {es[x]: x for x in range(3)}; sh = [ks[pos[(es[x] - 1) % 3]] for x in range(3)]
            g2 &= A == set(address_rays(list(OLD) + [lab(turn(hs[x], sh[x]), 0, es[x]) for x in range(3)]))
check('for e a permutation: the address set equals that of labels g_x i^t h^{e_x} of the note (up to conjugation by j)', g2, '%d patterns' % (3 * 8 * 6))
# totals of an arbitrary law on the six ray sets, exactly over Q, for some patterns with j's
g3 = True; neg = True; cnt = 0
for gs, kap, es in ((trip[0], (0, 1, 1), (0, 1, 2)), (trip[0], (1, 0, 0), (1, 2, 0)), (trip[1], (0, 0, 1), (2, 1, 0))):
    A = address_rays(list(OLD) + [lab(g, k, e) for g, k, e in zip(gs, kap, es)]); b = coset_weights(list(gs), es)['b']
    M = [moment_vector(r) for r in A]; cols = [[M[i][t] for i in range(len(A))] for t in range(84)]
    for x in range(3):
        for m, val in b[x].items():
            if m == 0: S = {ray(qmul(Q4(gs[x]), J)), ray(qmul(Q4(gs[x]), K_))}; tgt = val
            else: C = [ray(qmul(qmul(Q4(gs[x]), HP[m]), k)) for k in KLEIN]; S = set(C) | {ray(qbar(r)) for r in C}; tgt = 2 * val
            cons, rk, F, free = solve_exact(cols, [Fr(1) if r in S else Fr(0) for r in A])
            g3 &= cons and sum(c * h for c, h in zip(F, HAAR)) == tgt; cnt += 1
    neg &= min(v for d in b for v in d.values()) < 0
check('totals on the six ray sets are the closed form for every law (exact sextic forms with values 0 and 1); one is negative', g3 and neg, '%d forms' % cnt)
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
