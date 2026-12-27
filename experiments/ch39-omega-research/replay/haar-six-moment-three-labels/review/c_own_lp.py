"""Second reading, part C: own search for certificates and own exact check, for label sets chosen by the reviewer.
F(q) = -1 + sum_{l=1,2,3} sum_{ij} S^l_ij D^l_ij(q)  (D^l in the rational basis of harm.py).  F |q|^6 is a sextic form.
Haar mean of F is -1: every D^l_ij (l >= 1) has mean zero, which is checked exactly by integrating it with an exact
cubature formula for sextic forms (the signed law of example 1, itself checked against the 84 moments in a_existence.py).
The linear program (HiGHS) works with symmetric S^l in a normalised basis (49 variables); its output is rounded to
rationals and F > 0 on every address ray is checked with fractions.  Only the exact check counts.
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, time
from fractions import Fraction as Fr
from itertools import permutations
import numpy as np
from scipy.optimize import linprog
from base import *
from harm import Dmat, NORM
from a_existence_core import law_on_rays
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
IDX = [(l, i, j) for l in (1, 2, 3) for i in range(2*l+1) for j in range(2*l+1)]
_D = {}
def D83(r):
    v = _D.get(r)
    if v is None:
        M = {l: Dmat(l, r) for l in (1, 2, 3)}; v = [M[l][i][j] for l, i, j in IDX]; _D[r] = v
    return v
mu = law_on_rays([(12, 5), (4, 3), (4, -3)], (0, 1, 2))
acc = [Fr(0)] * 83; tot = Fr(0); mom = [Fr(0)] * 84
for r, w in mu.items():
    tot += w
    for t, v in enumerate(D83(r)): acc[t] += w * v
    for t, v in enumerate(moment_vector(r)): mom[t] += w * v
check('cubature: the signed law integrates the 84 monomials exactly; all D^l_ij (l = 1,2,3) have mean 0', mom == HAAR and tot == 1 and not any(acc))
# symmetric matrices in the normalised basis: <b_i, D b_j>/(|b_i||b_j|) = Dmat[i][j] |b_i|/|b_j|
nr = {l: [float(x)**0.5 for x in NORM[l]] for l in NORM}
SYM = [(l, i, j) for l in (1, 2, 3) for i in range(2*l+1) for j in range(i, 2*l+1)]
POS = {ij: t for t, ij in enumerate(IDX)}
def feature(v):
    out = []
    for l, i, j in SYM:
        a = float(v[POS[(l, i, j)]]) * nr[l][i] / nr[l][j]
        if i != j: a += float(v[POS[(l, j, i)]]) * nr[l][j] / nr[l][i]
        out.append(a)
    return out
def certificate(labels, verbose=False):
    A = address_rays(list(OLD) + labels); n = len(A)
    G = np.array([feature(D83(r)) for r in A])
    best = None
    for method, bound in (('highs-ds', 50.0), ('highs-ipm', 1e3), ('highs', 1e4), ('highs', 1e6)):
        # maximise delta:  -1 + G s >= delta
        c = np.zeros(len(SYM) + 1); c[-1] = -1
        r = linprog(c, A_ub=np.hstack([-G, np.ones((n, 1))]), b_ub=-np.ones(n), bounds=[(-bound, bound)] * len(SYM) + [(None, 10.0)], method=method)
        if r.x is None or r.x[-1] <= 0: best = None if r.x is None else r.x[-1]; continue
        for den in (10**4, 10**7, 10**10):
            S = {}
            for t, (l, i, j) in enumerate(SYM):
                x = r.x[t]
                S[(l, i, j)] = Fr(int(round(x * nr[l][i] / nr[l][j] * den)), den)
                if i != j: S[(l, j, i)] = Fr(int(round(x * nr[l][j] / nr[l][i] * den)), den)
            coef = [S[ij] for ij in IDX]
            vals = [-1 + sum(c * v for c, v in zip(coef, D83(a)) if c) for a in A]
            if min(vals) > 0: return True, min(vals), n, (method, bound, den)
    return False, best, n, None
Q4 = lambda g: (g[0], g[1], 0, 0)
def labs(gs, es): return [ray(qmul(Q4(g), HP[e])) for g, e in zip(gs, es)]
ti = lambda g: (-g[1], g[0])
if __name__ == '__main__':
    sets = []
    for es in permutations(range(3)):
        sets.append((((21, 20), (21, -20), (4, 3)), es)); sets.append((((21, 20), (4, 3), (12, 5)), es)); sets.append((((21, 20), (21, -20), (12, 5)), es))
        sets.append((((99, 20), (21, -20), (77, 36)), es)); sets.append((((55, 48), (55, -48), (21, 20)), es)); sets.append((((13, 84), (21, 20), (3, 4)), es))
        sets.append((((697, 696), (697, -696), (4, 3)), es))            # denominators 985: angle 89.92 degrees
    # representatives g i instead of g: not covered by the scan of the note
    for eps in ((0, 0, 1), (0, 1, 0), (1, 0, 0)):
        for es in ((0, 1, 2), (0, 2, 1), (1, 0, 2)):
            g = ((12, 5), (4, 3), (4, -3)); sets.append((tuple(ti(x) if t else x for x, t in zip(g, eps)), es))
            g = ((21, 20), (21, -20), (4, 3)); sets.append((tuple(ti(x) if t else x for x, t in zip(g, eps)), es))
    t0 = time.time(); bad = []; mn = None
    for gs, es in sets:
        good, m, n, how = certificate(labs(gs, es))
        if not good: bad.append((gs, es, m))
        else: mn = m if mn is None else min(mn, m)
    check('own certificates, exact, for %d label sets (near 90 degrees and representatives outside the scan)' % len(sets), not bad, 'smallest value %.3g; not found: %s; %.0f s' % (float(mn), bad[:4], time.time() - t0))
    # controls: sets with a nonnegative law must not get a certificate
    for name, L in (('four known labels', [(4, 3, 0, 0), (1, 7, 1, 7), (4, -3, 0, 0), (7, 1, 7, 1)]), ('labels 1+i, (1,7,1,7), (1,-7,-7,-1) (s_a = 0)', [(1, 1, 0, 0), (1, 7, 1, 7), (1, -7, -7, -1)])):
        good, m, n, how = certificate(L)
        check('control: %s: no certificate is found' % name, not good, 'best delta %s' % m)
    print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
