"""Second reading: which of the 96 maps x -> o x conj(o) v send the family of the note to itself (as address sets).
Checked: conjugation by j+k (and j-k) sends the address set of (g_x, e_x) to that of (conj(g_x) i^t, -e_x) for some t.
So the assignments e and -e give the same problem; the statement in section 8 that the family is not closed is about the
labels themselves.  Nothing is read or written.  Last line: RESULT: as stated / RESULT: FAILED"""
import sys
from itertools import permutations, product
from math import isqrt
from base import *
Q4 = lambda g: (g[0], g[1], 0, 0)
lab = lambda g, e: ray(qmul(Q4(g), HP[e % 3]))
conj = lambda o, r: ray(qmul(qmul(o, r), qbar(o)))
den = lambda r: isqrt(n2(r))
ok = True
for gs in ([(12, 5), (4, 3), (4, -3)], [(15, 8), (12, 5), (4, -3)]):
    for o in ((0, 0, 1, 1), (0, 0, 1, -1)):
        good = {conj(o, u) for u in OLD} == {ray(u) for u in OLD}; hits = []
        for es in permutations(range(3)):
            L = [lab(g, e) for g, e in zip(gs, es)]; A = {conj(o, r) for r in address_rays(list(OLD) + L)}; hit = []
            for th in product((0, 1), repeat=3):
                hs = [((g[1], g[0]) if t else (g[0], -g[1])) for g, t in zip(gs, th)]          # conj(g) or conj(g) i
                if set(address_rays(list(OLD) + [lab(h, -e) for h, e in zip(hs, es)])) == A: hit.append(th)
            good &= len(hit) == 1; hits.append((es, hit))                                       # exactly one t
            good &= sorted(map(den, L)) == sorted(den(lab(g, -e)) for g, e in zip(gs, es))
        ok &= good; print('[ok]    ' if good else '[FAILED]', gs, 'o =', o, ': image is the problem (conj(g_x) i^t, -e_x), same denominators', hits)
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
