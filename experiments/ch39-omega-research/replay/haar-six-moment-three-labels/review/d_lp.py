"""Second reading, part D: theorem 3(b) and 3' checked by a method that does not use their proof: own linear program (c_own_lp.py) and
exact check of the sextic form it returns (positive on all address rays, Haar mean -1), for
 1. the delicate places where (E1), (E2) are dependent, angles pairwise different mod pi, e = (0,1,2);
 2. random integers (a, b), norms not squares, all six assignments e;
 3. rational labels g j^kappa h^e with at least one j.
A certificate excludes every nonnegative law, whatever its shape.
Nothing is read or written.  Last line: RESULT: as stated / RESULT: FAILED"""
import sys, random, time
from fractions import Fraction as Fr
from itertools import product, permutations
from base import *
from closed_form import qs
import c_own_lp as L
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
random.seed(1963)
def cz(g): a, b = g; n = a*a + b*b; return Fr(a*a - b*b, n), Fr(2*a*b, n)
def same(g, h): return g[0]*h[1] - g[1]*h[0] == 0 or g[0]*h[0] + g[1]*h[1] == 0
def distinct(gs): return not (same(gs[0], gs[1]) or same(gs[0], gs[2]) or same(gs[1], gs[2]))
BACK = {}
for a in range(-6, 7):
    for b in range(-6, 7):
        if (a, b) != (0, 0): BACK.setdefault(cz((a, b)), (a, b))
pt = lambda a, b: (a[0] - b[1], a[1] + b[0]); sets1 = []
for z1, z2, z3 in product(sorted(BACK), repeat=3):
    if len({z1, z2, z3}) < 3: continue
    p, q, r = pt(z2, z1), pt(z3, z2), pt(z1, z3)
    if (q[0] - p[0]) * (r[1] - p[1]) != (q[1] - p[1]) * (r[0] - p[0]): continue
    gs = [BACK[z] for z in (z1, z2, z3)]
    if 0 not in [qs(g)[1] for g in gs] and distinct(gs): sets1.append(L.labs(gs, (0, 1, 2)))
sets2 = []
while len(sets2) < 60:
    gs = [(random.randint(1, 9), random.choice([-1, 1]) * random.randint(1, 9)) for _ in range(3)]
    if 0 in [qs(g)[1] for g in gs] or not distinct(gs): continue
    sets2.append(L.labs(gs, random.choice(list(permutations(range(3))))))
sets3 = []
Q4 = lambda g: (g[0], g[1], 0, 0)
for gs in (((12, 5), (4, 3), (4, -3)), ((15, 8), (-3, 4), (21, 20))):
    for kap in product((0, 1), repeat=3):
        if any(kap):
            for es in ((0, 1, 2), (0, 2, 1), (2, 0, 1)): sets3.append([ray(qmul(qmul(Q4(g), J if k else ONE), HP[e])) for g, k, e in zip(gs, kap, es)])
for name, S in (('the delicate places', sets1), ('random integer rotations', sets2), ('rational labels with j', sets3)):
    t0 = time.time(); bad = []; mn = None
    for labels in S:
        good, m, n, how = L.certificate(labels)
        if not good: bad.append((labels, m))
        else: mn = m if mn is None else min(mn, m)
    check('%s: exactly checked certificate against nonnegative laws for all %d label sets' % (name, len(S)), not bad, 'smallest value %.3g; not found %d %s; %.0f s' % (float(mn), len(bad), bad[:3], time.time() - t0))
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
