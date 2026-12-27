"""Second reading, part A: the existence claim, checked from the definitions.
Eleven labels = eight old ones + three new ones.  Weights: the table of section 6 of the note, typed in by hand.
Checks: address rays of all 121 ordered pairs; the 84 moment equations with fractions; an explicit symmetric
p(x, y) on the 121 pairs; exact ranks; controls that must fail.  With --write the two tables p(x, y) are written to
p_13_10_10.json and p_5_10_26.json next to this file (nothing else is written).
Last line: RESULT: as stated / RESULT: FAILED"""
import sys, os, json
from fractions import Fraction as Fr
from collections import defaultdict
from base import *
from closed_form import coset_weights
HERE = os.path.dirname(os.path.abspath(__file__)); WRITE = '--write' in sys.argv
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
def coset(q): return [ray(qmul(q, k)) for k in KLEIN]
def inverse(rs): return [ray(qbar(r)) for r in rs]
def defects(mu):
    """number of the 84 equations that fail, and total mass"""
    acc = [Fr(0)] * 84
    for r, w in mu.items():
        for t, v in enumerate(moment_vector(r)): acc[t] += w * v
    return sum(1 for t in range(84) if acc[t] != HAAR[t]), sum(mu.values())
def defects_p(labels, p):
    acc = [Fr(0)] * 84
    for (x, y), w in p.items():
        if w:
            q = qmul(labels[x], qbar(labels[y]))         # the address itself, not its ray
            for t, v in enumerate(moment_vector(q)): acc[t] += w * v
    return sum(1 for t in range(84) if acc[t] != HAAR[t])
def spread(labels, mu):
    """p(x, y): the weight of a ray divided equally among the ordered pairs with that address"""
    fib = defaultdict(list)
    for x in range(len(labels)):
        for y in range(len(labels)): fib[address(labels[x], labels[y])].append((x, y))
    assert set(mu) <= set(fib)
    p = {}
    for r, prs in fib.items():
        for xy in prs: p[xy] = mu.get(r, Fr(0)) / len(prs)
    return p, fib
def rank_test(labels):
    A = address_rays(labels)
    cons, rk, w, free = solve_exact([moment_vector(r) for r in A], HAAR)
    return cons, len(A), rk
# ---- the two label sets ------------------------------------------------------------------------------------------
g1, g2, g3 = (12, 5, 0, 0), (4, 3, 0, 0), (4, -3, 0, 0)
SET1 = [(12, 5, 0, 0), (1, 7, 1, 7), (1, -7, -7, -1)]
SET2 = [(4, 3, 0, 0), (7, 1, 7, 1), (17, -7, -7, -17)]
check('set 1 labels are g1, g2 h, g3 h^2', [ray(g1), ray(qmul(g2, HP[1])), ray(qmul(g3, HP[2]))] == SET1)
check('set 2 labels are g2, g3 h, g1 h^2', [ray(g2), ray(qmul(g3, HP[1])), ray(qmul(g1, HP[2]))] == SET2)
from math import isqrt
check('rational unit labels, denominators', [isqrt(n2(l)) for l in SET1] == [13, 10, 10] and [isqrt(n2(l)) for l in SET2] == [5, 10, 26] and all(isqrt(n2(l))**2 == n2(l) for l in SET1 + SET2))
# ---- set 1: the printed table ------------------------------------------------------------------------------------
TAB = [('K', ONE, Fr(527, 3456), False), ('hK', HP[1], Fr(1, 6), False), ('h2K', HP[2], Fr(1, 6), False),
       ('g1hK', qmul(g1, HP[1]), Fr(28561, 760320), True), ('g1h2K', qmul(g1, HP[2]), Fr(-28561, 414720), True),
       ('g2h2K', qmul(g2, HP[2]), Fr(10625, 82944), True), ('g2K', g2, Fr(625, 13824), True),
       ('g3K', g3, Fr(625, 13824), True), ('g3hK', qmul(g3, HP[1]), Fr(10625, 152064), True)]
def place(table):
    mu = defaultdict(Fr)
    for name, q, w, both in table:
        c = coset(q); assert len(set(c)) == 4
        for r in c: mu[r] += w / 4
        if both:
            for r in inverse(c): mu[r] += w / 4
    return dict(mu)
labels1 = list(OLD) + SET1
A1 = address_rays(labels1)
check('set 1: 11 different label rays', len({ray(l) for l in labels1}) == 11)
check('set 1: number of address rays 58', len(A1) == 58, len(A1))
mu1 = place(TAB)
check('set 1: every coset ray is an address ray', set(mu1) <= set(A1), '%d rays carry a coset, %d address rays do not' % (len(mu1), len(set(A1) - set(mu1))))
bad, tot = defects(mu1)
check('set 1: total mass 1', tot == 1, tot); check('set 1: all 84 equations hold exactly', bad == 0, bad)
print('         smallest and largest weight on a ray:', min(mu1.values()), max(mu1.values()))
p1, fib1 = spread(labels1, mu1)
check('set 1: p has 121 entries, is symmetric, sums to 1', len(p1) == 121 and all(p1[(x, y)] == p1[(y, x)] for x in range(11) for y in range(11)) and sum(p1.values()) == 1)
check('set 1: the 84 equations for p(x, y) with the addresses themselves', defects_p(labels1, p1) == 0)
neg = [xy for xy in p1 if p1[xy] < 0]
print('         negative entries of p:', len(neg), '| pairs with p = 0:', sum(1 for v in p1.values() if v == 0), '| value', {p1[xy] for xy in neg})
# closed form against the table
cf = coset_weights([(12, 5), (4, 3), (4, -3)], (0, 1, 2))
want = {('m', 0): Fr(527, 3456), ('m', 1): Fr(1, 6), ('m', 2): Fr(1, 6), (0, 1): Fr(28561, 760320), (0, 2): Fr(-28561, 414720), (1, 2): Fr(10625, 82944), (1, 0): Fr(625, 13824), (2, 0): Fr(625, 13824), (2, 1): Fr(10625, 152064)}
got = {('m', j): cf['m'][j] for j in range(3)}; got.update({(x, m): v for x in range(3) for m, v in cf['b'][x].items()})
check('set 1: exact closed form (section 6) reproduces the nine printed weights', got == want)
# ---- set 2: weights from the exact closed form -------------------------------------------------------------------
def table_from(gs, es):
    c = coset_weights(gs, es)
    T = [('h%dK' % j, HP[j], c['m'][j], False) for j in range(3)]
    for x in range(3):
        for m, v in c['b'][x].items(): T.append(('g%dh%dK' % (x + 1, m), qmul((gs[x][0], gs[x][1], 0, 0), HP[m]), v, True))
    return T
T2 = table_from([(4, 3), (4, -3), (12, 5)], (0, 1, 2))
print('set 2 weights (g = 4+3i, 4-3i, 12+5i; e = 0,1,2):', ', '.join('%s: %s' % (n, w) for n, q, w, b in T2))
labels2 = list(OLD) + SET2; A2 = address_rays(labels2)
check('set 2: 11 different label rays, 62 address rays', len({ray(l) for l in labels2}) == 11 and len(A2) == 62, len(A2))
mu2 = place(T2); bad, tot = defects(mu2)
check('set 2: coset rays are address rays, total mass 1, all 84 equations', set(mu2) <= set(A2) and tot == 1 and bad == 0)
check('set 2: the only negative coset weight is -28561/414720', [w for n, q, w, b in T2 if w < 0] == [Fr(-28561, 414720)])
p2, fib2 = spread(labels2, mu2)
check('set 2: p symmetric, sums to 1, 84 equations', all(p2[(x, y)] == p2[(y, x)] for x in range(11) for y in range(11)) and sum(p2.values()) == 1 and defects_p(labels2, p2) == 0)
# ---- exact ranks and controls -------------------------------------------------------------------------------------
c1 = rank_test(labels1); c2 = rank_test(labels2)
check('exact rank test, set 1: law, 58 rays, rank 56', c1 == (True, 58, 56), c1)
check('exact rank test, set 2: law, 62 rays, rank 56', c2 == (True, 62, 56), c2)
for name, S in (('set 1', SET1), ('set 2', SET2)):
    for drop in range(3):
        r = rank_test(list(OLD) + [S[t] for t in range(3) if t != drop])
        check('%s without label %d: no law' % (name, drop + 1), not r[0], r)
r = rank_test(OLD); check('old labels alone: no law', not r[0], r)
# one weight changed
for t in range(len(TAB)):
    T = [list(x) for x in TAB]; T[t][2] += Fr(1, 1000)
    b, tot = defects(place([tuple(x) for x in T]))
    if b == 0: check('control: weight %s changed must fail' % T[t][0], False)
check('control: changing any one of the nine weights by 1/1000 breaks the equations', True)
# mass kept, two weights changed
T = [list(x) for x in TAB]; T[1][2] += Fr(1, 100); T[2][2] -= Fr(1, 100)
b, tot = defects(place([tuple(x) for x in T])); check('control: moving mass from h2K to hK (total still 1) fails', tot == 1 and b > 0, '%d equations fail' % b)
# one label replaced, same table p
for new in ((1, -7, -7, 1), (1, 7, 7, 1), (3, 4, 0, 0), (12, -5, 0, 0)):
    for pos in (8, 9, 10):
        L = list(labels1); L[pos] = new
        if len({ray(l) for l in L}) < 11: continue
        b = defects_p(L, p1); r = rank_test(L)
        check('control: label %d replaced by %s: the same p fails' % (pos - 7, new), b > 0, '%d equations fail; law on the new set: %s' % (b, r[0]))
# e not pairwise different
L = list(OLD) + [ray(g1), ray(g2), ray(qmul(g3, HP[1]))]
r = rank_test(L); check('control: e = (0,0,1) with the same rotations: no law', not r[0], r)
if WRITE:
    for fn, labels, p in (('p_13_10_10.json', labels1, p1), ('p_5_10_26.json', labels2, p2)):
        out = {'labels (rays, coefficients of 1,i,j,k)': [list(l) for l in labels], 'p': [[str(p[(x, y)]) for y in range(11)] for x in range(11)]}
        json.dump(out, open(os.path.join(HERE, fn), 'w'), indent=0)
    print('wrote p_13_10_10.json, p_5_10_26.json')
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
