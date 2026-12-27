"""Second reading, part B item 7: exact tests of wordings and of what they leave out.
 1. "constant on each of the fifteen cosets" (section 0) against "combination of uniform coset measures" (section 4).
 2. uniqueness: of the weights on address rays, not of p(x, y).
 3. s_a = 0: an explicit nonnegative coset-uniform law, so the hypothesis s_1 s_2 s_3 != 0 of theorem 2 is needed.
 4. one representative per class mod pi: g and g i give different label sets with different new-new addresses.
Last line: RESULT: as stated / RESULT: FAILED"""
import sys
from fractions import Fraction as Fr
from itertools import product
from base import *
from closed_form import coset_weights, qs
ok = True
def check(name, c, info=''):
    global ok; ok &= bool(c); print(('[ok]     ' if c else '[FAILED] ') + name + ('   ' + str(info) if info != '' else ''), flush=True)
Q4 = lambda g: (g[0], g[1], 0, 0)
cs = lambda q: [ray(qmul(q, k)) for k in KLEIN]
inv = lambda rs: [ray(qbar(r)) for r in rs]
def fifteen(gs, es):
    out = [('h%dK' % j, cs(HP[j])) for j in range(3)]
    for x in range(3):
        for m in range(3):
            if m != es[x]:
                C = cs(qmul(Q4(gs[x]), HP[m])); out.append(('g%dh%dK' % (x+1, m), C)); out.append(('(g%dh%dK)^-1' % (x+1, m), inv(C)))
    return out
def ray_weights(gs, es):
    c = coset_weights(gs, es); mu = {}
    for name, C in fifteen(gs, es):
        if name[0] == 'h': w = c['m'][int(name[1])]
        else:
            t = name.strip('()').replace(')^-1', '').replace('K', ''); x = int(t[1]) - 1; m = int(t[3]); w = c['b'][x][m]
        for r in C: mu[r] = mu.get(r, Fr(0)) + w / 4
    return mu, c
def moments(mu):
    acc = [Fr(0)] * 84
    for r, w in mu.items():
        for t, v in enumerate(moment_vector(r)): acc[t] += w * v
    return acc
E1 = ([(12, 5), (4, 3), (4, -3)], (0, 1, 2)); E2 = ([(4, 3), (4, -3), (12, 5)], (0, 1, 2))
# 1 ------------------------------------------------------------------------------------------------------------------
for name, (gs, es), expect in (('example 1', E1, True), ('example 2', E2, False)):
    mu, c = ray_weights(gs, es); assert moments(mu) == HAAR
    nonconst = [n for n, C in fifteen(gs, es) if len({mu[r] for r in C}) > 1]
    check('%s: the weight on rays is constant on each of the fifteen cosets: %s' % (name, expect), (not nonconst) == expect, 'not constant on ' + ', '.join(nonconst) if nonconst else '')
def literal(gs, es):
    """laws whose ray weight is a function constant on each of the fifteen cosets and zero elsewhere (exact solvability)"""
    F = fifteen(gs, es); parent = {}
    def find(r):
        while parent.setdefault(r, r) != r: r = parent[r]
        return r
    for n, C in F:
        for r in C[1:]: parent[find(r)] = find(C[0])
    cls = {}
    for r in list(parent): cls.setdefault(find(r), []).append(r)
    cols = [moments({r: Fr(1) for r in v}) for v in cls.values()]
    return solve_exact(cols, HAAR)[:2], len(cls)
a, na = literal(*E1); b, nb = literal(*E2)
check('example 1: a law exists also under the literal definition of section 0', a[0], '%d free constants, rank %d' % (na, a[1]))
check('example 2: under the literal definition of section 0 there is NO law, although theorem 1 item 1 applies', not b[0], '%d free constants, rank %d' % (nb, b[1]))
cnt = [0, 0]
for gs in ([(4, 3), (4, -3), (12, 5)], [(4, 3), (12, 5), (12, -5)], [(12, 5), (15, 8), (4, 3)], [(2, 1), (3, 1), (3, 2)]):
    for es in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        cnt[literal(gs, es)[0][0]] += 1
print('         literal definition on 12 further label sets satisfying the condition of theorem 1: law for %d, no law for %d' % (cnt[1], cnt[0]))
# 2 ------------------------------------------------------------------------------------------------------------------
labels = list(OLD) + [ray(Q4((12, 5))), ray(qmul(Q4((4, 3)), HP[1])), ray(qmul(Q4((4, -3)), HP[2]))]
mu, c = ray_weights(*E1); fib = {}
for x in range(11):
    for y in range(11): fib.setdefault(address(labels[x], labels[y]), []).append((x, y))
p = {xy: mu.get(r, Fr(0)) / len(v) for r, v in fib.items() for xy in v}
p2 = dict(p); p2[(0, 0)] += Fr(1, 100); p2[(1, 1)] -= Fr(1, 100)
def pm(p):
    acc = [Fr(0)] * 84
    for (x, y), w in p.items():
        if w:
            for t, v in enumerate(moment_vector(address(labels[x], labels[y]))): acc[t] += w * v
    return acc
check('uniqueness is not of p: two different symmetric p with the same address weights', p != p2 and pm(p) == HAAR == pm(p2) and all(p2[(x, y)] == p2[(y, x)] for x in range(11) for y in range(11)), 'number of pairs per ray: %s' % sorted({len(v) for v in fib.values()}))
# 3 ------------------------------------------------------------------------------------------------------------------
gs, es = [(1, 1), (4, 3), (4, -3)], (0, 1, 2)
mu, c = ray_weights(gs, es)
print('         s_a = 0: rotations 1+i, 4+3i, 4-3i, e = (0,1,2): m =', [str(v) for v in c['m']], '| b =', [{m: str(v) for m, v in d.items()} for d in c['b']])
check('s_a = 0: this symmetric coset-uniform law is nonnegative and satisfies the 84 equations, total mass 1', qs((1, 1))[1] == 0 and min(mu.values()) >= 0 and sum(mu.values()) == 1 and moments(mu) == HAAR, 'smallest ray weight %s, %d rays with positive weight' % (min(mu.values()), sum(1 for v in mu.values() if v > 0)))
check('   its labels 1+i, (1,7,1,7), (1,-7,-7,-1) have squared norms 2, 100, 100: exactly one is not a rational unit label', [n2(l) for l in ((1, 1, 0, 0), ray(qmul(Q4((4, 3)), HP[1])), ray(qmul(Q4((4, -3)), HP[2])))] == [2, 100, 100])
# 4 ------------------------------------------------------------------------------------------------------------------
def labs(gs, es): return [ray(qmul(Q4(g), HP[e])) for g, e in zip(gs, es)]
times_i = lambda g: (-g[1], g[0])
base_set = set(address_rays(list(OLD) + labs(*E1)))
sets = {}
for eps in product((0, 1), repeat=3):
    gs = [times_i(g) if t else g for g, t in zip(E1[0], eps)]
    L = labs(gs, E1[1]); A = set(address_rays(list(OLD) + L)); sets[eps] = (L, A)
conj_i = lambda A: {ray(qmul(qmul(I, r), qbar(I))) for r in A}
print('         example 1 with g_x replaced by g_x i (1 = replaced): new labels and address rays lost/gained against example 1')
for eps, (L, A) in sets.items(): print('           ', eps, L, len(A), '| lost', len(base_set - A), 'gained', len(A - base_set))
check('replacing all three g_x by g_x i conjugates the address set by i (same problem)', all(sets[tuple(1 - t for t in eps)][1] == conj_i(A) for eps, (L, A) in sets.items()))
check('replacing one or two of them changes the set of new-new addresses: four different address sets', len({frozenset(A) for eps, (L, A) in sets.items() if eps[0] == 0}) == 4 and all(sets[(0, 0, 0)][1] != A and conj_i(sets[(0, 0, 0)][1]) != A for eps, (L, A) in sets.items() if eps not in ((0, 0, 0), (1, 1, 1))))
print('RESULT:', 'as stated' if ok else 'FAILED'); sys.exit(0 if ok else 1)
