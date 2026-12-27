"""Second reading, part A2: the 96 maps g -> o g conj(o) v, their orders and conjugacy classes, and the transport identity.
Everything enumerated here from the definition; compared with sections 0 and 3 of the note."""
import sys
from collections import Counter
from q195 import *

ok = True


def check(name, cond, extra=''):
    global ok
    ok &= bool(cond)
    print('ok  ' if cond else 'FAIL', name, extra)


maps = {map_lin(o, v): (o, v) for o, v in ALLMAPS}
check('the 96 pairs (o, v) give 96 different maps of rays', len(maps) == 96)
G = sorted(maps)
Gset = set(G)
comp = lambda A, B: lin_ray(lin_mul(A, B))
check('closed under composition', all(comp(A, B) in Gset for A in G for B in G))
inv = {A: next(B for B in G if comp(A, B) == ID) for A in G}


def order(A):
    n, B = 1, A
    while B != ID:
        B = comp(B, A)
        n += 1
    return n


orders = Counter(order(A) for A in G)
check('orders: identity 1, involutions 27, order three 32, order four 36', orders == Counter({1: 1, 2: 27, 3: 32, 4: 36}), dict(orders))

# the maps agree with quaternion arithmetic on random integer points
import random
rnd = random.Random(195)
good = True
for A, (o, v) in maps.items():
    for _ in range(3):
        g = tuple(rnd.randint(-9, 9) for _ in range(4))
        if any(g):
            good &= ray(lin_apply(A, g)) == ray(mul(mul(mul(o, g), conj(o)), v))
check('signed permutation = quaternion formula on random rays', good)

# transport: (Mx) conj(My) = |o'|^2 o' (x conj y) conj(o')  as polynomial identity (x, y have 4 coordinates each).
# both sides are bilinear in (x, y): it is enough to compare on the 16 pairs of basis vectors, for each o' and v'
good = True
for o, v in ALLMAPS:
    for x in V:
        for y in V:
            Mx = mul(mul(mul(o, x), conj(o)), v)
            My = mul(mul(mul(o, y), conj(o)), v)
            left = mul(Mx, conj(My))
            right = tuple(norm(o)*t for t in mul(mul(o, mul(x, conj(y))), conj(o)))
            good &= left == right
check("(Mx) conj(My) = |o'|^2 o' (x conj y) conj(o') on all pairs of basis vectors, all 96 M (bilinear, hence everywhere)", good)
good = all({ray(lin_apply(A, u)) for u in U} == Uset and {ray(lin_apply(A, w)) for w in Wset} == Wset for A in G)
check('every M permutes the rays of U and those of W', good)


def coset(g):
    return frozenset(ray(mul(g, v)) for v in V)


cosW = {coset(w) for w in Wset}
check('W is the union of three left cosets gV', len(cosW) == 3 and all(len(c) == 4 for c in cosW))
W0, W1, W2 = coset((1, 1, 0, 0)), coset((1, 0, 1, 0)), coset((1, 0, 0, 1))
check('W_0 = {1+-i, j+-k}', W0 == {ray(x) for x in [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1)]})
check('every M maps left cosets of V in O to left cosets', all(coset(lin_apply(A, w)) == frozenset(ray(lin_apply(A, x)) for x in coset(w)) for A in G for w in Oset))

# conjugacy classes in the group of 96 maps
left = set(G)
classes = []
while left:
    A = min(left)
    cl = {comp(comp(M, A), inv[M]) for M in G}
    classes.append(cl)
    left -= cl
desc = sorted((order(min(c)), len(c)) for c in classes)
print('classes (order, size):', desc)
check('non-involutive classes: identity, one of 32 of order three, three of 12 of order four', [d for d in desc if d[0] != 2] == [(1, 1), (3, 32), (4, 12), (4, 12), (4, 12)])
check('involutive classes: sizes 3,3,3,6,12', [d for d in desc if d[0] == 2] == [(2, 3), (2, 3), (2, 3), (2, 6), (2, 12)])
reps = {'C3': ((1, 1, 1, 1), ONE), 'A1': ((1, 1, 0, 0), ONE), 'A2': ((1, 1, 0, 0), J), 'B': ((0, 1, 1, 0), I)}
cls_of = {n: next(i for i, c in enumerate(classes) if map_lin(o, v) in c) for n, (o, v) in reps.items()}
check('the four representatives lie in four different classes, of sizes 32,12,12,12', len(set(cls_of.values())) == 4 and [len(classes[cls_of[n]]) for n in ('C3', 'A1', 'A2', 'B')] == [32, 12, 12, 12])
covered = set().union(*[classes[i] for i in cls_of.values()])
check('they cover all 68 maps of order three or four', covered == {A for A in G if order(A) > 2})
form = {'C3': (0, 3, 1, 2), 'A1': (0, 1, 3, 2), 'A2': (3, 2, 0, 1), 'B': (2, 0, 3, 1)}
signs = {'C3': (1, 1, 1, 1), 'A1': (1, 1, -1, 1), 'A2': (1, -1, 1, 1), 'B': (1, -1, 1, 1)}
good = True
for n, (o, v) in reps.items():
    for _ in range(20):
        g = tuple(rnd.randint(-9, 9) for _ in range(4))
        if any(g):
            good &= ray(lin_apply(map_lin(o, v), g)) == ray(tuple(signs[n][r]*g[form[n][r]] for r in range(4)))
check('h = (a,d,b,c), (a,b,-d,c), (d,-c,a,b), (c,-a,d,b) for C3, A1, A2, B', good)

# the description in section 3 in terms of (o, v)
ordO = {}
for o in Oset:
    n, x = 1, o
    while ray(x) != ONE:
        x = mul(x, o)
        n += 1
    ordO[o] = n
check('orders in O: 1, nine 2, eight 3, six 4', Counter(ordO.values()) == Counter({1: 1, 2: 9, 3: 8, 4: 6}))
good = all(order(map_lin(o, v)) == 3 for o in Oset if ordO[o] == 3 for v in V)
good &= all(order(map_lin(o, v)) == 4 for o in Oset if ordO[o] == 4 for v in V)
check('o of order 3 / 4: all four v give maps of order 3 / 4', good)
good = True
for o in Oset:
    if ordO[o] == 2 and o in Wset:
        for v in V:
            orth = v == ONE or sum(x*y for x, y in zip(o, v)) == 0
            pure = o[0] == 0
            good &= pure and ((order(map_lin(o, v)) == 2) == orth)
check('o of type i+j: involution exactly for v = 1 or v orthogonal to o, order four for the other two v', good)
good = True
for A, (o, v) in maps.items():
    for w in V:
        M = map_lin(ONE, w)
        c = comp(comp(M, A), inv[M])
        good &= c == map_lin(o, ray(mul(mul(mul(mul(o, w), conj(o)), w), v)))
check('conjugation by right multiplication by w: (o, v) -> (o, (o w conj o) w v)', good)
good = True
for o in Oset:
    im = {ray(mul(mul(mul(o, w), conj(o)), w)) for w in V}
    if ordO[o] == 3:
        good &= len(im) == 4
    if ordO[o] == 4:
        good &= len(im) == 2
check('w -> (o w conj o) w is a bijection of V for o of order three, two-to-one for order four', good)

# where a law is expected: tables of section 0 and section 3
tab = {'C3': Wset, 'A1': W1 | W2, 'A2': W1 | W2, 'B': W0 | W1}
good = True
for n, (o, v) in reps.items():
    A = map_lin(o, v)
    good &= {w for w in Wset if ray(lin_apply(A, w)) not in coset(w)} == set(tab[n])
check('rays g in W with gamma(g) not in gV: C3 all 12; A1, A2 the eight in W_1, W_2; B the eight in W_0, W_1', good)
good = True
for A, (o, v) in maps.items():
    e = {w for w in Wset if ray(lin_apply(A, w)) not in coset(w)}
    k = order(A)
    if k == 1:
        good &= e == set()
    if k == 3:
        good &= e == Wset
    if k == 4:
        good &= o in Wset and e == Wset - {ray(mul(o, x)) for x in V} and len(e) == 8
    if k == 2:
        good &= (e == set()) if o in Vset else (e == Wset - {ray(mul(o, x)) for x in V} == {ray(mul(o, u)) for u in U})
check('table of section 0 and the one-sentence form agree for all 96 maps (order 2: none for o in V, the eight o U for o in W)', good)
print('RESULT:', 'as stated' if ok else 'FAILED')
sys.exit(0 if ok else 1)
