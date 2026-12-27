"""Second reader, p4: the three basic facts of the reviewed note.

Fact 1  symmetrisation and the 50 even monomials; Fact 2  padding with zeros; Fact 3  the decoupling identity.
Fact 3 is purely algebraic: for ANY weights p on L x L (not only laws) and A in A_g, B in A_h the functional
l(F) = sum p(x,y) F(x ybar)/|x ybar|^6 satisfies  l(AB) = sum_t x_t A(t)B(t) + lambda A(P)B(P).
It is tested with random asymmetric weights at ordinary and at special positions of g, h.
"""
from itertools import product, combinations
from fractions import Fraction
import random
from lawlib import *

R = Report('p4  basic facts')
rnd = random.Random(4203)

R.head('Fact 1')
even = [m for m in SEXTIC if m[0] % 2 == 0]
R.ok('conjugation multiplies x^m by (-1)^(m1+m2+m3), so the even monomials are those with m0 even: 50 of 84',
     len(even) == 50 and all(value(m, bar((2, 3, 5, 7))) == (1 if m[0] % 2 == 0 else -1) * value(m, (2, 3, 5, 7)) for m in SEXTIC))
R.ok('Haar means of the 34 odd monomials are zero', all(haar(m) == 0 for m in SEXTIC if m[0] % 2))
idx_even = [i for i, m in enumerate(SEXTIC) if m[0] % 2 == 0]
def solvable(rays, idx):
    cols = [column(a) for a in rays]
    M = [[c[i] for c in cols] for i in idx]
    return rank_int([r + [HAAR192[i]] for r, i in zip(M, idx)]) == rank_int(M)
def closed(S):
    return {ray(bar(a)) for a in S} == set(S)
R.ok('address sets of label sets are closed under q -> qbar',
     all(closed(address_set([tuple(rnd.randint(-5, 5) or 1 for _ in range(4)) for _ in range(4)])) for _ in range(50)))
# 84 equations solvable iff the 50 even ones are, on conjugation-closed sets: label sets with and without a law, and sets between
tests = []
O_rays = sorted(map(ray, O24))
for g, h in combinations(N2, 2):
    tests.append(address_set(U + (g, h)))
for _ in range(60):
    g, h = [tuple(rnd.randint(-3, 3) for _ in range(4)) for _ in range(2)]
    if any(g) and any(h):
        tests.append(address_set(U + (g, h)))
for _ in range(60):
    extra = [ray(tuple(rnd.randint(-3, 3) or 1 for _ in range(4))) for _ in range(rnd.randint(1, 30))]
    base = set(rnd.sample(O_rays, rnd.randint(14, 24))) | set(extra)
    tests.append(sorted(base | {ray(bar(a)) for a in base}))
res = [(solvable(S, range(84)), solvable(S, idx_even)) for S in tests]
R.ok('on %d conjugation-closed address sets: all 84 equations solvable <=> the 50 even ones solvable' % len(tests),
     all(a == b for a, b in res), 'solvable: %d, not solvable: %d' % (sum(a for a, b in res), sum(not a for a, b in res)))
half = []
for a in O_rays:
    if ray(bar(a)) not in half:
        half.append(a)
R.ok('closure under conjugation is needed: one ray from each pair {q,qbar} of O solves the 50 but not the 84 equations',
     solvable(half, idx_even) and not solvable(half, range(84)), len(half))
# an asymmetric law and its symmetrisation
def equations(labels, p):
    """list of the 84 left hand sides for a weight p on ordered pairs, as fractions"""
    out = []
    for m in SEXTIC:
        s = Fraction(0)
        for (i, j), v in p.items():
            q = mul(labels[i], bar(labels[j]))
            s += v * Fraction(value(m, q), nrm(q) ** 3)
        out.append(s)
    return out
lab = U + ((1, 1, 0, 0), (1, 0, 1, 0))
kind, w = decide(lab)
where = {}
for i in range(10):
    for j in range(10):
        where.setdefault(ray(mul(lab[i], bar(lab[j]))), []).append((i, j))
p = {}
for a, v in w.items():
    L = where[a]
    r = [Fraction(rnd.randint(-5, 5)) for _ in L[1:]]
    for ij, x in zip(L[1:], r):
        p[ij] = x
    p[L[0]] = v - sum(r)
tgt = [haar(m) for m in SEXTIC]
asym = any(p.get((i, j), 0) != p.get((j, i), 0) for i in range(10) for j in range(10))
R.ok('"any address weight comes from some p": a random p with the prescribed address sums satisfies all 84 equations; p is not symmetric', equations(lab, p) == tgt and asym)
tr = {(j, i): v for (i, j), v in p.items()}
sy = {(i, j): (p.get((i, j), Fraction(0)) + p.get((j, i), Fraction(0))) / 2 for i in range(10) for j in range(10)}
R.ok('its transpose and its symmetrisation satisfy all 84 equations', equations(lab, tr) == tgt and equations(lab, sy) == tgt)

R.head('Fact 2')
# direction of the implication, on examples: smaller address set with a law => larger one with a law
g, h = (1, 1, 0, 0), (1, 0, 1, 0)
big = U + (g, h, (3, 1, 4, 1))
R.ok('a law on U+{g,h} stays a law after adding a label (weight zero on the new pairs)', decide(U + (g, h))[0] == 'law' and decide(big)[0] == 'law')
R.ok('no law on U+{g,ig} is inherited by the smaller set U+{g}, not by larger sets: U+{g,ig} has none, U+{g,ig,h} has one for g=1+i, h=1+j',
     decide(U + (g, mul(V[1], g)))[0] == 'none' and decide(U + (g,))[0] == 'none' and decide(U + (g, mul(V[1], g), h))[0] == 'law')

R.head('Fact 3')
C = CUBIC_ODD
ev = lambda q: [value(m, q) for m in C]
at = lambda A, q: sum(a * v for a, v in zip(A, ev(q)))
A_space = lambda x: null_int([ev(mul(x, bar(c))) for c in U], 13)
classes = []
for t in map(ray, T):
    k = frozenset({t, ray(bar(t))})
    if k not in classes:
        classes.append(k)
sizes = sorted(len(k) for k in classes)
R.ok('T has 8 classes under q ~ qbar: {1}, {i}, {j}, {k} and four pairs in U; 7 without {1}', len(classes) == 8 and sizes == [1, 1, 1, 1, 2, 2, 2, 2])
R.note('these are orbits of quaternion conjugation; the group T = A4 itself has 4 conjugacy classes, 3 without the identity')
R.ok('evaluations at the seven classes are independent on the odd cubics', rank_int([ev(next(iter(k))) for k in classes if (1, 0, 0, 0) not in k]) == 7)
R.ok('evaluation at 1 vanishes on the odd cubics', all(v == 0 for v in ev((1, 0, 0, 0))))
def identity_holds(g, h):
    lab = U + (g, h)
    Ag, Ah = A_space(g), A_space(h)
    if len(Ag) < 5 or len(Ah) < 5:
        return False
    p = {(i, j): Fraction(rnd.randint(-9, 9), rnd.randint(1, 5)) for i in range(10) for j in range(10)}
    P = mul(g, bar(h))
    # coefficients x_t from the pairs in U x U only, lambda from (g,h) and (h,g)
    x = {k: Fraction(0) for k in classes}
    for i in range(8):
        for j in range(8):
            q = mul(U[i], bar(U[j]))
            t = ray(q)
            k = next(k for k in classes if t in k)
            x[k] += p[i, j] * Fraction(nrm(t) ** 3, nrm(q) ** 3)      # F(q)/|q|^6 = (|t|^6/|q|^6)(F(q)/|t|^6), F(q)/|q|^6 = F(t)/|t|^6
    lam = (p[8, 9] + p[9, 8]) / nrm(P) ** 3
    for A in Ag:
        for B in Ah:
            # vanishing address by address
            for c in U:
                for q in (mul(g, bar(c)), mul(c, bar(g)), mul(h, bar(c)), mul(c, bar(h))):
                    if at(A, q) * at(B, q) != 0:
                        return False
            for q in (mul(g, bar(g)), mul(h, bar(h))):
                if at(A, q) != 0 or at(B, q) != 0:
                    return False
            if at(A, P) * at(B, P) != at(A, bar(P)) * at(B, bar(P)):
                return False
            lhs = sum(p[i, j] * Fraction(at(A, q) * at(B, q), nrm(q) ** 3)
                      for i in range(10) for j in range(10) for q in [mul(lab[i], bar(lab[j]))])
            rhs = lam * at(A, P) * at(B, P)
            for k in classes:
                t = next(iter(k))
                if t == (1, 0, 0, 0):
                    continue
                s = sum(p[i, j] for i in range(8) for j in range(8) if ray(mul(U[i], bar(U[j]))) in k)
                rhs += s * Fraction(at(A, t) * at(B, t), nrm(t) ** 3)
            if lhs != rhs:
                return False
    return True
cases = {'ordinary integer g, h': [((3, 1, 4, -1), (2, 7, 1, -8)), ((1, 2, 0, 5), (-3, 1, 1, 4))],
         'g in U': [((1, 1, -1, 1), (2, 7, 1, -8))], 'h in U': [((2, 7, 1, -8), (1, -1, -1, 1))], 'both in U': [((1, 1, 1, 1), (1, -1, -1, 1))],
         'g in V': [((0, 0, 1, 0), (2, 7, 1, -8)), ((1, 0, 0, 0), (3, 1, 4, -1))], 'both in V': [((1, 0, 0, 0), (0, 0, 1, 0))],
         'g in U, h in V': [((1, 1, -1, 1), (0, 1, 0, 0))],
         'same ray': [((3, 1, 4, -1), (-6, -2, -8, 2)), ((3, 1, 4, -1), (3, 1, 4, -1))],
         'g hbar in V': [((3, 1, 4, -1), mul((0, 1, 0, 0), (3, 1, 4, -1)))],
         'g hbar in U': [(mul((1, 1, -1, 1), (3, 1, 4, -1)), (3, 1, 4, -1))],
         'norm 2': [((1, 1, 0, 0), (1, 0, 1, 0)), ((1, 1, 0, 0), (0, 0, 1, 1))],
         'on the sixteen lines': [((1, 4, 4, 4), (4, 1, 1, -1))]}
for name, L in cases.items():
    R.ok('decoupling identity with random weights: ' + name, all(identity_holds(g, h) for g, h in L),
         'dim A_g, A_h: ' + str([(len(A_space(g)), len(A_space(h))) for g, h in L]))
# on genuine laws the left side is the Haar pairing
okl = True
for g, h in combinations(N2, 2):
    if {ray(mul(g, v)) for v in V} == {ray(mul(h, v)) for v in V}:
        continue
    kind, w = decide(U + (g, h))
    for A in A_space(g):
        for B in A_space(h):
            I = sum(A[i] * B[j] * haar(tuple(x + y for x, y in zip(C[i], C[j]))) for i in range(13) for j in range(13) if A[i] and B[j])
            s = sum(v * Fraction(at(A, a) * at(B, a), nrm(a) ** 3) for a, v in w.items() if a in set(map(ray, T)))
            okl &= I == s
R.ok('on the 48 pairs with a law: int AB = sum over T of the law weights (g hbar lies in T there)', okl)
R.done()
