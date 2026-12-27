"""Exact checks for erased-gate-labels.md (rational arithmetic, standard library only).

Run:
    python3 experiments/quantum-geometry/ch38-s18-notes/erased-gate-labels.py
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import lcm

from notes_common import (Q8, SIGNS, T24, UNITS, check, conj, dot, finish, mm, neg, qmul, rotation, transpose)

T = sorted({rotation(q) for q in T24})
V = sorted({rotation(q) for q in Q8})
U = [rotation(UNITS[s]) for s in SIGNS]
check("orders 12 and 4, and U covers T minus V once", len(T) == 12 and len(V) == 4 and
      sorted(U) == sorted(set(T) - set(V)))


def tv(p, q):
    return sum(abs(p.get(k, 0) - q.get(k, 0)) for k in set(p) | set(q))/2


def convolve(left, law, right):
    out = defaultdict(F)
    for l, x in left.items():
        for s, y in law.items():
            m = mm(l, s)
            for r, z in right.items():
                out[mm(m, transpose(r))] += x*y*z
    return {k: x for k, x in out.items() if x}


def side(x):
    """mu_x = t + x (v - t)."""
    return {m: (1 - x)/12 + (x/4 if m in V else 0) for m in T}


g = {m: F(1, 8) for m in U}
power = dict(g)
for d in range(1, 6):
    check("one-sided law after %d steps" % d, power == {k: x for k, x in side(F(-1, 2)**d).items() if x})
    nxt = defaultdict(F)
    for a, x in power.items():
        for b in U:
            nxt[mm(a, b)] += x/8
    power = dict(nxt)


def double_coset(q):
    return frozenset(mm(mm(a, q), b) for a in V for b in V)


def orbit(q):
    return {mm(mm(a, q), b) for a in T for b in T}


Q1, Q2 = rotation((1, 2, 4, 10)), rotation((-37, 4, 6, 10))
check("unit quaternions (1,2,4,10)/11 and (-37,4,6,10)/39", 1+4+16+100 == 121 and 37**2+16+36+100 == 39**2)
O1, O2 = orbit(Q1), orbit(Q2)
check("two disjoint double orbits of 144 points", len(O1) == len(O2) == 144 and not O1 & O2)


def uniform(s):
    return {k: F(1, len(s)) for k in s}


for d in (1, 2, 3):
    x = F(-2)**d
    want = (F(4*2**d - (-1)**d)/3)**2
    err = uniform(double_coset(Q1))
    err.update({k: -y for k, y in uniform(double_coset(Q2)).items()})
    out = convolve(side(x), err, side(x))
    check("Proposition 1, d = %d: factor %s" % (d, want), sum(map(abs, out.values()))/2 == want)

# Proposition 2 on the 9 x 9 kernel.


def kernel(x):
    m = [[F(1, 3) + x*(F(int(i == j)) - F(1, 3)) for j in range(3)] for i in range(3)]
    return {(j, l): {(i, k): m[i][j]*m[k][l] for i in range(3) for k in range(3)} for j in range(3) for l in range(3)}


for d in range(1, 8):
    fw, bw = kernel(F(-1, 2)**d), kernel(F(-2)**d)
    top = [max(tv(k[a], k[b]) for a in k for b in k) for k in (fw, bw)]
    check("Proposition 2, d = %d: factors %s and %s" % (d, top[0], top[1]),
          top == [(4*F(1, 2**d) - F((-1)**d, 4**d))/3, F(2**d*(4*2**d - (-1)**d), 3)])
check("factors 3/4 and 6 at depth 1", F(4*2 + 1, 3)*2 == 6 and (2 + F(1, 4))/3 == F(3, 4))

# Proposition 3: every pair of double cosets inside orbits with stabilisers of order 1, 2, 3, 12.
WIT = ((1, 2, 4, 8), (2, 1, 0, 0), (2, 1, 1, 1), (1, 0, 0, 0))
LAWS = ({1: F(1)}, {2: F(1)}, {3: F(1)}, {1: F(1, 3), 2: F(2, 3)}, {1: F(1, 2), 4: F(1, 2)})
for q in WIT:
    Q = rotation(q)
    orb = orbit(Q)
    cosets = sorted({double_coset(x) for x in orb}, key=sorted)
    reps = [min(c) for c in cosets]
    stab = sum(mm(l, Q) == mm(Q, r) for l in T for r in T)
    for law in LAWS:
        outs = []
        for r in reps:
            tot = defaultdict(F)
            for d, w in law.items():
                s = side(F(-1, 2)**d)
                for k, x in convolve(s, {r: F(1)}, s).items():
                    tot[k] += w*x
            outs.append(dict(tot))
        dist = [tv(outs[i], outs[j]) for i in range(len(outs)) for j in range(i)]
        b = sum(w*F(1, 4**d) for d, w in law.items())
        if len(reps) == 3:
            ok = set(dist) == {b}
        else:
            ok = min(dist) >= b and len(reps) == 9
        if len(reps) == 9 and len(law) == 1:
            ok = ok and min(dist) == F(1, 2**list(law)[0])
        check("q = %s, |orbit| = %d, stabiliser %d, %d cells, depths %s: least distance %s" %
              (q, len(orb), stab, len(reps), {d: str(w) for d, w in law.items()}, min(dist)), ok)

# Hidden common depth on the nine cells.
k1, k2 = kernel(F(-1, 2)), kernel(F(1, 4))
mix = {c: {r: k1[c][r]/3 + 2*k2[c][r]/3 for r in k1[c]} for c in k1}
rows = [{r: sum(mix[(i, j)][r] for j in range(3))/3 for r in mix[(0, 0)]} for i in range(3)]
check("uniform rows give the same output", rows[0] == rows[1] == rows[2])
check("nine one-cell inputs give nine outputs", len({tuple(sorted(x.items())) for x in mix.values()}) == 9)
z = {(0, 0): 1, (0, 1): -1, (1, 0): -1, (1, 1): 1}
image = {r: sum(w*mix[c][r] for c, w in z.items()) for r in mix[(0, 0)]}
check("zero-marginal part is multiplied by 1/8", all(image[r] == F(z.get(r, 0), 8) for r in image))
one = [[(F(-1, 2)*(int(i == j) - F(1, 3)) + F(1, 3))/3 + 2*(F(1, 4)*(int(i == j) - F(1, 3)) + F(1, 3))/3
        for j in range(3)] for i in range(3)]
check("independent depths: every input gives the uniform table", all(x == F(1, 3) for r in one for x in r))

# Section 3.
octa = []
for p in permutations(range(3)):
    for s in SIGNS:
        m = tuple(tuple(F(s[i] if p[i] == j else 0) for j in range(3)) for i in range(3))
        det = (m[0][0]*(m[1][1]*m[2][2] - m[1][2]*m[2][1]) - m[0][1]*(m[1][0]*m[2][2] - m[1][2]*m[2][0])
               + m[0][2]*(m[1][0]*m[2][1] - m[1][1]*m[2][0]))
        if det == 1:
            octa.append(m)
check("24 signed permutations of determinant 1 normalise V",
      len(octa) == 24 and all({mm(mm(o, x), transpose(o)) for x in V} == set(V) for o in octa))
p, ux = rotation((3, 0, 0, 4)), rotation((0, 1, 0, 0))
c = mm(mm(p, transpose(ux)), transpose(p))
check("half turn about (-7,24,0)/25, outside V", c == rotation((0, -7, 24, 0)) and c not in V)


def den(m):
    return lcm(*(x.denominator for r in m for x in r))


sample = [rotation(q) for q in product(range(-3, 4), repeat=4) if any(q)]
sample = sorted(set(sample))


def mod2(m):
    return tuple(tuple(x.numerator % 2 for x in r) for r in m)


check("denominator odd, reduction a permutation matrix (%d rotations)" % len(sample),
      all(den(m) % 2 and all(sum(r) == 1 for r in mod2(m)) and all(sum(r) == 1 for r in zip(*mod2(m))) for m in sample))
some = sample[::37]
check("Frobenius bound sqrt(2)/D", all(sum((x - y)**2 for r, s in zip(a, b) for x, y in zip(r, s)) >=
                                       F(2, max(den(a), den(b))**2) for a in some for b in some if a != b))

# Section 4.
A = [UNITS[s] for s in SIGNS]
ratios = {qmul(a, conj(b)) for a in A for b in A}
check("23 ratios: all Hurwitz units except -1", ratios == set(T24) - {neg((F(1), F(0), F(0), F(0)))})
cnt = Counter(qmul(a, b) for a in A for b in A)
check("product counts 8, 0, 4, 3, 1", all(cnt[q] == {F(1): 8, F(-1): 0, F(0): 4, F(1, 2): 3, F(-1, 2): 1}[q[0]] for q in T24))
odd = {q: F(int(q in A) - int(neg(q) in A), 16) for q in T24}
sq = defaultdict(F)
for a, x in odd.items():
    for b, y in odd.items():
        sq[qmul(a, b)] += x*y
unit = (F(1), F(0), F(0), F(0))
em = {q: F(int(q == unit) - int(q == neg(unit)), 2) for q in T24}
check("odd part squares to 1/4 of itself plus 1/8", all(sq[q] == odd[q]/4 + em[q]/8 for q in T24))
actions = {min((a, b), (neg(a), neg(b))) for a in T24 for b in T24}
check("288 actions", len(actions) == 288)


def cheb(n, x):
    a, b = F(1), 2*x
    for _ in range(n):
        a, b = b, 2*x*b - a
    return a


dims = [sum(cheb(n, q[0]) for q in T24)/24 for n in (2, 4, 6, 8, 12)]
check("invariants of 2T in degrees 2, 4, 6, 8, 12: 0, 0, 1, 1, 2", dims == [0, 0, 1, 1, 2])
check("U_8 at 1, 0, 1/2, -1/2", [cheb(8, x) for x in (F(1), F(0), F(1, 2), F(-1, 2))] == [9, 1, 0, 0])
check("trivial on Q8, sum over the rest 0: each cubic character has multiplicity 1",
      sum(cheb(8, q[0]) for q in Q8) == 24 and all(cheb(8, q[0]) == 0 for q in T24 if abs(q[0]) == F(1, 2)))
finish()
