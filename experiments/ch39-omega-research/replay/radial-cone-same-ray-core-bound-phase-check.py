#!/usr/bin/env python3
"""Exact re-computation of the finite tables behind Theorem 7 (radial-cone-four-switch-family.md, 9.2-9.4 and 9.7).

Independent of radial-cone-same-ray-core-bound-check.py.  All functions live on the full 12^3 array of terminal rays (no relation
classes), except the exhaustive test of Lemma 8, which uses one representative per orbit after the orbits have been
computed from the arrays.
Prints RESULT: as stated / RESULT: FAILED.
"""
import itertools
import sys
from fractions import Fraction as Fr

import numpy as np

FAILS = []


def check(ok, text):
    print(('[ok]   ' if ok else '[FAIL] ') + text, flush=True)
    if not ok:
        FAILS.append(text)


r = np.arange(12)
SAME = r[:, None] == r[None, :]
COSET = (r[:, None] // 4 == r[None, :] // 4) & ~SAME
OTHER = ~(SAME | COSET)
I = SAME.astype(object) * 1
J = np.ones((12, 12), dtype=object)
K = (2 * SAME + 1 * OTHER).astype(object)
ax = {'A': (12, 1, 1), 'B': (1, 12, 1), 'C': (1, 1, 12)}


def lift(m, pair):
    """12x12 matrix as an array over (r_A, r_B, r_C)"""
    if pair == 'AB':
        return np.broadcast_to(m[:, :, None], (12, 12, 12))
    if pair == 'AC':
        return np.broadcast_to(m[:, None, :], (12, 12, 12))
    return np.broadcast_to(m[None, :, :], (12, 12, 12))


PAIRS = ('AB', 'AC', 'BC')
# ---------------------------------------------------------------- the cost function, from the definition of Lambda and M
Lam = SAME.astype(object) * Fr(1) - COSET.astype(object) * Fr(1, 3)
Mu = Fr(1, 2) * (4 * COSET.astype(object) - 1 + 3 * Lam)
ortho = (lift(COSET, 'AB') & lift(COSET, 'AC') & lift(COSET, 'BC')).astype(object)
Lbar = sum(lift(Lam, p) for p in PAIRS) * Fr(1, 3)
Mbar = sum(lift(Mu, p) for p in PAIRS) * Fr(1, 3)
c = Fr(1, 24) - Fr(17, 200) * Lbar + Fr(73, 300) * Mbar - ortho
F = np.einsum('sa,sb,sc->abc', K, K, K)
vals = {}
for t in itertools.product(range(12), repeat=3):
    rel = tuple(0 if SAME[u, v] else 2 if COSET[u, v] else 1 for u, v in itertools.combinations(t, 2))
    vals.setdefault(tuple(sorted(rel)), set()).add((c[t], F[t]))
want = {(0, 0, 0): (Fr(1, 5), 16), (0, 1, 1): (Fr(1, 75), 10), (0, 2, 2): (Fr(62, 225), 8), (2, 2, 2): (Fr(-103, 150), 8), (1, 1, 2): (Fr(23, 450), 6), (1, 1, 1): (Fr(-2, 25), 6)}
check({k: next(iter(v)) for k, v in vals.items() if len(v) == 1} == want, 'table of c and F in 9.3')
check(Fr(1, 24) - Fr(17, 200) / 25 + Fr(73, 300) / 100 == Fr(407, 10000), 'under exact tables E c = 407/10000 - q')
check((np.linalg.matrix_power(K, 2) == 8 * J + 4 * I).all() and all((K ** m == K + (2 ** m - 2) * I).all() for m in range(1, 9)), 'K K = 8J + 4I and pointwise K^m = K + (2^m - 2) I')


def prod(d, base=None):
    f = np.ones((12, 12, 12), dtype=object) if base is None else base
    for p in d:
        f = f * lift(K, p)
    return f


def spectrum(cost, d):
    """coefficients of F-value^n in <cost, F^n prod K_d>"""
    w = cost * prod(d)
    return {b: w[F == b].sum() for b in (16, 10, 8, 6)}


def all_n(co):
    """list of n >= 0 with a negative value; the tail n > 60 is settled by domination by the largest base present"""
    neg = [n for n in range(61) if sum(co[b] * b ** n for b in co) < 0]
    present = [b for b in (16, 10, 8, 6) if co[b]]
    if not present:
        return neg, True
    top = present[0]
    tail = co[top] > 0 and co[top] * top ** 60 >= sum(-co[b] * b ** 60 for b in present[1:] if co[b] < 0)
    return neg, tail


SUBSETS = [d for k in range(4) for d in itertools.combinations(PAIRS, k)]
TRI = PAIRS
form = {0: (Fr(1, 5), Fr(8, 25), Fr(-41, 25), Fr(28, 25)), 1: (Fr(2, 5), Fr(32, 75), Fr(124, 75), Fr(-8, 75)), 2: (Fr(4, 5), Fr(8, 15), 0, Fr(-4, 3)), 3: (Fr(8, 5), Fr(16, 25), 0, Fr(-64, 25))}
check(all(tuple(spectrum(c, d)[b] / 12 for b in (16, 10, 8, 6)) == form[len(d)] for d in SUBSETS), 'the four exponential sums of 9.3, for all eight sets of pairs')
res = {d: all_n(spectrum(c, d)) for d in SUBSETS}
check(all(t for _, t in res.values()) and {d: n for d, (n, _) in res.items() if n} == {TRI: [0]}, 'they are >= 0 for every integer n >= 0; only exception the triangle at n = 0')
T = prod(TRI)
check((c * T).sum() == Fr(-96, 25) and all((c * lift(K, p)).sum() == Fr(712, 25) for p in PAIRS), '<c,T> = -96/25 and <c,K_ts> = 712/25 for each pair')
check(all((c * T * lift(I, p)).sum() == Fr(544, 25) for p in PAIRS), '<c, I_ts T> = 544/25 for each pair')
third = {'AB': 'AC', 'AC': 'AB', 'BC': 'AB'}
unit = {n: {(c * lift(I, p) * lift(m, third[p])).sum() / (lift(I, p) * lift(m, third[p])).sum() for p in PAIRS} for n, m in (('I', I), ('J', J), ('K', K))}
check(unit == {'I': {Fr(1, 5)}, 'J': {Fr(17, 180)}, 'K': {Fr(19, 375)}}, 'two terminals on one ray: cost per unit mass 1/5, 17/180, 19/375')
check((lift(I, 'AB') * F == lift(I, 'AB') * (8 + 4 * lift(I, 'AC') + 2 * lift(K, 'AC'))).all(), 'F restricted to r_A = r_B is 8J + 4I + 2K in (r_A, r_C)')
pw = lambda m: (c * lift(K, 'AB') ** m[0] * lift(K, 'AC') ** m[1] * lift(K, 'BC') ** m[2]).sum()
check(all(pw(m) == 12 * (Fr(1, 5) * 2 ** sum(m) + Fr(8, 75) * sum(2 ** k for k in m) - Fr(64, 25)) for m in itertools.product(range(1, 5), repeat=3))
      and pw((2, 1, 1)) == Fr(448, 25), 'cost of K_AB^m1 K_AC^m2 K_BC^m3, minimum 448/25 at (2,1,1)')

# ---------------------------------------------------------------- cluster factors, by summing over the ray of the cluster
print('cluster factors')
ok = True
for a, b in itertools.product(range(1, 8), repeat=2):
    f = np.einsum('sa,sb->ab', K ** a, K ** b)
    j, k, i = 8, 2 ** a + 2 ** b - 4, (2 ** a - 2) * (2 ** b - 2) + 4
    ok &= (f == j * J + k * K + i * I).all() and i >= 4 and 2 * k <= f[0, 0] == 2 ** (a + b) + 8
check(ok, 'hidden two-group cluster, a, b = 1..7: 8J + (2^a+2^b-4)K + [(2^a-2)(2^b-2)+4]I; the I coefficient is >= 4 and 2k <= value at equal rays')
ok = True
for a, b, g in itertools.product(range(1, 6), repeat=3):
    f = np.einsum('sa,sb,sc->abc', K ** a, K ** b, K ** g)
    al, be, ga = 2 ** a - 2, 2 ** b - 2, 2 ** g - 2
    rhs = F + al * prod(('AB', 'AC')) + be * prod(('AB', 'BC')) + ga * prod(('AC', 'BC')) + al * be * lift(I, 'AB') * lift(K, 'AC') \
        + al * ga * lift(I, 'AC') * lift(K, 'AB') + be * ga * lift(I, 'BC') * lift(K, 'AB') + al * be * ga * lift(I, 'AB') * lift(I, 'AC')
    ok &= (f == rhs).all() and 4 * max(al, be, ga) <= f[0, 0, 0] == 2 ** (a + b + g) + 8
check(ok, 'hidden three-group cluster, a, b, c = 1..5: F + (2^a-2)K_AB K_AC + ... + non-negative terms with I; four times the KK coefficient <= value at equal rays')

# ---------------------------------------------------------------- Lemma 8 for every multiset of up to four chains
print('Lemma 8 over multisets of chains')
reps, mult = {}, {}
for b in range(12):
    for d in range(12):
        key = (c[0, b, d], F[0, b, d], K[0, b], K[0, d], K[b, d], I[0, b], I[0, d], I[b, d])
        reps.setdefault(key, (0, b, d))
        mult[key] = mult.get(key, 0) + 12
REP = list(reps.values())
MUL = np.array([mult[k] for k in reps], dtype=np.int64)
C450 = np.array([int(c[t] * 450) for t in REP], dtype=np.int64)
check(all((c[t] * 450).denominator == 1 for t in REP) and MUL.sum() == 1728, '%d orbits of terminal rays' % len(REP))
val = lambda arr: np.array([int(arr[t]) for t in REP], dtype=np.int64)
Kp = {p: val(lift(K, p)) for p in PAIRS}
Ip = {p: val(lift(I, p)) for p in PAIRS}
PQ = {'AB': 0, 'AC': 1, 'BC': 2}
chains = []        # (name, vector, pairs reached by the K coefficient, its value, groups)
MAXA = 3
for p in PAIRS:
    for a in range(0, MAXA + 1):
        for b in range(1, MAXA + 1):
            chains.append(('one terminal, two groups %s a=%d b=%d' % (p, a, b), 2 ** a * Kp[p] ** b, (p,), 2 ** a, 2))
    for a in range(1, MAXA + 1):
        for b in range(1, MAXA + 1):
            f = np.einsum('sa,sb->ab', K ** a, K ** b)
            chains.append(('hidden, two groups %s %d %d' % (p, a, b), val(lift(f, p)), (p,), 2 ** a + 2 ** b - 4, 2))
two_of = {'A': ('AB', 'AC'), 'B': ('AB', 'BC'), 'C': ('AC', 'BC')}
for t, (p, q) in two_of.items():
    for a in range(0, MAXA + 1):
        for b in range(1, MAXA + 1):
            for g in range(1, MAXA + 1):
                chains.append(('terminal %s, three groups' % t, 2 ** a * Kp[p] ** b * Kp[q] ** g, (p, q), 2 ** a, 3))
hid3 = []
for a, b, g in itertools.product(range(1, MAXA + 1), repeat=3):
    f = val(np.einsum('sa,sb,sc->abc', K ** a, K ** b, K ** g))
    hid3.append((f, {'A': 2 ** a - 2, 'B': 2 ** b - 2, 'C': 2 ** g - 2}))
merged = []
for p in PAIRS:
    for m in itertools.product(range(0, 3), repeat=3):
        merged.append(Ip[p] * val(lift(K, 'AB')) ** 0 * np.array([2 ** m[0]] * len(REP)) * (Kp[third[p]] ** m[1] if m[1] else 1))
V = np.array([x[1] for x in chains] + [f for f, _ in hid3] + merged)
kindof = [x[4] for x in chains] + [3] * len(hid3) + [0] * len(merged)
n2 = [i for i, k in enumerate(kindof) if k == 2]
print('       %d chain types' % len(V))


def tcoef(idx):
    """coefficient of T in the product of the chains idx, from the K coefficients (None if not of triangle type)"""
    ks = [kindof[i] for i in idx]
    if 0 in ks:
        return None
    if ks == [2, 2, 2] and len({chains[i][2] for i in idx}) == 3:
        return chains[idx[0]][3] * chains[idx[1]][3] * chains[idx[2]][3]
    if sorted(ks) == [2, 3]:
        i2, i3 = (idx[0], idx[1]) if ks[0] == 2 else (idx[1], idx[0])
        pair = chains[i2][2][0]
        lone = {'AB': 'C', 'AC': 'B', 'BC': 'A'}[pair]
        if i3 < len(chains):
            k = chains[i3][3] if chains[i3][2] == two_of[lone] else 0
        else:
            k = hid3[i3 - len(chains)][1][lone]
        return chains[i2][3] * k
    return None


W = C450 * MUL
one = V @ W
sgl = [i for i in range(len(V))]
ok1 = all(one[i] >= 0 for i in sgl) and all(one[i] * 25 >= 712 * 450 * chains[i][3] for i in n2)
check(ok1, 'one chain: cost >= 0, and >= (712/25) k when it touches two groups')
VV = V[:, None, :] * V[None, :, :]
two = VV @ W
viol, tight, tris = 0, None, 0
for i in range(len(V)):
    for j in range(i, len(V)):
        k = tcoef((i, j))
        if k is None:
            viol += two[i, j] < 0
        else:
            tris += 1
            viol += two[i, j] * 25 < -96 * 450 * k
check(viol == 0, 'two chains: %d pairs, cost >= 0 or, for the %d triangle types, >= -(96/25) kappa' % (len(V) * (len(V) + 1) // 2, tris))
small = [i for i in range(len(V))]
viol = tris = tot = negs = 0
for i in range(len(V)):
    cost = (VV[i][:, None, :] * V[None, :, :]) @ W            # (j, l)
    for j in range(i, len(V)):
        row = cost[j, j:]
        tot += len(row)
        if (row < 0).any():
            for off in np.nonzero(row < 0)[0]:
                l = j + int(off)
                k = tcoef((i, j, l))
                negs += 1
                if k is None or row[off] * 25 < -96 * 450 * k:
                    viol += 1
                else:
                    tris += 1
check(viol == 0, 'three chains: %d multisets; the %d with negative cost are all of triangle type and >= -(96/25) kappa' % (tot, negs))
# four chains, on the types with small multiplicities
keep = [i for i in range(len(V)) if V[i].max() <= 24]
U = V[keep].astype(object).astype(np.int64)
viol = tot = 0
P2 = np.array([U[i] * U[j] for i in range(len(U)) for j in range(i, len(U))])
for i in range(0, len(P2), 400):
    q = (P2[i:i + 400] * W) @ P2.T
    viol += int((q < 0).sum())
    tot += q.size
check(viol == 0, 'four chains from %d types with factor at most 24: %d products of two pairs, cost never negative' % (len(keep), tot))

# ---------------------------------------------------------------- leaf arms
print('leaf arms')
ARM = {'I': (I, 1), 'J': (J, 12), 'K': (K, 10)}
c450 = np.array([[[int(c[a, b, d] * 450) for d in range(12)] for b in range(12)] for a in range(12)], dtype=object)
bad, least = [], None
okm = True
for pat in itertools.product('IJK', repeat=3):
    mats = [ARM[x][0] for x in pat]
    den = 450 * ARM[pat[0]][1] * ARM[pat[1]][1] * ARM[pat[2]][1]
    pull = np.einsum('ap,bq,cs,pqs->abc', mats[0], mats[1], mats[2], c450, optimize=True)
    for d in SUBSETS:
        n, t = all_n(spectrum(pull, d))
        if n or not t:
            bad.append((''.join(pat), d, tuple(n), t))
    for p in PAIRS:
        for m in (I, J, K):
            okm &= (pull * lift(I, p) * lift(m, third[p])).sum() >= 0
    okm &= pull[0, 0, 0] >= 0
    if pat.count('I') == 2:
        v = Fr(int((pull * T).sum()), den)
        least = v if least is None else min(least, v)
check(bad == [('III', TRI, (0,), True)], '27 arm types: cost of every e_{d,n} non-negative for all n, except identity arms with the bare triangle')
check(okm, '27 arm types: cost non-negative when two or three near terminals share a ray')
check(least == Fr(3488, 125) and Fr(96, 25) / least == Fr(15, 109), 'exactly one arm not the identity: <c_pi, T> >= 3488/125, threshold 15/109')

# ---------------------------------------------------------------- the auxiliary function G
print('the function G')
alleq = (lift(I, 'AB') * lift(I, 'AC'))
G = Fr(21, 10) * (Lbar - Fr(1, 25)) + Fr(6, 5) * (Mbar - Fr(1, 100)) + 40 * c - alleq - Fr(1, 50)
g = -G.sum() / 1728
check(g == Fr(2213, 18000), 'mean of G over independent terminals is -%s' % g)
rows = {d: all_n(spectrum(G, d)) for d in SUBSETS}
check(all(t for _, t in rows.values()) and {d: n for d, (n, _) in rows.items() if n} == {(): [0]}, 'G: cost of every e_{d,n} non-negative except the constant (d empty, n = 0); the bare triangle included')
check(all((G * lift(I, p) * lift(m, third[p])).sum() >= 0 for p in PAIRS for m in (I, J, K)) and (G * alleq).sum() >= 0, 'G: non-negative when terminals share a ray')
comp = [8 * (-1728 * g) + 4 * (G * lift(I, p)).sum() for p in PAIRS]
check(min(comp) > 0, 'G: 8(-1728 g) + 4 <G, I_ts> = %s > 0' % comp[0])
check(Fr(1, 144) / g == Fr(125, 2213) > Fr(3, 92), '1/(144 g) = 125/2213 > 3/92')
s = Fr(15, 218)
lam_up, mu_up = (1 + s) ** 2 / 25, ((1 + s) / (1 - s / 5)) ** 2 / 100
eps = Fr(21, 10) * (lam_up - Fr(1, 25)) + Fr(6, 5) * (mu_up - Fr(1, 100))
check(eps < Fr(1406, 100000) < Fr(1, 50), 'first two terms of G below %.7f < 0.01406 < 1/50' % float(eps))
# (1+x_t)(1+x_s) and the M bound over all x_t + x_s <= 15/109: grid check of the maximum at equality
gr = [Fr(15, 109) * Fr(i, 40) for i in range(41)]
h = lambda x: (1 + x) / (1 - x / 5)
check(all((1 + x) * (1 + y) <= (1 + s) ** 2 and h(x) * h(y) <= h(s) ** 2 for x in gr for y in gr if x + y <= Fr(15, 109)), 'the two products are largest at x_t = x_s = 15/218 (grid)')
# stability: tables only up to a relative error eta (needed for "graphs of this class cannot approach the mixture 41/1000")
eta = Fr(1, 20)
check(Fr(17, 200) / 25 + Fr(73, 300) / 100 == Fr(7, 1200) and eps + eta * (Fr(21, 10) * lam_up + Fr(6, 5) * mu_up) < Fr(1, 50) and Fr(407, 10000) + Fr(7, 1200) * eta < Fr(41, 1000),
      'with tables exact up to relative error eta <= 1/20 the same proof gives q <= 407/10000 + 7 eta/1200 (first two terms of G: %.5f < 1/50)' % float(eps + eta * (Fr(21, 10) * lam_up + Fr(6, 5) * mu_up)))
# the star inequality itself is not valid on the whole class: the terminal triangle of (2,1,0) edges has negative cost
mass = (T * 1).sum()
check((c * T).sum() / mass == Fr(-96, 25) / mass and (c * T).sum() < 0, 'the terminal triangle (a graph of the class) has E c = %s < 0, so the inequality of Proposition 6 needs the tables' % (Fr(-96, 25) / mass))
check(Fr(96, 25) / 4 / Fr(712, 25) == Fr(3, 89) and Fr(3, 89) * (Fr(92, 3) - 1) == 1, 'constants 3/89 and 3/92 of Lemma 10')
print('RESULT: ' + ('FAILED' if FAILS else 'as stated'))
sys.exit(1 if FAILS else 0)
