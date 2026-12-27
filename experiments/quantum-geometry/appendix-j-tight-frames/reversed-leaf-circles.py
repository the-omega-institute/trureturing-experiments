#!/usr/bin/env python3
"""Finite checks for reversed-leaf-circles.md.

Part 1: the even Clifford invariants of the three reversed-sign anchor metrics.
Part 2: at the two odd ramified primes 181 and 19 the congruence 3e = 7k has no
solution with 0 <= e <= 3, k in {1, 2}.
Part 3: the mod-16 projective certificate on the third metric, which is similar
to the sum of three squares: the norm classes of the three completing lines.
Part 4: finite checks for the rationality of the leaf and completing lines.

Standard library only, exact arithmetic. Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-tight-frames/reversed-leaf-circles.py
"""
from fractions import Fraction as F
from itertools import product

from seven_slot import Checker, det, factor, gram, hilbert, squarefree

check = Checker()
G = gram()

# ------------------------------------------------------------------ part 1
print("# 1. even Clifford algebras of the three reversed metrics")


def reversed_metric(leaf, centre):
    """Gram of the three fixed anchors: centre first, the other two in increasing
    order, with the sign of the inner product between the last two reversed."""
    rest = sorted(set(range(1, 5)) - {leaf, centre})
    order = [centre] + rest
    Q = [[G[order[a] - 1][order[b] - 1] for b in range(3)] for a in range(3)]
    Q[1][2] = -Q[1][2]
    Q[2][1] = -Q[2][1]
    return Q


expected = {(1, 2): (882035, 30057993185158785, [181]),
            (3, 4): (3867941, 175358923465343079, [19]),
            (4, 3): (344267, 1910291928376062, [2])}
for (leaf, centre), (eb, ec, ram) in expected.items():
    Q = reversed_metric(leaf, centre)
    b = 1 - Q[0][1] ** 2
    c = det(Q) / b
    e, f = squarefree(b), squarefree(c)
    check.eq("leaf %d centre %d: squarefree classes of b and c" % (leaf, centre), (e, f), (eb, ec))
    check("leaf %d centre %d: b, c > 0 (definite metric)" % (leaf, centre), b > 0 and c > 0)
    places = sorted({2} | set(factor(e * f)))
    got = [p for p in places if hilbert(-e, -f, p) == -1]
    check.eq("leaf %d centre %d: finite primes ramified in (-b,-c)" % (leaf, centre), got, ram)
    check("leaf %d centre %d: ramified at the real place" % (leaf, centre), hilbert(-e, -f, -1) == -1)
    # sanity: product formula
    check("leaf %d centre %d: even number of ramified places" % (leaf, centre), (len(got) + 1) % 2 == 0)
# the sum of three squares has C_0 = (-1,-1), ramified at 2 and infinity only
check.eq("(-1,-1) is ramified at 2 and infinity", (hilbert(-1, -1, 2), hilbert(-1, -1, -1)), (-1, -1))

# ------------------------------------------------------------------ part 2
print("# 2. no trace congruence at 181 and 19")
for p in (181, 19):
    sols = [(e, k) for e in range(4) for k in (1, 2) if (3 * e - 7 * k) % p == 0]
    check.eq("p=%d: solutions of 3e = 7k with 0<=e<=3, k in {1,2}" % p, sols, [])

# ------------------------------------------------------------------ part 3
print("# 3. mod-16 projective certificate for leaf 4, centre 3")


def readrat(s):
    return [[F(x) for x in r.split()] for r in s.strip().splitlines()]


# Coordinates in the standard metric x^2+y^2+z^2 (common norm n).
# leaf[i] = (c0, c1, c2): coordinate i of the moving anchor is
# (c0*a^2 + c1*a*b + c2*b^2) / (b^2 + k*a^2) at the parameter t = a/b.
leaf = readrat("""-145592515831019763548264/17359457748109019829 -1368640121242994960/120649817894463 60087638081441/838527261
677958371108170142648/17359457748109019829 1449467635691420720/40216605964821 16923649949693/838527261
3870324187989537879488/1335342903700693833 -309152266574153960/9280755222651 -165512810552/64502097""")
# rows: anchors 3 (centre), 1, 2
A = readrat("""3121 51043 54164
-54990191/2691 -5702768/2691 14821537/207
42080466841/838695 42801225088/838695 266653325/12903""")
n = 5548867386
k = F(101349176, 850780179)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


g = F(1, 7884)
check.eq("Gram of the anchors 3,1,2 with edge 12 reversed",
         [[dot(u, v) / n for v in A] for u in A],
         [[1, 5266 * g, 5514 * g], [5266 * g, 1, -(-492) * g], [5514 * g, 492 * g, 1]])
centre = A[0]
d = 1584 * g  # inner product of anchor 4 with the centre 3
e = [f[2] - d * c for f, c in zip(leaf, centre)]
h = [f[1] / 2 for f in leaf]
check("leaf coefficients: c0 = k*(d*centre - e)", all(f[0] == k * (d * c - v) for f, c, v in zip(leaf, centre, e)))
check("centre, e, h pairwise orthogonal", dot(centre, e) == dot(centre, h) == dot(e, h) == 0)
check("|e|^2 = n(1-d^2) and |h|^2 = k|e|^2", dot(e, e) == n * (1 - d * d) and dot(h, h) == k * dot(e, e))
# so the leaf is d*centre + ((1 - k t^2) e + 2 t h)/(1 + k t^2): a unit anchor
# with inner product d with the centre, for every t
t0 = F(3, 7)
v0 = [(c[0] * t0 * t0 + c[1] * t0 + c[2]) / (1 + k * t0 * t0) for c in leaf]
check("leaf at t=3/7 has norm n and inner product d with the centre",
      dot(v0, v0) == n and dot(v0, centre) == d * n)
check("v_2(k) = 3, k has odd denominator", k.numerator % 8 == 0 and k.numerator % 16 != 0 and k.denominator % 2)
check("v_2(n) = 1", n % 2 == 0 and n % 4 != 0)
pairs = [(0, 0), (1, 1), (0, 1), (0, 2), (1, 2)]


def red(q, m):
    q = F(q)
    if q.denominator % 2 == 0:
        raise ValueError("not 2-integral")
    return q.numerator * pow(q.denominator, -1, m) % m


def proj(x, m):
    q = F(2, sum(v * v for v in x))
    return tuple(red(q * x[i] * x[j], m) for i, j in pairs)


def diff(a, b, M):
    return tuple((i - j) % M for i, j in zip(a, b))


M = 16
T = tuple(red(F(14, 3) if i == j else 0, M) for i, j in pairs)
for v in A:
    T = diff(T, proj(v, M), M)


def leafpoint(a, b):
    return [(co[0] * a * a + co[1] * a * b + co[2] * b * b) / (b * b + k * a * a) for co in leaf]


# t = a/b over P^1(Q_2): chart b = 1 with a mod 128, chart a = 1 with b even mod 128.
pts = [leafpoint(t, 1) for t in range(128)] + [leafpoint(1, t) for t in range(0, 128, 2)]
check("all 192 leaf residues are 2-integral", all(all(F(c).denominator % 2 for c in p) for p in pts))
targets = {diff(T, proj(p, M), M) for p in pts}
check.eq("number of residue targets for the three completing projections", len(targets), 4)


def squareclass(v):
    a = 0
    while v % 2 == 0:
        v //= 2
        a ^= 1
    return ((v % 8 - 1) // 2) | (a * 4)


classes = {j: set() for j in range(8)}
for unit in range(3):
    ranges = [range(0, M, 2) if j < unit else range(M) for j in range(3) if j != unit]
    for a in product(*ranges):
        v = list(a)
        v.insert(unit, 1)
        classes[squareclass(n * sum(z * z for z in v))].add(proj(v, M))


def add(a, b):
    return tuple((i + j) % M for i, j in zip(a, b))


hits = []
for i in range(8):
    for j in range(i, 8):
        db = {add(v, w) for v in classes[i] for w in classes[j]}
        for kk in range(j, 8):
            if any(diff(t, v, M) in db for t in targets for v in classes[kk]):
                hits.append((i, j, kk))
check.eq("multisets of 2-adic classes [n*|v|^2] that can complete a table", hits, [(0, 2, 4), (0, 2, 6)])
name = {0: 1, 1: 3, 2: 5, 3: 7, 4: 2, 5: 6, 6: 10, 7: 14}
check.eq("as square classes in Q_2", [sorted(name[c] for c in h) for h in hits], [[1, 2, 5], [1, 5, 10]])

# ------------------------------------------------------------------ part 4
print("# 4. a rational table has seven rational lines")


def cross(u, v):
    return [u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3] for i in range(3)]


def mv(m, v):
    return [dot(row, v) for row in m]


def rank(rows):
    a, rk = [[F(x) for x in r] for r in rows], 0
    for c in range(len(a[0])):
        piv = next((i for i in range(rk, len(a)) if a[i][c]), None)
        if piv is None:
            continue
        a[rk], a[piv] = a[piv], a[rk]
        for i in range(rk + 1, len(a)):
            f = a[i][c] / a[rk][c]
            a[i] = [x - f * y for x, y in zip(a[i], a[rk])]
        rk += 1
    return rk


SYM = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
E3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
for left, sign in product(range(1, 5), (1, -1)):
    o = [i for i in range(1, 5) if i != left]
    Q = [[G[i - 1][k - 1] for k in o] for i in o]
    Q[1][2] *= sign
    Q[2][1] *= sign
    ip = lambda u, v: dot(u, mv(Q, v))
    name = "anchors %s sign %+d" % ("".join(map(str, o)), sign)
    dq = det(Q)
    Qi = [[c / dq for c in cross(Q[(i + 1) % 3], Q[(i + 2) % 3])] for i in range(3)]
    assert all(dot(Qi[i], Q[k]) == (i == k) for i in range(3) for k in range(3))
    D0 = [F(7, 3) * Qi[i][k] - (i == k) for i, k in SYM]
    N, Mx, Tx = [], [], []
    for i in range(3):
        j, l = (i + 1) % 3, (i + 2) % 3
        N.append(cross(Q[j], Q[l]))
        Mx.append(cross(mv(Q, N[i]), Q[i]))
        Tx.append(cross(mv(Q, N[i]), mv(Q, Mx[i])))
    P = lambda v: [F(v[i] * v[k]) / ip(v, v) for i, k in SYM]
    S = [[N[i][s] * Mx[i][t] + N[i][t] * Mx[i][s] for s, t in SYM] for i in range(3)]
    check(name + ": positive definite, and S_1, S_2, S_3 pairwise independent",
          dq > 0 and all(abs(Q[i][k]) < 1 for i, k in SYM[3:])
          and all(rank([S[i], S[k]]) == 2 for i, k in ((0, 1), (0, 2), (1, 2))))

    def fits(target, ms):
        rows = [[x - y for x, y in zip(P(N[i]), P(Mx[i]))] for i in range(3) if ms[i]]
        rest = list(target)
        for i in range(3):
            rest = [x - ms[i] * y for x, y in zip(rest, P(Mx[i]))]
        return rank(rows + [rest]) == rank(rows)
    allocations = [m for m in product(range(5), repeat=3) if sum(m) == 4]
    check(name + ": none of the 15 allocations of four non-rational lines fits",
          len(allocations) == 15 and not any(fits(D0, m) for m in allocations))
    ok = True
    for pick in product((0, 1), repeat=3):
        c = [mv(Q, (N if t else Mx)[i]) for i, t in enumerate(pick)]
        if rank(c) == 3:
            continue
        ok &= rank(c) == 2
        z = next(w for w in (cross(c[0], c[1]), cross(c[0], c[2]), cross(c[1], c[2])) if any(w))
        ok &= not fits([x - y for x, y in zip(D0, P(z))], (1, 1, 1))
    check(name + ": three non-rational lines of distinct types do not fit", ok)
    ok = True
    for i in range(3):
        n_, m_, t_, u = N[i], Mx[i], Tx[i], E3[i]
        others = [E3[k] for k in range(3) if k != i]
        cm = sum(ip(v, m_) * ip(v, t_) for v in others)
        ok &= cm != 0 and ip(u, n_) * ip(u, t_) != 0
        refl = [F(x) - 2 * F(y) * ip(n_, u) / ip(n_, n_) for x, y in zip(u, n_)]
        for z1 in (refl, cross(mv(Q, m_), mv(Q, u))):
            tau = F(7, 3) - (ip(t_, u) ** 2 + ip(t_, z1) ** 2 / ip(z1, z1)
                             + sum(ip(t_, v) ** 2 for v in others)) / ip(t_, t_)
            ok &= cm ** 2 / (ip(m_, m_) * ip(t_, t_)) != tau * (1 - tau)
    check(name + ": non-rational lines of a single type do not fit", ok)
check.finish()
