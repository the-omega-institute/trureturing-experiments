#!/usr/bin/env python3
"""Finite checks for odd-prime-metric-obstructions.md.

Part 1 (trace congruence): which odd primes allow 3e = 7k (mod p) with the
ranges of e and k that the note proves, and the prime support of the four
spectral ratios r.
Part 2 (unit block at 5 and 11): for each of the three four-cycles, two cycle
edges whose squared original inner products cannot both be 1 modulo p.
Part 3 (odd-valuation norm line): the residues at p = 4553453 for the branch
(j, r, s) = (2, 772/675, +) and at p = 179 for (3, 773/507, +).

Standard library only, exact arithmetic. Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-tight-frames/odd-prime-metric-obstructions.py
"""
from fractions import Fraction as F

from seven_slot import (SCALES, Checker, det, factor, gram, is_prime, legendre,
                        mod, squarefree, vp)

check = Checker()
G = gram()


def g(i, j):
    return G[i - 1][j - 1]


# ------------------------------------------------------------------ part 1
print("# 1. the congruence 3e = 7k (mod p)")
check.eq("Gram entries times 7884", [[int(x * 7884) for x in row] for row in G],
         [[7884, -492, 5266, 520], [-492, 7884, 5514, 1104],
          [5266, 5514, 7884, 1584], [520, 1104, 1584, 7884]])
support = sorted({p for r in SCALES for p in factor(squarefree(r))})
check.eq("primes of the squarefree parts of r", support, [3, 193, 773])
# For p not dividing squarefree(r): 0 <= e <= 3; else 0 <= e <= 7; k in {1, 2}.
allowed = {}
for p in range(5, 2000, 2):
    if not is_prime(p):
        continue
    emax = 7 if p in support else 3
    sols = [(e, k) for e in range(emax + 1) for k in (1, 2) if (3 * e - 7 * k) % p == 0]
    if sols:
        allowed[p] = sols
check.eq("odd primes p > 3 below 2000 with a solution", sorted(allowed), [5, 7, 11])
check.eq("solutions at 5", allowed[5], [(3, 2)])
check.eq("solutions at 11", allowed[11], [(1, 2)])
check.eq("solutions at 7", allowed[7], [(0, 1), (0, 2)])
check("|3e - 7k| is between 1 and 14 for 0 <= e <= 7, k in {1,2}, e,k not (0,0)",
      all(0 < abs(3 * e - 7 * k) <= 14 for e in range(8) for k in (1, 2)))
check("3e - 7k is prime to 193 and 773 for 0 <= e <= 7 and k in {1,2}", all(
    (3 * e - 7 * k) % p for p in (193, 773) for e in range(8) for k in (1, 2)))

# ------------------------------------------------------------------ part 2
print("# 2. unit block at p = 5 and p = 11")
# missing edges 1j and kl; the four cycle edges are 1k, 1l, jk, jl
table = {2: {5: ((1, 3), (1, 4)), 11: ((1, 3), (2, 4))},
         3: {5: ((1, 2), (1, 4)), 11: ((1, 2), (3, 4))},
         4: {5: ((1, 2), (1, 3)), 11: ((1, 2), (2, 4))}}
expected = {(2, 5): (1, 0), (2, 11): (1, 3), (3, 5): (4, 0), (3, 11): (1, 0),
            (4, 5): (4, 1), (4, 11): (1, 3)}
for j, rows in table.items():
    k, l = [t for t in (2, 3, 4) if t != j]
    cycle = {frozenset(e) for e in ((1, k), (1, l), (j, k), (j, l))}
    for p, (e1, e2) in rows.items():
        check("j=%d p=%d: edges %s and %s lie on the cycle" % (j, p, e1, e2),
              frozenset(e1) in cycle and frozenset(e2) in cycle)
        res = (mod(g(*e1) ** 2, p), mod(g(*e2) ** 2, p))
        check.eq("j=%d p=%d: squared inner products mod p" % (j, p), res, expected[j, p])
        # both normalized readings r*g^2 equal 1 mod p would force equal valuations
        # and ratio 1; one zero and one unit, or two distinct units, rule it out
        bad = (res[0] == 0) != (res[1] == 0) or (res[0] and res[1] and res[0] != res[1])
        check("j=%d p=%d: the two readings cannot both reduce to 1" % (j, p), bad)
for r in SCALES:
    for p in (5, 11):
        check("v_%d(1/r) is even for r=%s, so anchor norms have even valuation" % (p, r),
              vp(1 / r, p) % 2 == 0)


# ------------------------------------------------------------------ part 3
print("# 3. odd-valuation norm line at 4553453 and 179")


def branch(j, r, s):
    k, l = [t for t in (2, 3, 4) if t != j]
    a, b, c, d = g(1, k), g(1, l), g(j, k), s * g(j, l)
    return a, b, c, d


def residues(j, r, s, p):
    a, b, c, d = branch(j, r, s)
    D1 = lambda x: 1 - x * x - r * (a * a + c * c) + 2 * r * a * c * x
    D2 = lambda x: 1 - x * x - r * (b * b + d * d) + 2 * r * b * d * x
    E1 = lambda y: 1 - y * y - r * (a * a + b * b) + 2 * r * a * b * y
    E2 = lambda y: 1 - y * y - r * (c * c + d * d) + 2 * r * c * d * y
    # D1 - D2 and E1 - E2 are linear
    cx = 2 * r * (a * c - b * d)
    c0 = -r * (a * a + c * c) + r * (b * b + d * d)
    X = mod(-c0, p) * pow(mod(cx, p), -1, p) % p
    cy = 2 * r * (a * b - c * d)
    c1 = -r * (a * a + b * b) + r * (c * c + d * d)
    Y = mod(-c1, p) * pow(mod(cy, p), -1, p) % p
    vals = [mod(f(t), p) for f, t in ((D1, X), (D2, X), (E1, Y), (E2, Y))]
    # 3x3 principal minors of the scaled anchor Gram equal D1/r, D2/r, E1/r^2, E2/r^2
    x, y = F(1, 3), F(2, 5)  # any test point: the identity is polynomial
    M = [[1, x, a, b], [x, 1, c, d], [a, c, 1 / r, y / r], [b, d, y / r, 1 / r]]
    sub = lambda idx: det([[M[u][v] for v in idx] for u in idx])
    ident = (sub([0, 1, 2]) == D1(x) / r and sub([0, 1, 3]) == D2(x) / r
             and sub([0, 2, 3]) == E1(y) / r ** 2 and sub([1, 2, 3]) == E2(y) / r ** 2)
    # matrices modulo p
    Mp = [[mod(t, p) for t in row] for row in
          [[1, 0, a, b], [0, 1, c, d], [a, c, 1 / r, 0], [b, d, 0, 1 / r]]]
    Mp[0][1] = Mp[1][0] = X
    yr = Y * mod(1 / r, p) % p
    Mp[2][3] = Mp[3][2] = yr
    w = [1, 1, mod(r, p), mod(r, p)]
    T = mod(F(7, 3), p)
    MWM = [[sum(Mp[u][t] * w[t] * Mp[t][v] for t in range(4)) % p for v in range(4)] for u in range(4)]
    R = [[(T * Mp[u][v] - MWM[u][v]) % p for v in range(4)] for u in range(4)]
    pair = (Mp[0][0] * Mp[1][1] - Mp[0][1] ** 2) % p
    L = (R[0][0] * R[1][1] - R[0][1] ** 2) % p
    # det T = det(7/3 I - W M) / (7/3), computed mod p
    A = [[((T if u == v else 0) - w[u] * Mp[u][v]) % p for v in range(4)] for u in range(4)]
    detA = det_mod(A, p)
    gdet = detA * pow(T, -1, p) % p
    return X, Y, vals, ident, pair, gdet, L, rank_mod(Mp, p), rank_mod(R, p)


def det_mod(m, p):
    a = [row[:] for row in m]
    n, d = len(a), 1
    for c in range(n):
        piv = next((r for r in range(c, n) if a[r][c] % p), None)
        if piv is None:
            return 0
        if piv != c:
            a[c], a[piv] = a[piv], a[c]
            d = -d
        d = d * a[c][c] % p
        inv = pow(a[c][c], -1, p)
        for r in range(c + 1, n):
            f = a[r][c] * inv % p
            for k in range(c, n):
                a[r][k] = (a[r][k] - f * a[c][k]) % p
    return d % p


def rank_mod(m, p):
    a = [[t % p for t in row] for row in m]
    rk, rows, cols = 0, len(a), len(a[0])
    for c in range(cols):
        piv = next((r for r in range(rk, rows) if a[r][c]), None)
        if piv is None:
            continue
        a[rk], a[piv] = a[piv], a[rk]
        inv = pow(a[rk][c], -1, p)
        for r in range(rows):
            if r != rk and a[r][c]:
                f = a[r][c] * inv % p
                a[r] = [(x - f * y) % p for x, y in zip(a[r], a[rk])]
        rk += 1
    return rk


cases = [
    (2, F(772, 675), 1, 4553453, (4513475, 2177825, 21520, 1118505, 939797),
     [2382353281643069, 1379382550071336951]),
    (3, F(773, 507), 1, 179, (104, 47, 104, 106, 45), [39201, 10100791]),
]
for j, r, s, p, exp, bs in cases:
    tag = "j=%d r=%s p=%d" % (j, r, p)
    check(tag + ": p is prime", is_prime(p))
    check(tag + ": p does not divide r", vp(r, p) == 0)
    for b in bs:
        check.eq(tag + ": valuation of b=%d" % b, vp(b, p), 1)
    X, Y, vals, ident, pair, gdet, L, rkM, rkR = residues(j, r, s, p)
    check(tag + ": the four 3x3 minors are D1/r, D2/r, E1/r^2, E2/r^2", ident)
    check.eq(tag + ": common residue (x, y)", (X, Y), exp[:2])
    check.eq(tag + ": D1, D2, E1, E2 vanish there", vals, [0, 0, 0, 0])
    check.eq(tag + ": first-pair anchor minor 1 - x^2", pair, exp[2])
    check.eq(tag + ": det T", gdet, exp[3])
    check.eq(tag + ": first-pair minor L of 7M/3 - MWM", L, exp[4])
    check(tag + ": pair minor, det T and L are units", pair and gdet and L)
    check.eq(tag + ": Legendre symbol (-L/p)", legendre(-L, p), -1)
    check.eq(tag + ": ranks of M and of 7M/3 - MWM mod p", (rkM, rkR), (2, 2))
    check(tag + ": 3/7 differs from 1 mod p", (3 - 7) % p != 0)
# On j=3 the earlier classification lists the classes 39, 10049, 39201, 10100791;
# only the last two have odd valuation at 179, so 39 and 10049 remain.
check.eq("j=3 r=773/507: classes among 39, 10049, 39201, 10100791 with even valuation at 179",
         [b for b in (39, 10049, 39201, 10100791) if vp(b, 179) % 2 == 0], [39, 10049])
check.finish()
