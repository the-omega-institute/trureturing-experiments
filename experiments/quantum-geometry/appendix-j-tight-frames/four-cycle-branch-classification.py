#!/usr/bin/env python3
"""Exact checks for four-cycle-branch-classification.md: the possible square
classes b of the anchor minors on the 24 branches, and the metric they force.

Requires python-flint 0.9.0 (resultants and factorization). Run from the
repository root:
    python experiments/quantum-geometry/appendix-j-tight-frames/four-cycle-branch-classification.py
"""
from fractions import Fraction as Q
from itertools import product
from math import lcm

from flint import fmpq_poly, fmpz

from four_cycle import cross_block, q_
from seven_slot import SCALES, Checker, gram, hilbert, vp

check = Checker()


def primes(*nums):
    out = set()
    for n in nums:
        for p, _ in fmpz(n).factor():
            assert fmpz(p).is_prime()
            out.add(int(p))
    return sorted(out)


def integral(z):
    """Integer in the square class of the nonzero rational z."""
    return z.numerator * z.denominator


def mod7(z):
    return z.numerator * pow(z.denominator, -1, 7) % 7


def candidates(a, b, c, d, r):
    """Squarefree b > 0 with b | rad Res(D1, D2) and (-b, m_i)_p = 1 for all p,
    where D_i = m_i - (x - e_i)^2."""
    m1, m2 = (1 - r * a * a) * (1 - r * c * c), (1 - r * b * b) * (1 - r * d * d)
    e1, e2 = r * a * c, r * b * d
    L = 2 * lcm(*[z.denominator for z in (m1, m2, e1, e2, m1 - e1 * e1, m2 - e2 * e2)])
    f1 = [L * L * (m1 - e1 * e1), 2 * e1 * L, Q(-1)]
    f2 = [L * L * (m2 - e2 * e2), 2 * e2 * L, Q(-1)]
    assert all(z.denominator == 1 for z in f1 + f2)
    res = int(fmpq_poly(list(map(q_, f1))).resultant(fmpq_poly(list(map(q_, f2)))).p)
    M1, M2 = integral(m1), integral(m2)
    places = primes(2 * M1 * M2 * res)
    bs = [1]
    for p in primes(res):
        bs += [p * t for t in bs]
    return [t for t in bs if all(hilbert(-t, m, p) == 1 for p in places for m in (M1, M2))]


def ramified(u, v):
    return tuple(p for p in primes(2 * u * v) if hilbert(u, v, p) == -1)


PLANE = list(product(range(7), repeat=2))
ip = lambda u, v: (u[0] * v[0] + u[1] * v[1]) % 7


def residual_test(a, b, c, d, r, t):
    """Can the anchors reduce modulo 7 to the unimodular block U?"""
    if vp(t * integral(r), 7) % 2 == 0:      # dim U = 1
        square = pow(mod7(r), 3, 7) == 1
        return square and all(mod7(r * z * z) == 1 for z in (a, b, c, d)) and mod7(a * d) == mod7(b * c)
    n = mod7(1 / r)                          # dim U = 2, U = <1, 1>
    return any(ip(h, h) == 1 and ip(k, k) == n and ip(l, l) == n
               and k[0] == mod7(a) and l[0] == mod7(b) and ip(h, k) == mod7(c) and ip(h, l) == mod7(d)
               for h in PLANE if ip(h, h) == 1 for k in PLANE for l in PLANE)


# for each (j, s): the three counts at r = 1, 772/675, 4/3, 773/507
EXPECTED = {
    (2, 1): [(2, 1, 1), (4, 2, 2), (2, 0, 0), (16, 2, 2)],
    (2, -1): [(2, 1, 0), (2, 0, 0), (8, 0, 0), (16, 0, 0)],
    (3, 1): [(4, 2, 2), (4, 0, 0), (4, 0, 0), (8, 4, 4)],
    (3, -1): [(4, 1, 0), (0, 0, 0), (0, 0, 0), (8, 2, 0)],
    (4, 1): [(4, 1, 1), (4, 0, 0), (4, 0, 0), (8, 0, 0)],
    (4, -1): [(4, 1, 0), (0, 0, 0), (8, 0, 0), (8, 0, 0)],
}
print("# 1. candidate classes and the common quaternion algebra")
survivors, standard = {}, []
for j, r, s in product((2, 3, 4), SCALES, (1, -1)):
    a, b, c, d = cross_block(j, s)
    name = "1%d r=%s s=%+d" % (j, r, s)
    bs = candidates(a, b, c, d, r)
    seven = []
    for t in bs:
        algebras = {ramified(integral(v * v - 1 / r), -t * integral(r)) for v in (a, b, c, d)}
        if len(algebras) == 1:
            ram = algebras.pop()
            if ram == (2,):
                standard.append((name, t))
            if ram == (7,):
                seven.append(t)
    left = [t for t in seven if residual_test(a, b, c, d, r, t)]
    check.eq(name + ": classes after the two conics, after the four edges (finite ramification {7}), after the test modulo 7",
             (len(bs), len(seven), len(left)), EXPECTED[j, s][SCALES.index(r)])
    if left:
        survivors[j, r, s] = sorted(left)
check.eq("classes for which the four edges give finite ramification {2}", standard, [])
R1, R2, R4 = Q(1), Q(772, 675), Q(773, 507)
check.eq("branches and classes left", survivors, {
    (2, R1, 1): [219],
    (2, R2, 1): sorted([2382353281643069, 1379382550071336951]),
    (2, R4, 1): [31775367, 8187452897],
    (3, R1, 1): [219, 80439],
    (3, R4, 1): [39, 10049, 39201, 10100791],
    (4, R1, 1): [219]})

print("# 2. the row sum bound")
G = gram()
row = R4 * (G[0][2] ** 2 + G[1][2] ** 2)
check.eq("missing 12, r=773/507: r(g_13^2 + g_23^2) exceeds 4/3", (row, row > Q(4, 3)), (row, True))
check.eq("the form <1,7,7>: finite ramification of (-7,-7)", ramified(-7, -7), (7,))
check.finish()
