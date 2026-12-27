#!/usr/bin/env python3
"""Exact checks for reversed-square-class-cover.md: the branch with missing edges
12 and 34, ratio 1 and the entry g_24 reversed has no rational table.

Requires python-flint 0.9.0. Run from the repository root:
    python experiments/quantum-geometry/appendix-j-tight-frames/reversed-square-class-cover.py
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm

from flint import Ordering, fmpq, fmpq_mpoly_ctx, fmpq_poly, fmpz, fmpz_mod_ctx, fmpz_mod_poly_ctx

from four_cycle import cross_block, q_
from seven_slot import Checker, hilbert, vp

check = Checker()
a, b, c, d = cross_block(2, -1)
N, A, B, C = a * a + b * b + c * c + d * d, a * c + b * d, a * b + c * d, a * d + b * c
BASIC = [2, 3, 7, 73]
BIG = 190778668678913704309109496821973327257
MID = 143886045299105408537844883


def primes(n):
    out = [int(p) for p, _ in fmpz(n).factor()]
    assert all(fmpz(p).is_prime() for p in out)
    return out


print("# 1. primes that can divide the square class of the residual determinant")
check("the denominators of the Gram entries have only the primes 2, 3, 7, 73",
      {p for z in (a, b, c, d) for p in primes(z.denominator)} <= set(BASIC))
ctx = fmpq_mpoly_ctx.get(("x", "y"), Ordering.lex)
x, y = ctx.gens()
ONE = x ** 0


def num(poly):
    m = poly.to_dict()
    assert set(m) <= {(0, 0)}, "not constant"
    return abs(int(m[(0, 0)].p)) if m else 0


def det(m):
    if len(m) == 1:
        return m[0][0]
    out = 0 * ONE
    for j in range(len(m)):
        t = m[0][j] * det([r[:j] + r[j + 1:] for r in m[1:]])
        out = out + t if j % 2 == 0 else out - t
    return out


def projection(a, b, c, d, n0, kind):
    """Gcd of the numerators of the eliminants of n = n0, g = 0, F = 0 and, for
    a drop of rank, of the corresponding minors. y is eliminated first."""
    A, B, C = a * c + b * d, a * b + c * d, a * d + b * c
    line = q_(A) * x + q_(B) * y - q_(Q(25, 54) - n0 / 6)
    circ = x * x + y * y + q_(N - n0)
    F = (1 - x * x) * (1 - y * y) - q_(N) + 2 * (q_(A) * x + q_(B) * y - q_(C) * x * y) + q_((a * d - b * c) ** 2)
    P = line.resultant(circ, "y")
    res = lambda g: num(P.resultant(line.resultant(g, "y"), "x"))
    out = res(F)
    e = lambda z: q_(z) * ONE
    M = [[ONE, x, e(a), e(b)], [x, ONE, e(c), e(d)], [e(a), e(c), ONE, y], [e(b), e(d), y, ONE]]
    if kind == "rank one":
        U = [[fmpq(7, 3) * M[i][k] - sum((M[i][m] * M[m][k] for m in range(4)), 0 * ONE)
              for k in range(4)] for i in range(4)]
        for J in combinations(range(4), 2):
            out = gcd(out, res(det([[U[i][k] for k in J] for i in J])))
    if kind == "dependent":
        for J in combinations(range(4), 3):
            out = gcd(out, res(det([[M[i][k] for k in J] for i in J])))
    return out


cs = {}
for n0, kind in ((Q(11, 3), "rank one"), (Q(17, 12), "double root"), (Q(19, 9), "dependent")):
    cs[kind] = gcd(projection(a, b, c, d, n0, kind), projection(a, c, b, d, n0, kind))
check.eq("common divisors for n = 11/3 and n = 19/9", (cs["rank one"], cs["dependent"]), (1, 1))
extra = sorted(set(primes(cs["double root"])) - set(BASIC))
check.eq("proved primes for n = 17/12 outside 2, 3, 7, 73", extra, [13, 491, MID, BIG])

print("# 2. square classes of the principal minors on the two axes")
minor = lambda u, v, t: 1 - t * t - u * u - v * v + 2 * u * v * t


def axis_classes(a, b, c, d):
    """As in four-cycle-branch-classification.py, for r = 1."""
    m1, m2 = (1 - a * a) * (1 - c * c), (1 - b * b) * (1 - d * d)
    e1, e2 = a * c, b * d
    L = 2 * lcm(*[z.denominator for z in (m1, m2, e1, e2, m1 - e1 * e1, m2 - e2 * e2)])
    f1 = [L * L * (m1 - e1 * e1), 2 * e1 * L, Q(-1)]
    f2 = [L * L * (m2 - e2 * e2), 2 * e2 * L, Q(-1)]
    assert all(z.denominator == 1 for z in f1 + f2)
    res = abs(int(fmpq_poly(list(map(q_, f1))).resultant(fmpq_poly(list(map(q_, f2)))).p))
    M1, M2 = m1.numerator * m1.denominator, m2.numerator * m2.denominator
    places = sorted(set(primes(2 * M1 * M2 * res)))
    out = [1]
    for p in primes(res):
        out += [p * t for t in out]
    return sorted(t for t in out if all(hilbert(-t, m, p) == 1 for p in places for m in (M1, M2)))


T0 = 257075373113783111
bx, by = axis_classes(a, b, c, d), axis_classes(a, c, b, d)
check.eq("classes on the axis of x", bx, [219, T0])
check.eq("classes on the axis of y", by, [219, T0])


def allowed(p, bx, by):
    """Necessary condition at the common zeros over F_p for n = 17/12."""
    r = lambda z: Q(z).numerator * pow(Q(z).denominator, -1, p) % p
    if r(B) == 0:
        return True
    R = fmpz_mod_poly_ctx(fmpz_mod_ctx(p))
    t, k = R([0, 1]), lambda z: R([r(z)])
    n0 = Q(17, 12)
    yy = (k(Q(25, 54) - n0 / 6) - k(A) * t) * k(Q(1) / B)
    F = (k(1) - t * t) * (k(1) - yy * yy) - k(N) + k(2) * (k(A) * t + k(B) * yy - k(C) * t * yy) + k((a * d - b * c) ** 2)
    h = F.gcd(t * t + yy * yy + k(N - n0))
    if not h:
        return True
    for fc, _ in h.factor()[1]:
        if fc.degree() != 1:
            continue
        x0 = -int(fc[0]) * pow(int(fc[1]), -1, p) % p
        y0 = int(yy(x0))
        vals = (bx * minor(r(a), r(c), x0), bx * minor(r(b), r(d), x0),
                by * minor(r(a), r(b), y0), by * minor(r(c), r(d), y0))
        if all(v % p == 0 or pow(v % p, (p - 1) // 2, p) == 1 for v in vals):
            return True
    return False


support = {(u, v): [p for p in extra if allowed(p, u, v)] for u in bx for v in by}
check.eq("extra primes allowed for (b_x, b_y) = (219, 219)", support[219, 219], [13, BIG])
check.eq("extra primes allowed for the other three pairs",
         [support[k] for k in ((219, T0), (T0, 219), (T0, T0))], [[], [], []])

print("# 3. congruences on the four charts of P^1 x P^1")
# coefficients of x^i y^j with i running fastest, i, j = 0, 1, 2
FC = [1 - N + (a * d - b * c) ** 2, 2 * A, Q(-1), 2 * B, -2 * C, Q(0), Q(-1), Q(0), Q(1)]
GC = [Q(25, 27) - N / 3, -2 * A, Q(-1, 3), -2 * B, Q(0), Q(0), Q(-1, 3), Q(0), Q(0)]
mc = lambda u, v: [1 - u * u - v * v, 2 * u * v, Q(-1)]
MIN = [mc(a, c), mc(b, d), mc(a, b), mc(c, d)]


def val(z, p):
    return vp(z.numerator, p) - vp(z.denominator, p)


def primitive(cs, p, m, squared):
    """Scale by a power of p (an even one if squared) to p-integral coefficients
    and reduce modulo m."""
    v = min(val(t, p) for t in cs if t)
    if squared:
        v -= v % 2
    out = []
    for z in cs:
        z = z / Q(p) ** v
        out.append(z.numerator * pow(z.denominator, -1, m) % m)
    return out


def may_be_square(z, p, m):
    """False only if no p-adic integer congruent to z modulo m is a square."""
    z %= m
    if not z:
        return True
    e = vp(z, p)
    if e % 2:
        return False
    u = z // p ** e
    if p == 2:
        return u % min(8, m // p ** e) == 1
    return pow(u, (p - 1) // 2, p) == 1


def local_class(t, p):
    v = vp(t, p)
    u = t // p ** v
    if p == 2:
        return 2 ** (v % 2) * (u % 8)
    nonres = next(z for z in range(2, p) if pow(z, (p - 1) // 2, p) != 1)
    return p ** (v % 2) * (1 if pow(u % p, (p - 1) // 2, p) == 1 else nonres)


dot = lambda u, v: sum(s * t for s, t in zip(u, v))


@lru_cache(maxsize=None)
def obstruction(p, height, bx, by, delta):
    """Smallest n <= height such that no point modulo p^n satisfies all the
    conditions; 0 if there is none or the list of points becomes long."""
    mod = p ** height
    ff = primitive(FC, p, mod, False)
    gg = primitive([delta * t for t in GC], p, mod, True)
    ds = [primitive([z * t for t in m], p, mod, True) for z, m in zip((bx, bx, by, by), MIN)]
    cells, prev = [(u, v, 0, 0) for u, v in product((0, 1), repeat=2)], 1
    for n in range(1, height + 1):
        m, lifted = prev * p, []
        for u, v, x0, y0 in cells:
            # in the chart u = 1 the coordinate is 1/x, divisible by p
            for i in range(1 if u and n == 1 else p):
                x1 = x0 + prev * i
                xs = (x1 * x1, x1, 1) if u else (1, x1, x1 * x1)
                if not all(may_be_square(dot(xs, h), p, m) for h in ds[:2]):
                    continue
                for j in range(1 if v and n == 1 else p):
                    y1 = y0 + prev * j
                    ys = (y1 * y1, y1, 1) if v else (1, y1, y1 * y1)
                    if not all(may_be_square(dot(ys, h), p, m) for h in ds[2:]):
                        continue
                    mon = [s * t for t in ys for s in xs]
                    if dot(ff, mon) % m == 0 and may_be_square(dot(gg, mon), p, m):
                        lifted.append((u, v, x1, y1))
            if len(lifted) > 250:
                return 0
        if not lifted:
            return n
        cells, prev = lifted, m
    return 0


counts, triples = Counter(), 0
for u, v in product(bx, by):
    ds = [1]
    for p in BASIC + support[u, v]:
        ds += [p * t for t in ds]
    for delta in ds:
        triples += 1
        for p, h in ((2, 10), (3, 8), (13, 2), (19, 2)):
            n = obstruction(p, h, *(local_class(z, p) for z in (u, v, delta)))
            if n:
                counts[p, n] += 1
                break
        else:
            counts[0, 0] += 1
check.eq("triples (b_x, b_y, delta)", triples, 112)
check.eq("exclusions (p, n): number, for the modulus p^n", sorted(counts.items()),
         [((2, 3), 8), ((2, 4), 8), ((2, 5), 22), ((2, 6), 36), ((3, 6), 32), ((13, 1), 3), ((19, 2), 3)])
check.eq("exclusions by the primes 2, 3, 13, 19",
         [sum(k for key, k in counts.items() if key[0] == p) for p in (2, 3, 13, 19)], [74, 32, 3, 3])
check.finish()
