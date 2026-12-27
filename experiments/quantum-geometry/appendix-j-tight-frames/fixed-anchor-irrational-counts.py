#!/usr/bin/env python3
"""Exact checks for fixed-anchor-irrational-counts.md: the four original anchors,
the cone of completing lines and the ten diagonal-free resultants.

Requires python-flint 0.9.0. Run from the repository root:
    python experiments/quantum-geometry/appendix-j-tight-frames/fixed-anchor-irrational-counts.py
"""
from fractions import Fraction
from math import gcd

from flint import fmpq, fmpq_mpoly_ctx, fmpq_poly, fmpz

from seven_slot import NORM, QDIAG, V, Checker

check = Checker()
R3 = range(3)
X = fmpq_poly([0, 1])
ONE, ZERO = fmpq_poly([1]), fmpq_poly([0])


def q_(z):
    z = Fraction(z)
    return fmpq(z.numerator, z.denominator)


def mat(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]


def tr(a):
    return [list(r) for r in zip(*a)]


def form(m, u, w):
    return sum(m[i][j] * u[i] * w[j] for i in R3 for j in R3)


def adj3(m):
    c = lambda i, j: (m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3]
                      - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3])
    return [[c(j, i) for j in R3] for i in R3]


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def sturm(f):
    """Number of distinct real roots of f."""
    f = f / f.gcd(f.derivative())
    seq = [f, f.derivative()]
    while seq[-1].degree() > 0:
        seq.append(-(seq[-2] % seq[-1]))

    def changes(sign):
        s = [g[g.degree()] * (sign ** g.degree()) for g in seq]
        s = [z > 0 for z in s if z != 0]
        return sum(a != b for a, b in zip(s, s[1:]))
    return changes(-1) - changes(1)


def residue(n, d, h):
    """n/d in Q[x]/(h), as a polynomial of degree < deg h."""
    g, s, _ = (d % h).xgcd(h)
    assert g.degree() == 0
    return (n * s / g[0]) % h


def rational_mod(n, d, h):
    return residue(n, d, h).degree() <= 0


def primitive(f):
    den = fmpz(1)
    for c in f.coeffs():
        den = den * c.q // den.gcd(c.q)
    z = [int(c * den) for c in f.coeffs()]
    g = 0
    for c in z:
        g = gcd(g, c)
    return [c // g for c in z]


print("# 1. the cone of completing lines")
q = [[Fraction(QDIAG[i], NORM) if i == j else Fraction(0) for j in R3] for i in R3]
qinv = [[Fraction(NORM, QDIAG[i]) if i == j else Fraction(0) for j in R3] for i in R3]
R = [[73, 59, 25], [-22, 10, 26], [-11, 5, -25]]
VVt = mat(V, tr(V))
D = [[Fraction(7, 3) * qinv[i][j] - VVt[i][j] for j in R3] for i in R3]
check("R R^T = (7/3) q^-1 - V V^T", mat(R, tr(R)) == D)
RqR = mat(mat(tr(R), q), R)
K = [[3942 * (RqR[i][j] - (i == j)) for j in R3] for i in R3]
check("K = 3942 (R^T q R - I) is integral", all(z.denominator == 1 for row in K for z in row))
K = [[int(K[i][j]) for j in R3] for i in R3]
check.eq("K", K, [[840, 1191, -127], [1191, -1764, 1210], [-127, 1210, 924]])
check("tr K = 0", sum(K[i][i] for i in R3) == 0)
u = [442, -140, 525]
check("u = (442, -140, 525) lies on the cone l^T K l = 0", form(K, u, u) == 0)
b = [X, ONE, ZERO]
uKb = sum(u[i] * K[i][j] * b[j] for i in R3 for j in R3)
l = [form(K, b, b) * u[i] - 2 * uKb * b[i] for i in R3]
check("l(x) parametrizes the cone by quadratics", form(K, l, l) == ZERO
      and max(c.degree() for c in l) == 2)
check("the three quadratics have no common root", l[0].gcd(l[1]).gcd(l[2]).degree() == 0)
A = sum(c * c for c in l)
Hcov = [[sum(R[k][a] * Fraction(QDIAG[k], NORM) * V[k][i] for k in R3) for a in R3] for i in range(4)]
N = [sum(q_(h) * c for h, c in zip(Hi, l)) ** 2 for Hi in Hcov]
N.append(-form(adj3(K), l, l))
for i, n in enumerate(N):
    check("f_%d = N_%d / A has degree four on the cone" % (i + 1, i + 1),
          n.degree() <= 4 and A.degree() == 4 and n.gcd(A).degree() == 0
          and n * A[4] != A * n[4])

print("# 2. a rational line: the readings to the two other lines differ (mod 59)")
P = []
for Hi in Hcov:
    a = [q_(NORM * h) for h in Hi]
    al = sum(ai * c for ai, c in zip(a, l))
    bv = [A * ai - al * c for ai, c in zip(a, l)]
    P.append(det3(l, bv, [sum(K[i][j] * bv[j] for j in R3) for i in R3]))
Kl = [sum(K[i][j] * l[j] for j in R3) for i in R3]
P.append(det3(l, Kl, [sum(K[i][j] * Kl[j] for j in R3) for i in R3]))
for i, f in enumerate(P):
    z = primitive(f)
    roots = [t for t in range(59) if sum(c * pow(t, e, 59) for e, c in enumerate(z)) % 59 == 0]
    check("form %d of degree %d has no zero on P^1(F_59)" % (i + 1, len(z) - 1),
          len(z) - 1 == (10 if i < 4 else 6) and not roots and z[-1] % 59 != 0)

print("# 3. three irrational lines: the ten diagonal-free resultants")
ctx = fmpq_mpoly_ctx.get(("x", "y"), "lex")
x, y = ctx.gens()


def lift(p, v):
    return sum((v ** e * c for e, c in enumerate(p.coeffs())), ctx.from_dict({}))


def univariate(m, k):
    d = m.to_dict()
    deg = max(e[k] for e in d)
    c = [fmpq(0)] * (deg + 1)
    for e, v in d.items():
        assert e[1 - k] == 0
        c[e[k]] = v
    return fmpq_poly(c)


def offdiag(n):
    num = lift(n, x) * lift(A, y) - lift(n, y) * lift(A, x)
    quo, rem = divmod(num, x - y)
    assert rem == 0
    return quo


Dd = [offdiag(n) for n in N]
expected = {(1, 4), (2, 4), (3, 4)}
exceptions = []
for i in range(5):
    for j in range(i + 1, 5):
        res = Dd[i].resultant(Dd[j], "y")
        nonzero = res != 0
        degs, both = [], []
        if nonzero:
            _, fac = univariate(res, 0).factor()
            for h, _ in fac:
                if h.degree() <= 1 or (A % h) == 0:
                    continue
                degs.append(h.degree())
                if rational_mod(N[i], A, h) and rational_mod(N[j], A, h):
                    both.append(h)
        real = [h for h in both if sturm(h) > 0]
        want = (i + 1, j + 1) in expected
        check("pair (%d,%d): resultant nonzero, nonlinear factor degrees %s, %d real parameter(s) "
              "with both values rational" % (i + 1, j + 1, sorted(degs), len(real)),
              nonzero and len(real) == (1 if want else 0)
              and all(h.degree() == 2 and sturm(h) == 2 for h in real))
        exceptions += [(i + 1, j + 1, h) for h in real]

print("# 4. the three exceptional tables")
lxy = sum(lift(c, x) * lift(c, y) for c in l)
for i, j, h in exceptions:
    mask = [k + 1 for k in range(5) if rational_mod(N[k], A, h)]
    check("exception (%d,%d): exactly the readings %s are rational" % (i, j, mask), mask == [i, j])
    s = univariate(lift(h, x).resultant(lxy, "x"), 1)
    _, fac = s.factor()
    g = fac[0][0] if len(fac) == 1 else None
    check("exception (%d,%d): the two other lines form one irreducible quartic with four real "
          "roots" % (i, j), g is not None and s.degree() == 4 and g.degree() == 4 and sturm(g) == 4)
    check("exception (%d,%d): all ten readings of the other two lines are irrational" % (i, j),
          g is not None and A % g != 0
          and not any(rational_mod(N[k], A, g) for k in range(5)))

check.finish()
