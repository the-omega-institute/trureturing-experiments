#!/usr/bin/env python3
"""Exact checks for four-cycle-determinant-curve.md (scale one, six sign groups).

Requires python-flint 0.9.0. Run from the repository root:
    python experiments/quantum-geometry/appendix-j-tight-frames/four-cycle-determinant-curve.py
"""
from fractions import Fraction
from math import gcd, isqrt

from flint import fmpq, fmpq_poly, nmod_poly

from four_cycle import WX, Curve, coprime, cross_block, sqfree
from seven_slot import SCALES, Checker, gram, is_prime

check = Checker()
G = gram()
T73, T43 = fmpq(7, 3), fmpq(4, 3)


def q_(z):
    return fmpq(z.numerator, z.denominator)


def is_square(z):
    z = Fraction(int(z.p), int(z.q)) if isinstance(z, fmpq) else Fraction(z)
    n = z.numerator * z.denominator
    return n >= 0 and isqrt(n) ** 2 == n


def irreducible(f):
    _, fac = f.factor()
    return len(fac) == 1 and fac[0][1] == 1


print("# 1. in an odd-degree field only the original scale survives")
for r in SCALES[1:]:
    check("r = %s is not a rational square" % r, not is_square(r))

print("# 2. the anchor curve and the three resultants, six sign groups at r = 1")
for j in (2, 3, 4):
    for s in (1, -1):
        K = Curve(*cross_block(j, s), 1)
        tag = "j=%d s=%+d" % (j, s)
        check(tag + ": disc_y F = 4 D1 D2, a squarefree quartic",
              K.F1 * K.F1 + 4 * WX * K.F0 == 4 * K.D1 * K.D2 and sqfree(K.D1 * K.D2))
        check(tag + ": D1 and D2 are irreducible quadratics",
              K.D1.degree() == 2 and K.D2.degree() == 2 and irreducible(K.D1) and irreducible(K.D2))
        norms = (K.h(T73).norm(), K.h(T43).norm(), K.disc_h().norm())
        check.eq(tag + ": degrees of Res_y(F, h(7/3)), Res_y(F, h(4/3)), Res_y(F, disc h)",
                 tuple(f.degree() for f in norms), (8, 8, 24))
        check(tag + ": all three are irreducible over Q", all(irreducible(f) for f in norms))
        check(tag + ": Res_y(F, h(7/3)) is prime to (1 - x^2) D1 D2",
              coprime(norms[0], WX * K.D1 * K.D2))

print("# 3. the original sign: three rational points, torsion of order two")
for j in (2, 3, 4):
    K = Curve(*cross_block(j, 1), 1)
    k, l = [i for i in (2, 3, 4) if i != j]
    x0, y0 = q_(G[0][j - 1]), q_(G[k - 1][l - 1])
    tag = "j=%d" % j
    f = K.D1 * K.D2
    on = K.F0(x0) + K.F1(x0) * y0 - (1 - x0 * x0) * y0 * y0 == 0
    check(tag + ": the original anchor lies on F = 0 and D1 D2 is a nonzero square there",
          on and f(x0) != 0 and is_square(f(x0)))
    den = 1
    for c in f.coeffs():
        den = den * int(c.q) // gcd(den, int(c.q))
    F = [int(c * den * den) for c in f.coeffs()]
    g, used = 0, []
    for p in range(3, 400):
        if not is_prime(p) or den % p == 0:
            continue
        P = nmod_poly([c % p for c in F], p)
        if P.degree() != 4 or P.gcd(P.derivative()).degree() > 0:
            continue
        squares = set(t * t % p for t in range(1, p))
        # two points at infinity: the leading coefficient den^2 is a square
        n = 2 + sum(1 if int(P(t)) == 0 else (2 if int(P(t)) in squares else 0) for t in range(p))
        g = gcd(g, n)
        used.append(p)
    check.eq(tag + ": gcd of #E(F_p) over %d good primes 3 <= p < 400" % len(used), g, 2)
    n = x0 * x0 + y0 * y0 + K.N
    t = K.A * x0 + K.B * y0
    h = fmpq_poly([-(4 - 2 * n + 2 * t), 6 - n, -4, 1])
    shifted = h(fmpq_poly([T73, 1]))
    check(tag + ": h(7/3 + t) has positive coefficients, so T is positive definite",
          all(c > 0 for c in shifted.coeffs()))
    check(tag + ": h(4/3) = det(T - I) is nonzero, so C != 0", h(T43) != 0)

check.finish()
