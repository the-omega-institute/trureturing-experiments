#!/usr/bin/env python3
"""Finite checks for leaf-elliptic-surface.md (python-flint 0.9.0, exact arithmetic).

For each of the fifteen leaf circles of leaf_circles.py, with T = DQ - I,
z = 1 + k t^2, s = z^2 tr(T^2)/2, a = z^2 det(T)/2 and J = s^3 - 27 a^2 z^2:
 1. tr T = 0; s and a are polynomials of degree four, z is irreducible of degree two.
 2. The model y^2 + 2 s x y + 8 a^2 z^2 y = x^3 has discriminant 4096 (a z)^6 J and
    c4 prime to a z; a z is squarefree, J is squarefree of degree 12 and prime to a z.
 3. a is irreducible with Galois group S4, and disc(a) disc(z) is not a square.
 4. J is irreducible over Q, and modulo a prime P it is squarefree of degree 12
    with an irreducible factor of degree 11.
 5. At a prime p = 1 (mod 3) where a and z split into six distinct roots r_j, two
    roots u, v of J with s, a z nonzero give cube-residue symbols
    lambda_j = ((u - r_j)/(v - r_j))^((p-1)/3) with lambda_1..4 not all equal and
    lambda_5 != lambda_6.
Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-tight-frames/leaf-elliptic-surface.py
"""
from fractions import Fraction as F
from math import isqrt

from flint import fmpq_poly, fmpz_poly, nmod_poly

from leaf_circles import T as X, circles, det3, fq, mmul
from seven_slot import Checker, is_prime

check = Checker()


def rat(x):
    return F(int(x.p), int(x.q))


def is_square_rat(x):
    x = F(x)
    return x >= 0 and isqrt(x.numerator) ** 2 == x.numerator and isqrt(x.denominator) ** 2 == x.denominator


def galois_S4(poly):
    """True when the irreducible quartic poly has Galois group S4: its resolvent
    cubic is irreducible and its discriminant is not a square."""
    cs = [rat(x) for x in poly.coeffs()]
    a4 = cs[4]
    e, d, c, b = cs[0] / a4, cs[1] / a4, cs[2] / a4, cs[3] / a4
    R = fmpq_poly([fq(-(b * b * e - 4 * c * e + d * d)), fq(b * d - 4 * e), fq(-c), 1])
    return all(g.degree() == 3 for g, _ in R.factor()[1]) and not is_square_rat(rat(poly.discriminant()))


def irreducible(poly):
    fac = poly.factor()[1]
    return len(fac) == 1 and fac[0][1] == 1


def denominators(*polys):
    m = 1
    for p in polys:
        for c in p.coeffs():
            m *= int(rat(c).denominator)
    return m


def modp_poly(poly, p):
    """Reduction mod p of a rational polynomial with p-integral coefficients."""
    out = []
    for c in poly.coeffs():
        c = rat(c)
        out.append(c.numerator * pow(c.denominator, -1, p) % p)
    return nmod_poly(out, p)


def evmod(poly, r, p):
    return int(modp_poly(poly, p)(r))


def eleven_cycle(J, P):
    """J mod P has degree 12, is squarefree and has an irreducible factor of degree 11."""
    if not is_prime(P) or denominators(J) % P == 0:
        return False
    Jp = modp_poly(J, P)
    if Jp.degree() != 12:
        return False
    lead, fac = Jp.factor()
    return all(e == 1 for _, e in fac) and any(g.degree() == 11 for g, _ in fac)


def split_prime(s, a, z, J, p, u, v):
    """Check a certificate (p, u, v): p = 1 mod 3, a and z split mod p into six
    distinct roots r_j, u and v are roots of J at which s and a z are nonzero, and
    the cube-residue symbols lambda_j = ((u - r_j)/(v - r_j))^((p-1)/3) have
    lambda_1..4 not all equal and lambda_5 != lambda_6.  Returns (roots, lambdas)."""
    if p % 3 != 1 or not is_prime(p) or denominators(s, a, z, J) % p == 0:
        return None
    ap, zp, Jp, sp = (modp_poly(x, p) for x in (a, z, J, s))
    if ap.degree() != 4 or zp.degree() != 2:
        return None
    ra = sorted(int(r) for r, e in ap.roots() if e == 1)
    rz = sorted(int(r) for r, e in zp.roots() if e == 1)
    R = ra + rz
    if len(ra) != 4 or len(rz) != 2 or len(set(R)) != 6 or u == v:
        return None
    for w in (u, v):
        if int(Jp(w)) != 0 or int(sp(w)) == 0 or int(ap(w)) * int(zp(w)) % p == 0:
            return None
    e = (p - 1) // 3
    lam = [pow((u - r) * pow(v - r, -1, p) % p, e, p) for r in R]
    if len(set(lam[:4])) > 1 and lam[4] != lam[5]:
        return R, lam
    return None


# (P, p, u, v) for each circle, found by searching the least primes
CERTS = {
    "original (1,2)": (29, 25939, 9174, 19497),
    "original (1,3)": (233, 8389, 3825, 4959),
    "original (1,4)": (17, 2677, 493, 1388),
    "original (2,1)": (127, 97, 8, 26),
    "original (2,3)": (37, 1381, 147, 191),
    "original (2,4)": (41, 1381, 636, 946),
    "original (3,1)": (223, 439, 122, 143),
    "original (3,2)": (47, 2557, 549, 906),
    "original (3,4)": (103, 8929, 1941, 5906),
    "original (4,1)": (59, 1861, 258, 1503),
    "original (4,2)": (29, 673, 51, 546),
    "original (4,3)": (47, 79, 2, 4),
    "reversed (1,2)": (79, 10009, 483, 5961),
    "reversed (3,4)": (31, 3877, 2156, 3324),
    "reversed (4,3)": (53, 1429, 327, 744),
}


for C in circles():
    lab = C.label()
    z = C.z
    z2 = z * z
    Tz = [[C.MQ[i][j] - (z2 if i == j else 0) for j in range(3)] for i in range(3)]   # z^2 T
    check(lab + ": tr T = 0", Tz[0][0] + Tz[1][1] + Tz[2][2] == 0)
    T2 = mmul(Tz, Tz)
    s, r1 = divmod(T2[0][0] + T2[1][1] + T2[2][2], 2 * z2)          # z^2 tr(T^2)/2
    a, r2 = divmod(det3(Tz), 2 * z2 * z2)                             # z^2 det(T)/2
    check(lab + ": s, a are polynomials", r1 == 0 and r2 == 0)
    check(lab + ": deg s = deg a = 4, deg z = 2", s.degree() == 4 and a.degree() == 4 and z.degree() == 2)
    check(lab + ": z irreducible", irreducible(z))
    J = s ** 3 - 27 * a * a * z2
    a1, a3 = 2 * s, 8 * a * a * z2
    b2, b4, b6 = a1 * a1, a1 * a3, a3 * a3
    disc = -8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6               # b8 = 0
    c4 = b2 * b2 - 24 * b4
    az = a * z
    check(lab + ": discriminant = 4096 (az)^6 J", disc == 4096 * az ** 6 * J)
    check(lab + ": deg J = 12, J squarefree", J.degree() == 12 and J.gcd(J.derivative()).degree() == 0)
    check(lab + ": a z squarefree", az.gcd(az.derivative()).degree() == 0)
    check(lab + ": J, c4 and s prime to a z", J.gcd(az).degree() == 0 and c4.gcd(az).degree() == 0
          and s.gcd(az).degree() == 0)
    check(lab + ": a has Galois group S4", irreducible(a) and galois_S4(a))
    check(lab + ": disc(a) disc(z) not a square", not is_square_rat(rat(a.discriminant()) * rat(z.discriminant())))
    check(lab + ": J irreducible over Q", irreducible(J))
    P, p, u, v = CERTS[lab]
    check(lab + ": J mod %d has a factor of degree 11" % P, eleven_cycle(J, P))
    sp = split_prime(s, a, z, J, p, u, v)
    check(lab + ": split prime %d with separating cube-residue symbols" % p, sp is not None)
    R, lam = sp
    print("   %s: P = %d, p = %d, roots %s, u = %d, v = %d, lambda = %s" % (lab, P, p, R, u, v, lam))

check.finish()
