#!/usr/bin/env python3
"""Finite checks for leaf-circle-residues.md (python-flint 0.9.0, exact arithmetic).

For each of the fifteen leaf circles of leaf_circles.py:
 1. f, c are irreducible quartics; f, c, z are pairwise coprime.
 2. c has Galois group S4.
 3. The symbol (G/d*, U/e*) has a nontrivial residue at c and at f (a root of c,
    resp. f, modulo a prime where the residue is a quadratic non-residue).
 4. The first cone (-m, -k1 det K/m) has the same residue character there.
 5. At the roots of z the matrix -H adj(K) H is the square of a linear form
    over the residue field Q(sqrt(-k)).
 6. The pencil discriminant of the direction curve is J c^6 z^6 f^24 up to a
    constant, J = m2^3 - 27 m3^2 z^2 (m3 = z^2 det(T)/2) irreducible of degree 12; also at t = oo.
 7. At the roots of f: D has rank two and DQ simple spectrum; at the roots of c:
    K has rank two and its kernel line is not H-isotropic; at a root of J (mod a
    prime) DQ - I has a double eigenvalue with a one-dimensional eigenspace.
 8. The elliptic curve w^2 = G/d* has no Q_p-point at the stated odd prime.
Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-tight-frames/leaf-circle-residues.py
"""
from fractions import Fraction as F

from flint import fmpq_poly, fmpz_poly

from leaf_circles import (T, Circle, adj3, circles, coeffs, det3, fq, mmul, primitive)
from seven_slot import Checker, legendre, squarefree, is_prime

check = Checker()


def qpoly(p):
    return fmpq_poly([int(x) for x in p.coeffs()]) if isinstance(p, fmpz_poly) else p


def rat(x):
    return F(int(x.p), int(x.q))


def modp(x, p):
    x = F(x)
    if x.denominator % p == 0:
        raise ValueError("not p-integral")
    return x.numerator * pow(x.denominator, -1, p) % p


def evmod(poly, r, p):
    """Value at r mod p of a rational polynomial with p-integral coefficients."""
    s = 0
    for a in reversed(poly.coeffs()):
        s = (s * r + modp(rat(a), p)) % p
    return s


def roots_mod(poly, p):
    """Simple roots mod p of an integer polynomial whose leading coefficient and
    discriminant are prime to p."""
    cs = [int(x) % p for x in poly.coeffs()]
    return [r for r in range(p) if sum(a * pow(r, i, p) for i, a in enumerate(cs)) % p == 0]


def good_prime(poly, extra):
    disc = rat(qpoly(poly).discriminant())
    lc = int(poly.coeffs()[-1])
    def ok(p):
        if lc % p == 0 or disc.numerator % p == 0 or disc.denominator % p == 0:
            return False
        return all(F(x).denominator % p and F(x).numerator % p for x in extra)
    return ok


def nonresidue_certificate(poly, value, extra):
    """A prime p and a simple root r of poly mod p with value(r) a non-residue."""
    ok = good_prime(poly, extra)
    p = 3
    while p < 2000:
        if is_prime(p) and ok(p):
            for r in roots_mod(poly, p):
                try:
                    u = value(r, p)
                except ValueError:
                    continue
                if u % p and legendre(u, p) == -1:
                    return p, r
        p += 2
    return None


def valuation(poly, g):
    v = 0
    while True:
        q, r = divmod(poly, g)
        if r != 0:
            return v, poly
        poly, v = q, v + 1


def galois_S4(poly):
    """True when the irreducible quartic poly has Galois group S4."""
    cs = [rat(x) for x in qpoly(poly).coeffs()]
    a4 = cs[4]
    e, d, c, b = cs[0] / a4, cs[1] / a4, cs[2] / a4, cs[3] / a4
    R = fmpq_poly([fq(-(b * b * e - 4 * c * e + d * d)), fq(b * d - 4 * e), fq(-c), 1])
    disc = rat(qpoly(poly).discriminant())
    sq = disc > 0 and is_square(disc.numerator) and is_square(disc.denominator)
    return all(g.degree() == 3 for g, _ in R.factor()[1]) and not sq


def is_square(n):
    if n < 0:
        return False
    from math import isqrt
    return isqrt(n) ** 2 == n


def rat_square(x):
    x = F(x)
    return x >= 0 and is_square(x.numerator) and is_square(x.denominator)


# ---------------------------------------------------------------- quadratic field
class QF:
    """Elements a + b*tau of Q(tau), tau^2 = D."""
    D = None

    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(s, o):
        o = o if isinstance(o, QF) else QF(o)
        return QF(s.a + o.a, s.b + o.b)
    __radd__ = __add__

    def __sub__(s, o):
        o = o if isinstance(o, QF) else QF(o)
        return QF(s.a - o.a, s.b - o.b)

    def __rsub__(s, o):
        return QF(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, QF) else QF(o)
        return QF(s.a * o.a + QF.D * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__

    def __neg__(s):
        return QF(-s.a, -s.b)

    def __truediv__(s, o):
        o = o if isinstance(o, QF) else QF(o)
        n = o.a * o.a - QF.D * o.b * o.b
        return s * QF(o.a / n, -o.b / n)

    def iszero(s):
        return s.a == 0 and s.b == 0

    def is_square(s):
        if s.iszero():
            return True
        n = s.a * s.a - QF.D * s.b * s.b
        if not rat_square(n):
            return False
        from math import isqrt
        rn = F(isqrt(n.numerator), isqrt(n.denominator))
        for x2 in ((s.a + rn) / 2, (s.a - rn) / 2):
            if x2 != 0 and rat_square(x2):
                return True
            if x2 == 0 and s.b == 0 and rat_square(s.a / QF.D):
                return True
        return False


def at_tau(poly):
    """Image of a rational polynomial in Q[t]/(t^2 - D)."""
    a, b, pw = F(0), F(0), [F(1), F(0)]
    for c in qpoly(poly).coeffs():
        c = rat(c)
        a += c * pw[0]
        b += c * pw[1]
        pw = [pw[1] * QF.D, pw[0]]
    return QF(a, b)


# ---------------------------------------------------------------- local search
def taylor(cs, r, p):
    """Coefficients of F(r + p x) for ascending integer coefficients cs."""
    n = len(cs)
    out = [0] * n
    # Horner with polynomials
    for a in reversed(cs):
        # out = out * (r + p x) + a
        new = [0] * n
        for i, c in enumerate(out):
            if c:
                new[i] += c * r
                if i + 1 < n:
                    new[i + 1] += c * p
        new[0] += a
        out = new
    return out


def branch(cs, p, k=0):
    """Depth of the exclusion of t in Z_p with value F(t) a square; raises if a
    point is found (or if the recursion does not terminate within depth 40)."""
    from math import gcd
    g = 0
    for c in cs:
        g = gcd(g, c)
    v = 0
    while g % p == 0:
        g //= p
        v += 1
    cs = [c // p ** v for c in cs]
    n = k + v
    if n > 40:
        raise ArithmeticError("no termination")
    depth = n + 1
    for r in range(p):
        u = sum(c * pow(r, i, p) for i, c in enumerate(cs)) % p
        if u == 0:
            depth = max(depth, branch(taylor(cs, r, p), p, n))
        elif n % 2 == 0 and legendre(u, p) == 1:
            raise ArithmeticError("locally soluble")
    return depth


def no_local_point(cs, p):
    """cs: ascending integer coefficients of a quartic P. True if w^2 = P(t)
    has no point over Q_p (both charts of P^1); returns the depth used."""
    d1 = branch(cs, p)
    rev = list(reversed(cs))
    d2 = branch([c * p ** i for i, c in enumerate(rev)], p)  # s = p x
    return max(d1, d2)



def pencil(C):
    """Discriminant of the binary quartic of the pencil of the polynomial model
    (l^T K1 l, y^2 + l^T R1 l) of the direction curve, and J = m2^3 - 27 m3^2 z^2."""
    z = C.z
    z2 = z * z
    A = adj3(C.M)
    A1 = [[divmod(A[a][b], z2)[0] for b in range(3)] for a in range(3)]
    dQ = fq(det3(C.Q))
    Qp = [[fq(C.Q[a][b]) for b in range(3)] for a in range(3)]
    K1 = [[C.fz * Qp[a][b] - dQ * A1[a][b] for b in range(3)] for a in range(3)]
    R1 = mmul(mmul(A1, adj3(K1)), A1)
    R1 = [[dQ * dQ * x for x in r] for r in R1]

    def detxy(x, y):
        return det3([[x * K1[a][b] - y * R1[a][b] for b in range(3)] for a in range(3)])
    c3, c0 = detxy(1, 0), detxy(0, 1)
    p1, m1 = detxy(1, 1), detxy(1, -1)
    c2 = (p1 - m1) / 2 - c0
    c1 = (p1 + m1) / 2 - c3
    # -y*(c3 x^3 + c2 x^2 y + c1 x y^2 + c0 y^3) = b x^3 y + c x^2 y^2 + d x y^3 + e y^4
    b, cc, d, e = -c3, -c2, -c1, -c0
    disc = (-27 * b ** 4 * e ** 2 + 18 * b ** 3 * cc * d * e - 4 * b ** 3 * d ** 3
            - 4 * b ** 2 * cc ** 3 * e + b ** 2 * cc ** 2 * d ** 2)
    Tz = [[C.MQ[i][j] - (z2 if i == j else 0) for j in range(3)] for i in range(3)]
    m2 = divmod(sum(Tz[i][j] * Tz[j][i] for i in range(3) for j in range(3)), z2)[0] / 2
    J = m2 ** 3 - 27 * (C.cz / 2) ** 2 * z2   # m3 = z^2 det(T)/2 = cz/2
    return disc, J


def det_mod(m, p):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])) % p


def rank_mod(m, p):
    a = [r[:] for r in m]
    rk = 0
    for col in range(3):
        piv = next((i for i in range(rk, 3) if a[i][col] % p), None)
        if piv is None:
            continue
        a[rk], a[piv] = a[piv], a[rk]
        inv = pow(a[rk][col], -1, p)
        for i in range(3):
            if i != rk and a[i][col] % p:
                fct = a[i][col] * inv
                a[i] = [(x - fct * y) % p for x, y in zip(a[i], a[rk])]
        rk += 1
    return rk


PRIMES = {"original": {1: 43, 2: 23, 3: 23, 4: 5},
          (1, 2): 181, (3, 4): 19, (4, 3): 241}

# ================================================================ main loop
for C in circles():
    L = C.label()
    f, c, z = qpoly(C.f), qpoly(C.c), C.z
    check(L + ": f, c irreducible quartics",
          f.degree() == 4 and c.degree() == 4 and len(f.factor()[1]) == 1 and len(c.factor()[1]) == 1
          and f.factor()[1][0][1] == 1 and c.factor()[1][0][1] == 1)
    check(L + ": f, c, z pairwise coprime",
          f.resultant(c) != 0 and f.resultant(z) != 0 and c.resultant(z) != 0 and C.k > 0)
    check(L + ": Galois group of c is S4", galois_S4(C.c))
    # residues of the symbol (G/d*, U/e*): G = fz/z^2, U = cz/z^2
    fz, cz = C.fz, C.cz
    extra = [C.dstar, C.estar, C.k] + [rat(x) for x in fz.coeffs()] + [rat(x) for x in cz.coeffs()]
    cert_c = nonresidue_certificate(C.c, lambda r, p: evmod(fz, r, p) * modp(C.dstar, p)
                                    * pow(evmod(z, r, p), 2, p) % p, extra)
    cert_f = nonresidue_certificate(C.f, lambda r, p: evmod(cz, r, p) * modp(C.estar, p)
                                    * pow(evmod(z, r, p), 2, p) % p, extra)
    check(L + ": residue G/d* at c is a non-square, certificate (p, r) = %s" % (cert_c,), cert_c is not None)
    check(L + ": residue U/e* at f is a non-square, certificate (p, r) = %s" % (cert_f,), cert_f is not None)
    # the first cone directly: K = K1/fz with K1 polynomial
    z2 = z * z
    A = adj3(C.M)
    A1 = [[divmod(A[a][b], z2)[0] for b in range(3)] for a in range(3)]
    assert all(divmod(A[a][b], z2)[1] == 0 for a in range(3) for b in range(3))
    dQ = fq(det3(C.Q))
    Qp = [[fq(C.Q[a][b]) for b in range(3)] for a in range(3)]
    K1 = [[fz * Qp[a][b] - dQ * A1[a][b] for b in range(3)] for a in range(3)]
    k1 = K1[0][0]
    m2 = K1[0][0] * K1[1][1] - K1[0][1] * K1[1][0]
    dK = det3(K1)
    # a = -m2/fz^2, b = -k1*dK/(fz^2*m2): tame residue at the irreducible g, as an
    # element of Q[t]/(g) modulo squares, compared with the symbol at the certificate
    agree = True
    for (g, cert, symv) in ((c, cert_c, lambda r, p: evmod(fz, r, p) * modp(C.dstar, p) % p),
                            (f, cert_f, lambda r, p: evmod(cz, r, p) * modp(C.estar, p) % p)):
        an, ad = -m2, fz * fz
        bn, bd = -k1 * dK, fz * fz * m2
        va1, an = valuation(an, g)
        va2, ad = valuation(ad, g)
        vb1, bn = valuation(bn, g)
        vb2, bd = valuation(bd, g)
        v, w = va1 - va2, vb1 - vb2
        num, den = fmpq_poly([(-1) ** ((v * w) % 2)]), fmpq_poly([1])
        if w % 2:
            num, den = num * an, den * ad
        if v % 2:
            num, den = num * bn, den * bd
        inv = den.xgcd(g)[1]
        hpoly = divmod(num * inv, g)[1]
        if not (v % 2 or w % 2):
            agree = False
        # compare the quadratic characters at every simple root mod p, 3 <= p < 300
        ok = good_prime(g, extra + [rat(x) for x in hpoly.coeffs()])
        seen = 0
        for p in range(3, 300, 2):
            if not (is_prime(p) and ok(p)):
                continue
            for r in roots_mod(primitive(g), p):
                hv, sv = evmod(hpoly, r, p), symv(r, p)
                if hv and sv:
                    agree = agree and legendre(hv, p) == legendre(sv, p)
                    seen += legendre(sv, p) == -1
        agree = agree and seen > 0
    check(L + ": the first cone and the symbol have the same residue characters at c and f (all simple roots mod p < 300)", agree)
    # roots of z: G0 = -H0 adj(K0) H0 is the square of a linear form
    QF.D = -1 / C.k
    fzt = at_tau(fz)
    H0 = [[at_tau(A1[a][b]) * QF(rat(dQ)) / fzt for b in range(3)] for a in range(3)]
    K0 = [[QF(C.Q[a][b]) - H0[a][b] for b in range(3)] for a in range(3)]
    def det3q(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
                - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    G0 = mmul(mmul(H0, adj3(K0)), H0)
    G0 = [[-x for x in r] for r in G0]
    rank1 = all((G0[a][b] * G0[c_][d] - G0[a][d] * G0[c_][b]).iszero()
                for a in range(3) for b in range(3) for c_ in range(3) for d in range(3))
    diag = [G0[i][i] for i in range(3) if not G0[i][i].iszero()]
    h0rank2 = det3q(H0).iszero() and any(not (H0[a][b] * H0[c_][d] - H0[a][d] * H0[c_][b]).iszero()
                                         for a in range(3) for b in range(3) for c_ in range(3) for d in range(3))
    check(L + ": at z = 0, H0 has rank two, K0 is invertible, -H0 adj(K0) H0 has rank one",
          h0rank2 and not det3q(K0).iszero() and rank1 and len(diag) > 0)
    check(L + ": at z = 0, a nonzero diagonal entry of -H0 adj(K0) H0 is a square in Q(sqrt(-k))",
          diag[0].is_square())
    # pencil discriminant
    disc, J = pencil(C)
    target = J * c ** 6 * z ** 6 * f ** 24
    ratio, rem = divmod(disc, target)
    check(L + ": pencil discriminant = const * J c^6 z^6 f^24, J irreducible of degree 12 prime to f c z",
          rem == 0 and ratio.degree() == 0 and J.degree() == 12 and len(J.factor()[1]) == 1
          and J.factor()[1][0][1] == 1 and J.gcd(f * c * z).degree() == 0)
    # the same model in the chart s = 1/t: the parametrization has the same shape
    Cinf = Circle(C.leaf, C.centre, C.sign, infinity=True)
    dinf, Jinf = pencil(Cinf)
    check(L + ": t = oo is not a zero of f, c, z or of the pencil discriminant (chart s = 1/t)",
          all(qpoly(P)(0) != 0 for P in (Cinf.f, Cinf.c, Cinf.z, dinf)))
    # roots of J: T = DQ - I has a repeated eigenvalue and is not diagonalizable
    pJ = good_prime(primitive(J), extra)
    found = None
    for p in range(5, 2000, 2):
        if not (is_prime(p) and pJ(p)):
            continue
        rts = roots_mod(primitive(J), p)
        if rts and evmod(z, rts[0], p):
            found = (p, rts[0])
            break
    p, r = found
    zi = pow(evmod(z, r, p), -2, p)
    Tm = [[(evmod(C.MQ[i][j], r, p) * zi - (i == j)) % p for j in range(3)] for i in range(3)]
    tr_ = sum(Tm[i][i] for i in range(3)) % p
    pm_ = sum(Tm[i][i] * Tm[j][j] - Tm[i][j] * Tm[j][i] for i in range(3) for j in range(i + 1, 3)) % p
    dt_ = det_mod(Tm, p)
    lam = [x for x in range(p) if (x ** 3 - tr_ * x * x + pm_ * x - dt_) % p == 0
           and (3 * x * x - 2 * tr_ * x + pm_) % p == 0]
    check(L + ": at a root of J mod %d, DQ - I has a double eigenvalue with a one-dimensional eigenspace" % p,
          len(lam) == 1 and rank_mod([[(Tm[i][j] - (i == j) * lam[0]) % p for j in range(3)] for i in range(3)], p) == 2)
    # roots of f: rank of D two, simple spectrum of DQ
    minors = [A[a][b] for a in range(3) for b in range(3)]
    tr = sum(C.MQ[i][i] for i in range(3))
    pm = sum(C.MQ[i][i] * C.MQ[j][j] - C.MQ[i][j] * C.MQ[j][i] for i in range(3) for j in range(i + 1, 3))
    dt = det3(C.MQ)
    # char poly lambda^3 - tr lambda^2 + pm lambda - dt of MQ = z^2 DQ
    a_, b_, c_ = -tr, pm, -dt
    dch = a_ * a_ * b_ * b_ - 4 * b_ ** 3 - 4 * a_ ** 3 * c_ + 18 * a_ * b_ * c_ - 27 * c_ * c_
    check(L + ": at the roots of f, D has rank two and DQ has simple spectrum",
          divmod(dt, f)[1] == 0 and any(divmod(mm, f)[1] != 0 for mm in minors)
          and dch.gcd(f).degree() == 0)
    # roots of c: K has rank two, kernel line not H-isotropic
    AK = adj3(K1)
    cols = [[AK[i][j] for i in range(3)] for j in range(3)]
    col = next(cl for cl in cols if any(divmod(x, c)[1] != 0 for x in cl))
    hval = sum(col[i] * A1[i][j] * col[j] for i in range(3) for j in range(3))
    check(L + ": at the roots of c, K has rank two and H is nonzero on its kernel",
          divmod(dK, c)[1] == 0 and divmod(hval, c)[1] != 0)
    # local obstruction for w^2 = G/d*
    lam = rat(fz.coeffs()[-1]) / int(C.f.coeffs()[-1])
    s0 = squarefree(lam * C.dstar)
    P = [s0 * x for x in coeffs(C.f)]
    p = PRIMES["original"][C.leaf] if C.sign == 1 else PRIMES[(C.leaf, C.centre)]
    try:
        depth = no_local_point(P, p)
        ok = True
    except ArithmeticError:
        ok, depth = False, None
    check(L + ": w^2 = G/d* has no Q_%d-point (squarefree class of d* is %d, depth %s)"
          % (p, squarefree(C.dstar), depth), ok)

check.finish()
