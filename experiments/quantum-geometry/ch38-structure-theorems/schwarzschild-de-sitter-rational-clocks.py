#!/usr/bin/env python3
"""Finite checks for rational clock rates in the Schwarzschild-de Sitter field.

The clock rate N of a static observer at areal radius r satisfies
N^2 = f(r) = 1 - r_s/r - (Lambda/3) r^2.  With X = -r_s/r and Y = (r_s/r) N this
is the curve E_lambda: Y^2 = X^3 + X^2 - lambda, lambda = Lambda r_s^2 / 3.

The program checks, with exact rational arithmetic where possible:
  - the algebraic identities behind the curve, the isotropic radius and the
    explicit parametrisations (a small polynomial class over Fraction);
  - the group law on the nodal curve (Lambda = 0) and the map psi to Q^*;
  - the point computations, torsion bounds by point counts, and the
    2-isogeny descents that give the ranks of the examples;
  - the descent over the cubic field Q(t), t^3 = 3t + 1, for lambda = 1/9;
  - in double precision: the period identities and the statement that
    log R is twice the elliptic logarithm, at rational points.

The statements and proofs are in schwarzschild-de-sitter-rational-clocks.md.
Only the Python standard library is used; no file is read.

Run: python3 experiments/quantum-geometry/ch38-structure-theorems/schwarzschild-de-sitter-rational-clocks.py
"""
import math
import sys
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt

CHECKS = 0
FAILURES = 0


def check(label, got, expected):
    global CHECKS, FAILURES
    CHECKS += 1
    if got == expected:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %r, expected %r" % (label, got, expected))


def close(label, got, expected, tol):
    global CHECKS, FAILURES
    CHECKS += 1
    if abs(got - expected) <= tol:
        print("ok   " + label)
    else:
        FAILURES += 1
        print("FAIL %s: got %.17g, expected %.17g (tolerance %g)" % (label, got, expected, tol))


# --------------------------------------------------------------------------
# Polynomials and rational functions over Q in named variables
# --------------------------------------------------------------------------

def _merge(m1, m2):
    d = dict(m1)
    for v, e in m2:
        d[v] = d.get(v, 0) + e
    return tuple(sorted(d.items()))


class Poly:
    """Polynomial: dict from monomials (sorted tuples of (variable, exponent)) to Fraction."""

    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {k: v for k, v in (t or {}).items() if v != 0}

    @staticmethod
    def lift(c):
        return c if isinstance(c, Poly) else Poly({(): F(c)})

    def __add__(a, b):
        b = Poly.lift(b)
        t = dict(a.t)
        for k, v in b.t.items():
            t[k] = t.get(k, 0) + v
        return Poly(t)

    __radd__ = __add__

    def __neg__(a):
        return Poly({k: -v for k, v in a.t.items()})

    def __sub__(a, b):
        return a + (-Poly.lift(b))

    def __rsub__(a, b):
        return Poly.lift(b) + (-a)

    def __mul__(a, b):
        b = Poly.lift(b)
        t = {}
        for k1, v1 in a.t.items():
            for k2, v2 in b.t.items():
                k = _merge(k1, k2)
                t[k] = t.get(k, 0) + v1 * v2
        return Poly(t)

    __rmul__ = __mul__

    def __pow__(a, n):
        r = Poly.lift(1)
        for _ in range(n):
            r = r * a
        return r

    def diff(a, x):
        t = {}
        for k, v in a.t.items():
            d = dict(k)
            e = d.get(x, 0)
            if e:
                if e == 1:
                    del d[x]
                else:
                    d[x] = e - 1
                kk = tuple(sorted(d.items()))
                t[kk] = t.get(kk, 0) + v * e
        return Poly(t)

    def is_zero(a):
        return not a.t


class RF:
    """Rational function num/den; no cancellation is needed for zero tests."""

    __slots__ = ("n", "d")

    def __init__(self, n, d=1):
        self.n, self.d = Poly.lift(n), Poly.lift(d)
        assert not self.d.is_zero()

    @staticmethod
    def lift(c):
        return c if isinstance(c, RF) else RF(c)

    def __add__(a, b):
        b = RF.lift(b)
        return RF(a.n * b.d + b.n * a.d, a.d * b.d)

    __radd__ = __add__

    def __neg__(a):
        return RF(-a.n, a.d)

    def __sub__(a, b):
        return a + (-RF.lift(b))

    def __rsub__(a, b):
        return RF.lift(b) + (-a)

    def __mul__(a, b):
        b = RF.lift(b)
        return RF(a.n * b.n, a.d * b.d)

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = RF.lift(b)
        return RF(a.n * b.d, a.d * b.n)

    def __rtruediv__(a, b):
        return RF.lift(b) / a

    def __pow__(a, n):
        r = RF(1)
        for _ in range(n):
            r = r * a
        return r

    def diff(a, x):
        return RF(a.n.diff(x) * a.d - a.n * a.d.diff(x), a.d * a.d)

    def is_zero(a):
        return a.n.is_zero()


def V(name):
    return RF(Poly({((name, 1),): F(1)}))


def zero(label, expr):
    check(label, 0 if expr.is_zero() else "a nonzero rational function", 0)


def disc_cubic_coeffs(a, b, c, d):
    """Discriminant of a x^3 + b x^2 + c x + d."""
    return b * b * c * c - 4 * a * c ** 3 - 4 * b ** 3 * d - 27 * a * a * d * d + 18 * a * b * c * d


# --------------------------------------------------------------------------
# Exact arithmetic on Weierstrass curves y^2 = x^3 + a2 x^2 + a4 x + a6 over Q
# --------------------------------------------------------------------------

class EC:
    def __init__(s, a2, a4, a6):
        s.a2, s.a4, s.a6 = F(a2), F(a4), F(a6)

    def on(s, P):
        return P is None or P[1] ** 2 == P[0] ** 3 + s.a2 * P[0] ** 2 + s.a4 * P[0] + s.a6

    def neg(s, P):
        return None if P is None else (P[0], -P[1])

    def add(s, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        (x1, y1), (x2, y2) = P, Q
        if x1 == x2:
            if y1 + y2 == 0:
                return None
            m = (3 * x1 * x1 + 2 * s.a2 * x1 + s.a4) / (2 * y1)
        else:
            m = (y2 - y1) / (x2 - x1)
        x3 = m * m - s.a2 - x1 - x2
        return (x3, -(y1 + m * (x3 - x1)))

    def mul(s, n, P):
        R, Q = None, P
        if n < 0:
            n, Q = -n, s.neg(P)
        while n:
            if n & 1:
                R = s.add(R, Q)
            Q = s.add(Q, Q)
            n >>= 1
        return R


def factor(n):
    """Prime factorisation of a nonzero integer by trial division: {p: e}."""
    n = abs(n)
    out, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def count_points(a2, a4, a6, p):
    """#E(F_p) for an integral model, p an odd prime."""
    sq = [0] * p
    for y in range(p):
        sq[y * y % p] += 1
    return 1 + sum(sq[(x ** 3 + a2 * x * x + a4 * x + a6) % p] for x in range(p))


def torsion_bound(a2, a4, a6, primes):
    """For odd primes p of good reduction the l-part of E(Q)_tors embeds in E~(F_p)
    whenever l != p.  Returns (counts, B) with |E(Q)_tors| dividing B."""
    D = disc_cubic_coeffs(1, a2, a4, a6)
    cnt = [(p, count_points(a2, a4, a6, p)) for p in primes if p % 2 and D % p]
    assert len(cnt) >= 2
    ells = set()
    for _, n in cnt:
        ells |= set(factor(n))
    B = 1
    for l in ells:
        B *= l ** min(factor(n).get(l, 0) for p, n in cnt if p != l)
    return [n for _, n in cnt], B


def sqfree(n):
    s = 1 if n > 0 else -1
    for p, e in factor(n).items():
        if e % 2:
            s *= p
    return s


def sqfree_divisors(b):
    ps = list(factor(b))
    out = set()
    for sg in (1, -1):
        for bits in product([0, 1], repeat=len(ps)):
            d = sg
            for p, bt in zip(ps, bits):
                if bt:
                    d *= p
            out.add(d)
    return sorted(out)


def insoluble_mod(d, a, b2, p, k):
    """True iff N^2 = d M^4 + a M^2 e^2 + b2 e^4 has no solution mod p^k with (M, e) not both divisible by p."""
    m = p ** k
    S = {(n * n) % m for n in range(m)}
    for M in range(m):
        for e in range(m):
            if M % p == 0 and e % p == 0:
                continue
            if (d * M ** 4 + a * M * M * e * e + b2 * e ** 4) % m in S:
                return False
    return True


def real_soluble(d, a, b2):
    if d > 0 or b2 > 0:
        return True
    return a > 0 and a * a - 4 * d * b2 >= 0


def find_point(d, a, b2, B=40):
    for M in range(1, B):
        for e in range(1, B):
            if gcd(M, e) != 1:
                continue
            v = d * M ** 4 + a * M * M * e * e + b2 * e ** 4
            if v >= 0 and isqrt(v) ** 2 == v:
                return M, e, isqrt(v)
    return None


def alpha_image(a, b):
    """Image of alpha: E(Q) -> Q^*/Q^*2, (x, y) -> x, for E: y^2 = x^3 + a x^2 + b x.
    Each class is realised by a point (checked on E) or excluded over R or Q_p.
    Returns (image, {class: reason}) or (None, None) when undecided."""
    primes = sorted(set([2] + list(factor(b)) + list(factor(a * a - 4 * b))))
    E = EC(a, b, 0)
    image, excluded = set(), {}
    for d in sqfree_divisors(b):
        b2 = b // d
        if sqfree(d) == 1 or sqfree(d) == sqfree(b):
            image.add(d)
            continue
        if not real_soluble(d, a, b2):
            excluded[d] = "R"
            continue
        pt = find_point(d, a, b2)
        if pt is not None:
            M, e, N = pt
            P = (F(d * M * M, e * e), F(d * M * N, e ** 3))
            assert E.on(P)
            image.add(d)
            continue
        why = None
        for p in primes:
            for k in range(1, (6 if p == 2 else 3) + 1):
                if insoluble_mod(d, a, b2, p, k):
                    why = "mod %d^%d" % (p, k)
                    break
            if why:
                break
        if why is None:
            return None, None
        excluded[d] = why
    return image, excluded


def rank_by_2isogeny(a, b):
    """Silverman-Tate III.6: 2^rank = |alpha(G)| |alpha'(G')| / 4."""
    I1, X1 = alpha_image(a, b)
    I2, X2 = alpha_image(-2 * a, a * a - 4 * b)
    if I1 is None or I2 is None:
        return None, None, None
    n = len(I1) * len(I2)
    assert n >= 4 and n & (n - 1) == 0
    return n.bit_length() - 3, (I1, X1), (I2, X2)


# --------------------------------------------------------------------------
# Floating point: cubic roots, Gauss-Legendre quadrature, AGM
# --------------------------------------------------------------------------

def roots_h(lam):
    """Roots e3 < e2 < e1 of X^3 + X^2 - lam for 0 < lam < 4/27 (Viete, then Newton)."""
    c = (27 * lam - 2) / 2
    phi = math.acos(c)
    rs = []
    for k in range(3):
        X = (2 / 3) * math.cos(phi / 3 - 2 * math.pi * k / 3) - 1 / 3
        for _ in range(6):
            X -= (X ** 3 + X ** 2 - lam) / (3 * X * X + 2 * X)
        rs.append(X)
    return sorted(rs)


def gauss_legendre(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        p0, p1 = 1.0, x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


GL = gauss_legendre(40)


def integrate(g, a, b, pieces=8):
    xs, ws = GL
    h = (b - a) / pieces
    s = 0.0
    for j in range(pieces):
        lo = a + j * h
        for x, w in zip(xs, ws):
            s += w * g(lo + (x + 1) * h / 2)
    return s * h / 2


def agm(a, b):
    while abs(a - b) > 1e-15 * a:
        a, b = (a + b) / 2, math.sqrt(a * b)
    return a


# ===================================================================== 1. the clock curve
r, rs, L, x, N, q = V("r"), V("rs"), V("L"), V("x"), V("N"), V("q")
lam = L * rs ** 2 / 3
hC = x ** 2 - rs * x ** 3 - L / 3
Xx = -rs * x
zero("Y^2 - h(X) = r_s^2 (w^2 - h_C(x)) for X = -r_s x, Y = r_s w (h(X) = X^3 + X^2 - lambda)",
     (Xx ** 3 + Xx ** 2 - lam) - rs ** 2 * hC)
fx = 1 - rs * x - (L / 3) / x ** 2
zero("x^2 f = h_C(x): with x = 1/r and w = x N, N^2 = f(r) iff w^2 = h_C(x)", x ** 2 * fx - hC)
lv = V("lam")
zero("disc(X^3 + X^2 - lambda) = lambda (4 - 27 lambda)",
     disc_cubic_coeffs(RF(1), RF(1), RF(0), -lv) - lv * (4 - 27 * lv))
zero("disc_x(-r_s x^3 + x^2 - Lambda/3) = (Lambda/3)(4 - 9 Lambda r_s^2)",
     disc_cubic_coeffs(-rs, RF(1), RF(0), -L / 3) - (L / 3) * (4 - 9 * L * rs ** 2))

# ===================================================================== 2. the isotropic radius (Theorems 2, 3 and 4)
Xr, Yr = -rs / r, rs * N / r
zero("(dX/dr)/Y = 1/(r N), so d log R = dX/Y", Xr.diff("r") / Yr - 1 / (r * N))
xr = 1 / r
zero("-(dx/dr)/w = 1/(r N) with w = x N, so d log R = -dx/w", -xr.diff("r") / (xr * N) - 1 / (r * N))
t = V("t")
Xt, Yt = t ** 2 - 1, t * (t ** 2 - 1)
zero("nodal curve: (t^2-1, t(t^2-1)) lies on Y^2 = X^2 (X + 1)", Yt ** 2 - Xt ** 2 * (Xt + 1))
psi_t = (t - 1) / (t + 1)
zero("nodal curve: psi^*(dz/z) = dX/Y in the slope coordinate t = Y/X",
     psi_t.diff("t") / psi_t - Xt.diff("t") / Yt)
E0 = EC(1, 0, 0)


def psiQ(P):
    return F(1) if P is None else (P[1] - P[0]) / (P[1] + P[0])


def nodal(tq):
    return (tq * tq - 1, tq * (tq * tq - 1))


pts = [nodal(F(a, b)) for a, b in [(2, 1), (3, 7), (-5, 3), (7, 2), (1, 9), (-11, 4)]]
bad = [(P, Q) for P in pts for Q in pts if psiQ(E0.add(P, Q)) != psiQ(P) * psiQ(Q)]
check("nodal curve: psi(P + Q) = psi(P) psi(Q) for all 36 ordered pairs of six rational points", bad, [])
check("nodal curve: psi(-P) = 1/psi(P) for the six points",
      [P for P in pts if psiQ(E0.neg(P)) != 1 / psiQ(P)], [])
T0 = (F(-1), F(0))
check("nodal curve: the horizon T = (-1, 0) lies on the curve, has order 2 and psi(T) = -1",
      (E0.on(T0), E0.add(T0, T0), psiQ(T0)), (True, None, F(-1)))
mu = V("mu")
Rm = rs / (4 * mu)
rm = Rm * (1 + mu) ** 2
Nm = (1 - mu) / (1 + mu)
zero("Lambda = 0: r = R (1+mu)^2, N = (1-mu)/(1+mu), mu = r_s/(4R) solve N^2 = 1 - r_s/r",
     Nm ** 2 - (1 - rs / rm))
X0, Y0 = -rs / rm, rs * Nm / rm
zero("Lambda = 0: psi(P(r)) = (Y - X)/(Y + X) = -4R/r_s", (Y0 - X0) / (Y0 + X0) + 4 * Rm / rs)
zero("Lambda = 0: replacing N by -N (the point -P) replaces mu by 1/mu",
     ((1 - (-Nm)) / (1 + (-Nm))) - 1 / mu)
for m_ in (F(1, 3), F(1, 5), F(7, 10)):
    rv = float((1 + m_) ** 2 / (4 * m_))     # r in units of r_s
    # log R = log r - int_r^oo (1/(s sqrt(1-1/s)) - 1/s) ds; substitute s = r/tau
    tail = integrate(lambda tau: (1 / math.sqrt(1 - tau / rv) - 1) / tau if tau > 0 else 1 / (2 * rv), 0.0, 1.0)
    close("Lambda = 0, mu = %s: log R from dR/R = dr/(r N) with R/r -> 1 equals log(r_s/(4 mu))" % m_,
          math.log(rv) - tail, math.log(1 / (4 * float(m_))), 1e-12)


def omega_parts(lamf):
    e3, e2, e1 = roots_h(lamf)
    om_agm = math.pi / agm(math.sqrt(e1 - e3), math.sqrt(e1 - e2))
    # int_{e1}^oo dX/sqrt(h), X = e1 + (e1-e2) cot^2(phi)
    om_inf = integrate(lambda p: 2 / math.sqrt((e1 - e3) * math.sin(p) ** 2 + (e1 - e2) * math.cos(p) ** 2),
                       0.0, math.pi / 2)
    # int_{e3}^{e2} dX/sqrt(h), X = e3 + (e2-e3) sin^2(theta)
    om_oval = integrate(lambda th: 2 / math.sqrt((e1 - e3) - (e2 - e3) * math.sin(th) ** 2), 0.0, math.pi / 2)
    rb, rc = -1 / e3, -1 / e2                 # units r_s = 1
    # log(R_c/R_b) = int_{rb}^{rc} dr/(r sqrt f), r = rb + (rc-rb) sin^2(theta)

    def g(th):
        rr = rb + (rc - rb) * math.sin(th) ** 2
        return 2 / math.sqrt(lamf * rr * (rr + rb + rc))
    om_r = integrate(g, 0.0, math.pi / 2)
    return (e3, e2, e1), om_agm, om_inf, om_oval, om_r


LAM4 = F(2 ** 10 * 3 ** 2 * 17, 11 ** 6)
for lamv in (F(1, 8), LAM4, F(6, 125), F(1, 9), F(1, 10000), F(4, 27) - F(1, 10 ** 6)):
    _, om_agm, om_inf, om_oval, om_r = omega_parts(float(lamv))
    err = max(abs(om_inf - om_agm), abs(om_oval - om_agm), abs(om_r - om_agm)) / om_agm
    close("lambda = %s: int_{e1}^oo = int_{e3}^{e2} dX/sqrt(h) = log(R_c/R_b) = pi/AGM = %.12f (relative)"
          % (lamv, om_agm), err, 0.0, 1e-12)
close("lambda = 1/8: real period Omega = 3.21615526756...",
      omega_parts(0.125)[1], 3.2161552675608, 1e-12)

# log R is twice the elliptic logarithm, tested at rational points of lambda = 1/8
lam8 = F(1, 8)
E8 = EC(1, 0, -lam8)
P8 = (F(-3, 4), F(1, 8))
(e3, e2, e1), OM, _, _, _ = omega_parts(0.125)


def I_inf(xq):
    """int_{xq}^oo dX/(2 sqrt h) for xq >= e1."""
    phx = math.atan(math.sqrt((e1 - e2) / (xq - e1)))
    return integrate(lambda p: 1 / math.sqrt((e1 - e3) * math.sin(p) ** 2 + (e1 - e2) * math.cos(p) ** 2), 0.0, phx)


def ell(Q):
    """Elliptic logarithm of Q in E^0(R), Q != O, as the representative in [-Omega/2, Omega/2]."""
    return -math.copysign(1.0, float(Q[1])) * I_inf(float(Q[0])) if Q[1] != 0 else OM / 2


def logR_diff(Pa, Pb):
    """log R(Pb) - log R(Pa) for points of the static arc, from the r-integral."""
    rb, rc = -1 / e3, -1 / e2

    def theta(Pt):
        rr = float(-1 / Pt[0])
        return math.asin(math.sqrt(min(1.0, max(0.0, (rr - rb) / (rc - rb)))))

    def g(th):
        rr = rb + (rc - rb) * math.sin(th) ** 2
        return 2 / math.sqrt(0.125 * rr * (rr + rb + rc))
    return integrate(g, theta(Pa), theta(Pb))


arc = []
T8 = (F(-1, 2), F(0))
for n in (1, 3, 5, 7):
    Pn = E8.mul(n, P8)
    arc.append(Pn if Pn[1] > 0 else E8.neg(Pn))
for n in (2, 4):
    Pn = E8.add(T8, E8.mul(n, P8))
    arc.append(Pn if Pn[1] > 0 else E8.neg(Pn))
arc.append(T8)
check("lambda = 1/8: the seven test points (odd multiples of P, T + 2P, T + 4P, T) lie on the oval (X < 0)",
      all(E8.on(Pt) and Pt[0] < 0 for Pt in arc), True)
worst = 0.0
for i in range(len(arc)):
    for j in range(len(arc)):
        if i != j:
            Qd = E8.add(arc[j], E8.neg(arc[i]))
            worst = max(worst, abs(logR_diff(arc[i], arc[j]) - 2 * ell(Qd)))
close("lambda = 1/8: log R(P') - log R(P) = 2 l(P' - P) for all 42 ordered pairs of the seven test points "
      "(six on the static arc, and the horizon T)",
      worst, 0.0, 1e-11)

# ===================================================================== 3. rational parametrisations (Theorems 5 and 9)
u = V("u")


def fr(rv, rsv, Lv, qv=0):
    return 1 - rsv / rv + qv / rv ** 2 - Lv * rv ** 2 / 3


zero("Lambda = 0: r = r_s/(1-u^2), N = u is a K-parametrisation", u ** 2 - fr(rs / (1 - u ** 2), rs, 0))
rp = -2 * u / (u ** 2 + L / 3)
zero("r_s = 0: r = -2u/(u^2 + Lambda/3), N = (Lambda/3 - u^2)/(Lambda/3 + u^2) is a K-parametrisation",
     ((L / 3 - u ** 2) / (L / 3 + u ** 2)) ** 2 - fr(rp, 0, L))
Ln = 4 / (9 * rs ** 2)
rn = -3 * rs * Ln / (Ln + 3 * u ** 2)
zero("9 Lambda r_s^2 = 4: r = -3 r_s Lambda/(Lambda + 3u^2), N = (r - 3r_s/2) u is a K-parametrisation",
     ((rn - 3 * rs / 2) * u) ** 2 - fr(rn, rs, Ln))
zero("9 Lambda r_s^2 = 4: r - r_s - Lambda r^3/3 = -(Lambda/3)(r - 3r_s/2)^2 (r + 3r_s)",
     (r - rs - Ln * r ** 3 / 3) + (Ln / 3) * (r - 3 * rs / 2) ** 2 * (r + 3 * rs))
zero("disc of -(Lambda/3) rho^3 + rho - r_s is (Lambda/3)(4 - 9 Lambda r_s^2)",
     disc_cubic_coeffs(-L / 3, RF(0), RF(1), -rs) - (L / 3) * (4 - 9 * L * rs ** 2))
cA = [V("a%d" % i) for i in range(4)]
cB = [V("b%d" % i) for i in range(4)]
U_, V_ = V("U"), V("Vv")
A = sum((cA[i] * U_ ** i * V_ ** (3 - i) for i in range(4)), RF(0))
B = sum((cB[i] * U_ ** i * V_ ** (3 - i) for i in range(4)), RF(0))
J = A.diff("U") * B.diff("Vv") - A.diff("Vv") * B.diff("U")
zero("Euler: for cubic forms A, B, U J(A,B) = 3 (A B_V - A_V B)", U_ * J - 3 * (A * B.diff("Vv") - A.diff("Vv") * B))
zero("Euler: for cubic forms A, B, V J(A,B) = 3 (A_U B - A B_U)", V_ * J - 3 * (A.diff("U") * B - A * B.diff("U")))
zero("with charge: x^2 f = q x^4 - r_s x^3 + x^2 - Lambda/3, so w = x N gives the quartic curve",
     (x ** 2 * (1 - rs * x + q * x ** 2 - (L / 3) / x ** 2)) - (q * x ** 4 - rs * x ** 3 + x ** 2 - L / 3))
xr_ = (2 * u + rs) / (q - u ** 2)
zero("Reissner-Nordstrom (Lambda = 0): r = (q - u^2)/(2u + r_s), N = 1 + u/r is a K-parametrisation",
     (1 + u * xr_) ** 2 - fr(1 / xr_, rs, 0, q))
zero("r_s = 14, q = 10, Lambda = -9: r^2 f = 3r^4 + r^2 - 14r + 10 = (r-1)^2 (3r^2 + 6r + 10)",
     r ** 2 * fr(r, 14, -9, 10) - (r - 1) ** 2 * (3 * r ** 2 + 6 * r + 10))
check("Z^2 = 3U^2 mod 7 forces U = Z = 0 mod 7, so Z^2 = 3U^2 + 7Y^2 has no primitive integral solution",
      [(Uu, Zz) for Uu in range(7) for Zz in range(7) if (Zz * Zz - 3 * Uu * Uu) % 7 == 0 and (Uu, Zz) != (0, 0)], [])
zero("r_s = 0, q = 3/4, Lambda = -1: f = (r^2 + 3/2)^2 / (3 r^2), c = 1/3 times a square",
     fr(r, 0, -1, F(3, 4)) - (r ** 2 + F(3, 2)) ** 2 / (3 * r ** 2))
Xf, Yf = V("X"), V("Y")
Fov = Xf ** 2 * Yf ** 2 - 0 * Xf * Yf ** 3 + F(-1, 2) * Yf ** 4 - F(3, 2) / 3 * Xf ** 4
zero("r_s = 0, q = -1/2, Lambda = 3/2: F = -(1/2)(X-Y)^2 (X+Y)^2, the case F = c S^2 with c = -1/2",
     Fov + F(1, 2) * (Xf - Yf) ** 2 * (Xf + Yf) ** 2)

# ===================================================================== 4. rational static radii (Theorems 6, 7 and Proposition 8)
# Mazur's list: |S| = (|G|/2 - h)/2 when G is finite and meets the oval
table = {}
for n in (2, 4, 6, 8, 10, 12):
    h = 1 if (n // 2) % 2 == 1 else 0          # the element n/2 lies outside 2G iff n/2 is odd
    table["Z/%d" % n] = (n // 2 - h) // 2
for n in (1, 2, 3, 4):
    table["Z/2xZ/%d" % (2 * n)] = (2 * n - 2) // 2
check("finite G meeting the oval: |S| over Mazur's list of even-order groups, maximum 3", table,
      {"Z/2": 0, "Z/4": 1, "Z/6": 1, "Z/8": 2, "Z/10": 2, "Z/12": 3,
       "Z/2xZ/2": 0, "Z/2xZ/4": 1, "Z/2xZ/6": 2, "Z/2xZ/8": 3})


def static(lamv, xi):
    """r = r_s/xi lies in the static region iff xi > 0 and xi^2 - xi^3 - lambda > 0."""
    return xi > 0 and xi * xi - xi ** 3 - lamv > 0


# dense example lambda = 1/8
check("lambda = 1/8: P = (-3/4, 1/8) lies on E; r_s/r = 3/4, clock 1/6, static",
      (E8.on(P8), -P8[0], P8[1] / (-P8[0]), static(lam8, F(3, 4))), (True, F(3, 4), F(1, 6), True))
Q3 = E8.mul(3, P8)
check("lambda = 1/8: 3P gives r_s/r = 1763/3364 and clock 14751/102254",
      (-Q3[0], abs(Q3[1] / Q3[0])), (F(1763, 3364), F(14751, 102254)))
check("lambda = 1/8: nP lies on the oval (X < 0) exactly for odd n, n = 1..9",
      [n for n in range(1, 10) if E8.mul(n, P8)[0] < 0], [1, 3, 5, 7, 9])
check("lambda = 1/8: the odd multiples give static radii with rational clock",
      all(static(lam8, -E8.mul(n, P8)[0]) for n in (1, 3, 5, 7, 9)), True)
x2 = 4 * E8.mul(2, P8)[0]
check("lambda = 1/8: on the integral model y^2 = x^3 + 4x^2 - 8 (x = 4X), 2P has x = 17/4, not an integer",
      x2, F(17, 4))
cnt8, B8 = torsion_bound(4, 0, -8, [3, 7, 11, 13])
check("lambda = 1/8: point counts %s at p = 3, 7, 11, 13 bound |E(Q)_tors| by 2" % cnt8, (cnt8, B8), ([6, 10, 12, 16], 2))
rk, (I1, X1), (I2, X2) = rank_by_2isogeny(-2, -4)
check("lambda = 1/8: 2-isogeny descent on y^2 = x(x^2 - 2x - 4) gives alpha = {-1, 1}, alpha' = {1, 2, 5, 10}, rank 1 "
      "(excluded: %s; %s)" % (X1, X2), (rk, sorted(I1), sorted(I2)), (1, [-1, 1], [1, 2, 5, 10]))
check("lambda = 1/8: T = (-1/2, 0) is rational 2-torsion, the horizon r_c = 2 r_s",
      (E8.on(T8), E8.add(T8, T8), F(1) / -T8[0], static(lam8, F(1, 2))), (True, None, F(2), False))
rneg = F(-16, 17)
f_neg = 1 - 1 / rneg - F(1, 8) * rneg ** 2
check("lambda = 1/8, r_s = 1: r = -16/17 has f = (95/68)^2 and maps to 2P on E^0, so S needs r > 0",
      (f_neg, (-1 / rneg, (1 / rneg) * F(95, 68)) == E8.mul(2, P8)), (F(95, 68) ** 2, True))

# finite example lambda = 2^10 3^2 17 / 11^6
tq = F(13, 4)
v2 = (tq - 1) * (tq - 3) * (tq * tq - 3)
check("t = 13/4 gives a point of D: (t-1)(t-3)(t^2-3) = (33/16)^2", v2, F(33, 16) ** 2)
e_ = 2 / (tq * tq - 3)
m_ = tq * e_
check("t = 13/4: e = 32/121, lambda = e^2(1+e) = 2^10 3^2 17/11^6, and 0 < lambda < 4/27",
      (e_, e_ * e_ * (1 + e_), 0 < LAM4 < F(4, 27)), (F(32, 121), LAM4, True))
check("finite example: h'(e) = e(3e+2) = (104/121)^2 and 1 + 3e - 2m = (3/11)^2",
      (e_ * (3 * e_ + 2), 1 + 3 * e_ - 2 * m_), (F(104, 121) ** 2, F(3, 11) ** 2))
E4 = EC(1, 0, -LAM4)
P4 = (e_ - m_, -F(3, 11) * m_)
T1 = (e_, F(0))
check("finite example: P = (-72/121, -312/1331) has order 4 with 2P = T1 = (32/121, 0)",
      (P4, E4.on(P4), E4.mul(2, P4) == T1, E4.mul(4, P4)), ((F(-72, 121), F(-312, 1331)), True, True, None))
xi4 = F(72, 121)
check("finite example: r = 121 r_s/72 is static and f = (13/33)^2",
      (static(LAM4, xi4), 1 - xi4 - LAM4 / xi4 ** 2), (True, F(13, 33) ** 2))
Xs, Ys = V("Xs"), V("Ys")
models = [  # (lambda, x(X), y(Y), a2, a4, a6): integral models with x, y affine in X, Y
    (F(1, 8), 4 * Xs + 2, 8 * Ys, -2, -4, 0),
    (F(1, 8), 4 * Xs, 8 * Ys, 4, 0, -8),
    (LAM4, 121 * Xs - 32, 1331 * Ys, 217, 10816, 0),
    (F(6, 125), 25 * Xs - 5, 125 * Ys, 40, 325, 0),
    (F(1, 9), 9 * Xs + 3, 27 * Ys, 0, -27, -27),
    (F(26, 15625), 25 * Xs - 1, 125 * Ys, 28, 53, 0)]
badm = []
for lamv, xm, ym, a2_, a4_, a6_ in models:
    k_ = (ym / Ys) ** 2
    if not ((ym ** 2 - (xm ** 3 + a2_ * xm ** 2 + a4_ * xm + a6_)) - k_ * (Ys ** 2 - (Xs ** 3 + Xs ** 2 - lamv))).is_zero():
        badm.append(lamv)
check("the six integral models used are E_lambda after x = s^2 X + c, y = s^3 Y (s = 2, 2, 11, 5, 3, 5)", badm, [])
rk4, (I1, X1), (I2, X2) = rank_by_2isogeny(217, 10816)
check("finite example: descent on y^2 = x(x^2 + 217x + 10816) gives alpha = {-26, 1}, alpha' = {1, 17}, rank 0 "
      "(excluded: %s; %s)" % (X1, X2), (rk4, sorted(I1), sorted(I2)), (0, [-26, 1], [1, 17]))
cnt4, B4 = torsion_bound(217, 10816, 0, [7, 11, 19, 23, 29])
check("finite example: point counts %s at p = 7, 11, 19, 23, 29 bound |E(Q)_tors| by 4, so E(Q) = {O, P, T1, -P}"
      % cnt4, (cnt4, B4), ([8, 12, 16, 28, 20], 4))

# empty example lambda = 6/125
e1b = F(1, 5)
check("empty example: lambda = 6/125 = (1/5)^2 (6/5), so T1 = (1/5, 0) is rational",
      e1b * e1b * (1 + e1b), F(6, 125))
negd = [d for d in sqfree_divisors(325) if d < 0]
check("empty example: for d in %s both d and 325/d are 3 mod 4" % negd,
      all(d % 4 == 3 and (325 // d) % 4 == 3 for d in negd), True)
check("empty example: 3(M^4 + e^4) mod 4 is never a square for M, e not both even",
      sorted({(3 * (M ** 4 + e ** 4)) % 4 for M in range(4) for e in range(4) if M % 2 or e % 2}), [2, 3])
check("empty example: the oval of y^2 = x(x^2 + 40x + 325) lies in x < 0 (roots -20 +- 5 sqrt 3)",
      (40 * 40 - 4 * 325 > 0, -20 + math.sqrt(75) < 0), (True, True))
rk_e, (I1, X1), (I2, X2) = rank_by_2isogeny(40, 325)
check("empty example: descent on y^2 = x(x^2 + 40x + 325) gives alpha = {1, 13}, alpha' = {1, 3}, rank 0 "
      "(excluded: %s; %s)" % (X1, X2), (rk_e, sorted(I1), sorted(I2)), (0, [1, 13], [1, 3]))

# empty example with infinitely many rational points: lambda = 26/15625
lam26 = F(26, 15625)
E26 = EC(1, 0, -lam26)
check("infinite empty example: lambda = 26/15625 = (1/25)^2 (26/25), so T1 = (1/25, 0) is rational",
      (F(1, 25) ** 2 * (1 + F(1, 25)), E26.on((F(1, 25), F(0)))), (lam26, True))
P26 = (F(1, 20), F(31, 1000))
check("infinite empty example: P = (1/20, 31/1000) lies on E with X > 0 (on E^0); on y^2 = x(x^2 + 28x + 53) "
      "it is (1/4, 31/8), not integral, so P has infinite order",
      (E26.on(P26), P26[0] > 0, (25 * P26[0] - 1, 125 * P26[1])), (True, True, (F(1, 4), F(31, 8))))
negd26 = [d for d in sqfree_divisors(53) if d < 0]
check("infinite empty example: for d in %s both d and 53/d are 3 mod 4, and 28 = 0 mod 4" % negd26,
      all(d % 4 == 3 and (53 // d) % 4 == 3 for d in negd26), True)
check("infinite empty example: the oval of y^2 = x(x^2 + 28x + 53) lies in x < 0 (roots -14 +- sqrt 143)",
      (28 * 28 - 4 * 53 > 0, -14 + math.sqrt(143) < 0), (True, True))
rk26, (I1, X1), (I2, X2) = rank_by_2isogeny(28, 53)
cnt26, B26 = torsion_bound(28, 53, 0, [3, 7, 17])
check("infinite empty example: descent gives alpha = {1, 53}, alpha' = {1, 11, 13, 143}, rank 1; point counts %s "
      "at p = 3, 7, 17 bound the torsion by 2 (excluded: %s; %s)" % (cnt26, X1, X2),
      (rk26, sorted(I1), sorted(I2), B26), (1, [1, 53], [1, 11, 13, 143], 2))

# lambda = 1/9: descent over L = Q(t), t^3 = 3t + 1


def mulL(a, b, mod=None):
    c = [0] * 5
    for i in range(3):
        for j in range(3):
            c[i + j] += a[i] * b[j]
    c[2] += 3 * c[4]
    c[1] += c[4]
    c[1] += 3 * c[3]
    c[0] += c[3]
    out = (c[0], c[1], c[2])
    return tuple(z % mod for z in out) if mod else out


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def norm(a):
    cols = [mulL(a, e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    return det3([[cols[j][i] for j in range(3)] for i in range(3)])


zero("lambda = 1/9: the roots of x^3 - 27x - 27 are 3t with t^3 = 3t + 1",
     ((3 * t) ** 3 - 27 * (3 * t) - 27) - 27 * (t ** 3 - 3 * t - 1))
check("lambda = 1/9: disc(t^3 - 3t - 1) = 81 and disc(x^3 - 27x - 27) = 3^10",
      (disc_cubic_coeffs(1, 0, -3, -1), disc_cubic_coeffs(1, 0, -27, -27)), (81, 3 ** 10))
check("lambda = 1/9: norms N(t) = 1, N(t+1) = -1, N(t-1) = 3, N(-1) = -1, N(t-2) = -1",
      [norm(a) for a in ((0, 1, 0), (1, 1, 0), (-1, 1, 0), (-1, 0, 0), (-2, 1, 0))], [1, -1, 3, -1, -1])
tm1 = (-1, 1, 0)
check("lambda = 1/9: (t-1)^3 = -3 t (t-2), so (3) = (t-1)^3",
      mulL(mulL(tm1, tm1), tm1), tuple(-3 * z for z in mulL((0, 1, 0), (-2, 1, 0))))
check("lambda = 1/9: t - 1 has minimal polynomial s^3 + 3s^2 - 3 (Eisenstein at 3), so O_L = Z[t]",
      [((s + 1) ** 3 - 3 * (s + 1) - 1) - (s ** 3 + 3 * s ** 2 - 3) for s in range(-3, 4)], [0] * 7)
check("lambda = 1/9: t^3 + t + 1 has no root mod 2, so 2 is inert and h_L = 1 (Minkowski bound 2)",
      ([z for z in (0, 1) if (z ** 3 + z + 1) % 2 == 0], F(6, 27) * 9), ([], 2))
troots = sorted((2 * math.cos(a * math.pi / 9) for a in (1, 5, 7)), reverse=True)
check("lambda = 1/9: the real roots of t^3 - 3t - 1 are 2cos(pi/9), 2cos(5pi/9), 2cos(7pi/9)",
      all(abs(z ** 3 - 3 * z - 1) < 1e-12 for z in troots), True)


def sgn(fn):
    return tuple(1 if fn(z) > 0 else -1 for z in troots)


vecs = [sgn(lambda z: -1), sgn(lambda z: z), sgn(lambda z: z + 1)]
span = {tuple(sum(c * (0 if v[j] == 1 else 1) for c, v in zip(cs, vecs)) % 2 for j in range(3))
        for cs in product([0, 1], repeat=3)}
check("lambda = 1/9: sign vectors of -1, t, t+1 span F_2^3, so they generate O_L^*/O_L^*2", len(span), 8)
classes = {"1": lambda z: 1, "t": lambda z: z, "-(t+1)": lambda z: -(z + 1), "-t(t+1)": lambda z: -z * (z + 1)}
check("lambda = 1/9: the norm-square classes 1, t, -(t+1), -t(t+1) have signs (+++), (+--), (--+), (-+-)",
      [sgn(fn) for fn in classes.values()], [(1, 1, 1), (1, -1, -1), (-1, -1, 1), (-1, 1, -1)])
units8 = [a for a in product(range(8), repeat=3) if any(z % 2 for z in a)]
Sq8 = {mulL(w, w, 8) for w in units8}
check("lambda = 1/9: O_{L,2}^*/squares has 16 classes, detected mod 8", len(units8) // len(Sq8), 16)
c43 = (4, (-3) % 8, 0)
mt1 = ((-1) % 8, (-1) % 8, 0)
check("lambda = 1/9: x = 4 gives h(4) = -71 = 1 mod 8, a 2-adic point, and N(4 - 3t) = -71 is odd",
      ((4 ** 3 - 27 * 4 - 27), (4 ** 3 - 27 * 4 - 27) % 8, norm((4, -3, 0))), (-71, 1, -71))
check("lambda = 1/9: [4 - 3t] is not a square in L_2, so delta_2(E(Q_2)) = {1, [4 - 3t]}", c43 in Sq8, False)
check("lambda = 1/9: -(t+1) is neither a square nor (4-3t) times a square in L_2",
      (mt1 in Sq8, any(mulL(c43, s, 8) == mt1 for s in Sq8)), (False, False))
cnt9, B9 = torsion_bound(0, -27, -27, [5, 7, 11, 13])
check("lambda = 1/9: point counts %s at p = 5, 7, 11, 13 leave no odd torsion, so E(Q) = {O}" % cnt9,
      (cnt9, B9), ([5, 5, 7, 19], 1))

# order-4 family and the curve D
xp, yp = V("xp"), V("yp")
tmap = 1 + 4 / (xp + 2)
vmap = 4 * yp / (xp + 2) ** 2
zero("D: v^2 = (t-1)(t-3)(t^2-3) pulls back to y^2 = x^3 - 12x under t = 1 + 4/(x+2), v = 4y/(x+2)^2",
     (vmap ** 2 - (tmap - 1) * (tmap - 3) * (tmap ** 2 - 3)) * (xp + 2) ** 4
     - 16 * (yp ** 2 - (xp ** 3 - 12 * xp)))
J12 = EC(0, -12, 0)
G = (F(-2), F(4))
G3 = J12.mul(3, G)
check("J: G = (-2, 4) lies on y^2 = x^3 - 12x; 3G has x = -2/9 (not an integer) and maps to t = 13/4",
      (J12.on(G), G3[0], 1 + 4 / (G3[0] + 2)), (True, F(-2, 9), F(13, 4)))
t2 = F(123, 25)
check("t = 123/25 also gives a point of D, hence a second lambda with an order-4 point in the static region",
      isqrt(((t2 - 1) * (t2 - 3) * (t2 * t2 - 3)).numerator) ** 2 == ((t2 - 1) * (t2 - 3) * (t2 * t2 - 3)).numerator
      and isqrt(((t2 - 1) * (t2 - 3) * (t2 * t2 - 3)).denominator) ** 2 == ((t2 - 1) * (t2 - 3) * (t2 * t2 - 3)).denominator,
      True)
ef = 2 / (t ** 2 - 3)
mf = t * ef
lamf = ef ** 2 * (1 + ef)
XP = ef - mf
k2 = (t - 1) * (t - 3) / (t ** 2 - 3)
zero("family: P = (e - m, -k m) lies on E_lambda when k^2 = (t-1)(t-3)/(t^2-3), e = 2/(t^2-3), m = t e",
     (XP ** 3 + XP ** 2 - lamf) - k2 * mf ** 2)
zero("family: the tangent at P passes through T1 = (e, 0), i.e. 2 Y^2 = h'(X)(X - e), so 2P = T1",
     2 * k2 * mf ** 2 - (3 * XP ** 2 + 2 * XP) * (XP - ef))
zero("family: T1 = (e, 0) lies on E_lambda", ef ** 3 + ef ** 2 - lamf)
zero("family: m^2 = h'(e) = e(3e + 2)", mf ** 2 - ef * (3 * ef + 2))
zero("family: 4 lambda - 27 lambda^2 = 16 t^4 (t^2-1)(t^2-9)/(t^2-3)^6, so 0 < lambda < 4/27 for t > 3",
     (4 * lamf - 27 * lamf ** 2) - 16 * t ** 4 * (t ** 2 - 1) * (t ** 2 - 9) / (t ** 2 - 3) ** 6)

print("%d checks, %d failures" % (CHECKS, FAILURES))
sys.exit(1 if FAILURES else 0)
