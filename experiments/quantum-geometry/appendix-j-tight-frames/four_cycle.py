"""Shared exact algebra for the four-cycle programs. Requires python-flint 0.9.0.

A branch is (j, r, s): the missing edges are 1j and kl, r is the spectral ratio
and s = +1/-1 keeps or reverses the original sign of the entry g_jl. With
    a = g_1k,  b = g_1l,  c = g_jk,  d = s*g_jl        (k < l)
the scaled anchors b_1, b_j (norm 1) and b_k, b_l (norm 1/r), in this order, have
the Gram matrix
    M = [[1, x, a, b], [x, 1, c, d], [a, c, 1/r, y/r], [b, d, y/r, 1/r]].
The anchor curve is F(x, y) = r^2 det M = 0. It is quadratic in y with leading
coefficient -(1 - x^2), so e = (1 - x^2) y satisfies a monic equation
e^2 = u e + v over Q[x]. A function on the curve is stored as
(P + Q e) / (1 - x^2)^k with P, Q in Q[x].
"""
from fractions import Fraction

from flint import fmpq, fmpq_poly

from seven_slot import SCALES, gram

X = fmpq_poly([0, 1])
ONE = fmpq_poly([1])
ZERO = fmpq_poly([0])
WX = 1 - X * X


def q_(z):
    if isinstance(z, fmpq):
        return z
    z = Fraction(z)
    return fmpq(z.numerator, z.denominator)


class Curve:
    """Function ring of the anchor curve of the cross block [[a, b], [c, d]]."""

    def __init__(self, a, b, c, d, r):
        a, b, c, d, r = map(q_, (a, b, c, d, r))
        self.a, self.b, self.c, self.d, self.r = a, b, c, d, r
        self.N = a * a + b * b + c * c + d * d
        self.A, self.B, self.C = a * c + b * d, a * b + c * d, a * d + b * c
        self.det = a * d - b * c
        # F = -(1-x^2) y^2 + F1 y + F0
        self.F1 = 2 * r * (self.B - self.C * X)
        self.F0 = WX - r * self.N + 2 * r * self.A * X + r * r * self.det ** 2
        self.u, self.v = self.F1, WX * self.F0
        self.x = El(self, X, ZERO, 0)
        self.y = El(self, ZERO, ONE, 1)
        self.D1 = 1 - X * X - r * (a * a + c * c) + 2 * r * a * c * X
        self.D2 = 1 - X * X - r * (b * b + d * d) + 2 * r * b * d * X

    def el(self, p):
        return El(self, p if isinstance(p, fmpq_poly) else fmpq_poly([q_(p)]), ZERO, 0)

    def swapped(self):
        """The same data with the roles of the two missing edges exchanged."""
        return Curve(self.a, self.c, self.b, self.d, self.r)

    def M(self):
        e, x, y, r = self.el, self.x, self.y, self.r
        a, b, c, d = map(e, (self.a, self.b, self.c, self.d))
        o, i = e(1), e(1 / r)
        yr = y * i
        return [[o, x, a, b], [x, o, c, d], [a, c, i, yr], [b, d, yr, i]]

    def W(self):
        return [fmpq(1), fmpq(1), self.r, self.r]

    def spectral(self):
        """(n, t) with det(z - T_A) = z^3 - 4z^2 + (6-n)z - (4-2n+2t)."""
        x, y, e, r = self.x, self.y, self.el, self.r
        n = x * x + y * y + e(r * self.N)
        t = (x * e(self.A) + y * e(self.B)) * e(r)
        return n, t

    def h(self, z):
        n, t = self.spectral()
        z = q_(z)
        e = self.el
        return e(z ** 3 - 4 * z * z + 6 * z - 4) - n * e(z) + n * e(2) - t * e(2)

    def disc_h(self):
        """Discriminant of the cubic h in z."""
        n, t = self.spectral()
        e = self.el
        p, q, s = e(-4), e(6) - n, n * e(2) - t * e(2) - e(4)
        return (p * p * q * q - e(4) * q * q * q - e(4) * p * p * p * s
                + e(18) * p * q * s - e(27) * s * s)


class El:
    __slots__ = ("K", "P", "Q", "k")

    def __init__(self, K, P, Q, k):
        while k and not divmod(P, WX)[1] and not divmod(Q, WX)[1]:
            P, Q, k = divmod(P, WX)[0], divmod(Q, WX)[0], k - 1
        self.K, self.P, self.Q, self.k = K, P, Q, k

    def _to(self, k):
        f = WX ** (k - self.k)
        return self.P * f, self.Q * f

    def __add__(self, o):
        k = max(self.k, o.k)
        (p, q), (s, t) = self._to(k), o._to(k)
        return El(self.K, p + s, q + t, k)

    def __neg__(self):
        return El(self.K, -self.P, -self.Q, self.k)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        qq = self.Q * o.Q
        return El(self.K, self.P * o.P + qq * self.K.v,
                  self.P * o.Q + self.Q * o.P + qq * self.K.u, self.k + o.k)

    def norm(self):
        """Norm to Q(x) times (1-x^2)^(2k), with all factors 1-x^2 removed: a
        polynomial that vanishes at the x-coordinate of every zero of this
        function on the curve with x not equal to 1 or -1."""
        f = self.P * self.P + self.P * self.Q * self.K.u - self.Q * self.Q * self.K.v
        return strip(f, WX)


def strip(f, g):
    """Remove from f every factor in common with g."""
    if not f:
        raise ValueError("identically zero")
    while True:
        c = f.gcd(g)
        if c.degree() < 1:
            return f
        f = divmod(f, c)[0]


def rational_roots(f):
    """All rational roots of a nonzero polynomial, from its factorization."""
    if not f:
        raise ValueError("identically zero")
    return [-g[0] / g[1] for g, _ in f.factor()[1] if g.degree() == 1]


def sqfree(f):
    return f.gcd(f.derivative()).degree() == 0


def coprime(f, g):
    return f.gcd(g).degree() == 0


def cross_block(j, s):
    G = gram()
    k, l = [i for i in (2, 3, 4) if i != j]
    return G[0][k - 1], G[0][l - 1], G[j - 1][k - 1], s * G[j - 1][l - 1]


def branches():
    for j in (2, 3, 4):
        for r in SCALES:
            for s in (1, -1):
                yield (j, r, s), Curve(*cross_block(j, s), r)


def mat_mul(A, B):
    out = []
    for row in A:
        line = []
        for j in range(len(B[0])):
            t = row[0] * B[0][j]
            for i in range(1, len(B)):
                t = t + row[i] * B[i][j]
            line.append(t)
        out.append(line)
    return out


def adj3(m):
    """Adjugate of a 3 x 3 matrix."""
    def c(i, j):
        a, b = [k for k in range(3) if k != i]
        p, q = [k for k in range(3) if k != j]
        v = m[a][p] * m[b][q] - m[a][q] * m[b][p]
        return v if (i + j) % 2 == 0 else -v
    return [[c(j, i) for j in range(3)] for i in range(3)]


def det3(m):
    A = adj3(m)
    return m[0][0] * A[0][0] + m[0][1] * A[1][0] + m[0][2] * A[2][0]
