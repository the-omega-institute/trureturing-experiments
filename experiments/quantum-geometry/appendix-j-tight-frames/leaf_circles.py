"""The fifteen leaf circles of Appendix J.3.2 (exact arithmetic, python-flint 0.9.0).

Four anchors of squared length 7884 in the metric q = diag(1, 7, 7)/7884 are
given in seven_slot.py. A leaf circle keeps three anchors, moves the fourth one
(the leaf) on the circle of q-unit vectors with a fixed inner product d with a
second anchor (the centre), and is parametrized by t in P^1(Q):

    v(t) = d u + ((1 - k t^2) e + 2 t h) / z,     z = 1 + k t^2,

with u the centre, e orthogonal to u with |e|^2 = 1 - d^2, and h orthogonal to
u and e with |h|^2 = k |e|^2. The residual is D = D0 - v v^T, where D0 is the
residual of the three fixed anchors, and Q is the metric in the coordinates used.

* Original circles (leaf, centre), twelve of them: coordinates of R^3, Q = q,
  k = 219, h = 7 q^{-1}(u x w)/(6*7884) with w the original leaf.
* Reversed circles (1,2), (3,4), (4,3): the sign of the inner product between
  the two fixed anchors other than the centre is reversed. Coordinates are the
  three fixed anchors (centre first, then the other two in increasing order), so
  Q is their Gram matrix with that entry reversed, u = (1,0,0), and D0 = 7/3
  Q^{-1} - I. The vector e is the one returned by PARI/GP 2.15 qfsolve in the
  original computation; any rational point of the circle would do for the
  statements that do not depend on the coordinate t.

z^2 det(DQ) and z^2 det(DQ - I) are polynomials of degree four in t; their
primitive integer parts are called f and c.
"""
from fractions import Fraction as F
from math import gcd

from flint import fmpq, fmpq_poly, fmpz_poly, nmod_poly

from seven_slot import V, NORM, gram, anchor

T = fmpq_poly([0, 1])


def fq(x):
    x = F(x)
    return fmpq(x.numerator, x.denominator)


def mat(rows):
    return [[F(x) for x in r] for r in rows]


def mmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), start=0 * A[0][0]) for j in range(len(B[0]))]
            for i in range(len(A))]


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def adj3(m):
    def c(i, j):
        a, b = [k for k in range(3) if k != i]
        p, s = [k for k in range(3) if k != j]
        v = m[a][p] * m[b][s] - m[a][s] * m[b][p]
        return v if (i + j) % 2 == 0 else -v
    return [[c(j, i) for j in range(3)] for i in range(3)]


def inv3(m):
    d = det3(m)
    return [[x / d for x in r] for r in adj3(m)]


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def qf(Q, x, y):
    return sum(x[i] * Q[i][j] * y[j] for i in range(3) for j in range(3))


I3 = mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
QMET = mat([[F(1, NORM), 0, 0], [0, F(7, NORM), 0], [0, 0, F(7, NORM)]])

# reversed circles: e from qfsolve (PARI/GP 2.15), see the module docstring
REVERSED_E = {
    (1, 2): [F(25975682, 25651251), F(-167972, 117129), F(-8086, 117129)],
    (3, 4): [F(-123332, 1784193), F(7980, 8147), F(263, 8147)],
    (4, 3): [F(-1613161, 1094781), F(8799, 19996), F(33725, 19996)],
}
ORIGINAL = [(i, j) for i in range(1, 5) for j in range(1, 5) if i != j]
REVERSED = [(1, 2), (3, 4), (4, 3)]


class Circle:
    """One leaf circle; sign = +1 (original) or -1 (reversed)."""

    def __init__(self, leaf, centre, sign, infinity=False):
        self.leaf, self.centre, self.sign = leaf, centre, sign
        if sign == 1:
            Q = QMET
            u = [F(x) for x in anchor(centre)]
            w = [F(x) for x in anchor(leaf)]
            d = qf(Q, u, w)
            e = [w[i] - d * u[i] for i in range(3)]
            qi = inv3(Q)
            uw = cross(u, w)
            h = [F(7, 6 * NORM) * sum(qi[i][j] * uw[j] for j in range(3)) for i in range(3)]
            k = F(219)
            VV = [[sum(F(V[a][c] * V[b][c]) for c in range(4)) for b in range(3)] for a in range(3)]
            S3 = [[VV[a][b] - w[a] * w[b] for b in range(3)] for a in range(3)]  # three fixed anchors
            D0 = [[F(7, 3) * qi[a][b] - S3[a][b] for b in range(3)] for a in range(3)]
            A = mmul(S3, Q)
        else:
            G = gram()
            rest = sorted(set(range(1, 5)) - {leaf, centre})
            o = [centre] + rest
            Q = [[G[o[a] - 1][o[b] - 1] for b in range(3)] for a in range(3)]
            Q[1][2], Q[2][1] = -Q[1][2], -Q[2][1]
            u = [F(1), F(0), F(0)]
            d = G[leaf - 1][centre - 1]
            e = REVERSED_E[(leaf, centre)]
            Qu = [sum(Q[a][b] * u[b] for b in range(3)) for a in range(3)]
            Qe = [sum(Q[a][b] * e[b] for b in range(3)) for a in range(3)]
            h = cross(Qu, Qe)
            k = qf(Q, h, h) / qf(Q, e, e)
            qi = inv3(Q)
            D0 = [[F(7, 3) * qi[a][b] - I3[a][b] for b in range(3)] for a in range(3)]
            A = Q
        self.Q, self.u, self.d, self.e, self.h, self.k, self.D0, self.A = Q, u, d, e, h, k, D0, A
        if not infinity:
            self.z = 1 + fq(k) * T * T
            # N(t) = z v(t), entries of degree <= 2
            self.N = [fq(d * u[i]) * self.z + (1 - fq(k) * T * T) * fq(e[i]) + 2 * T * fq(h[i]) for i in range(3)]
        else:
            # the chart s = 1/t: v = d u + ((s^2 - k) e + 2 s h)/(s^2 + k)
            self.z = fq(k) + T * T
            self.N = [fq(d * u[i]) * self.z + (T * T - fq(k)) * fq(e[i]) + 2 * T * fq(h[i]) for i in range(3)]
        z2 = self.z * self.z
        # M = z^2 D, a polynomial matrix
        self.M = [[z2 * fq(D0[a][b]) - self.N[a] * self.N[b] for b in range(3)] for a in range(3)]
        Qp = [[fq(Q[a][b]) for b in range(3)] for a in range(3)]
        self.MQ = mmul(self.M, Qp)
        z4 = z2 * z2
        g12 = det3(self.MQ)
        u12 = det3([[self.MQ[a][b] - (z2 if a == b else 0) for b in range(3)] for a in range(3)])
        self.fz, r1 = divmod(g12, z4)   # z^2 det(DQ)
        self.cz, r2 = divmod(u12, z4)   # z^2 det(DQ - I)
        assert r1 == 0 and r2 == 0
        self.f = primitive(self.fz)
        self.c = primitive(self.cz)
        dQ = det3(Q)
        self.dstar = -dQ * det3([[F(4, 3) * I3[a][b] - A[a][b] for b in range(3)] for a in range(3)])
        self.estar = dQ * det3([[F(7, 3) * I3[a][b] - A[a][b] for b in range(3)] for a in range(3)])

    def label(self):
        return "%s (%d,%d)" % ("original" if self.sign == 1 else "reversed", self.leaf, self.centre)

    def v_at(self, t):
        t = F(t)
        z = 1 + self.k * t * t
        return [self.d * self.u[i] + ((1 - self.k * t * t) * self.e[i] + 2 * t * self.h[i]) / z for i in range(3)]

    def D_at(self, t):
        v = self.v_at(t)
        return [[self.D0[a][b] - v[a] * v[b] for b in range(3)] for a in range(3)]


def circles():
    return [Circle(i, j, 1) for (i, j) in ORIGINAL] + [Circle(i, j, -1) for (i, j) in REVERSED]


def primitive(p):
    """Primitive integer polynomial (fmpz_poly) with positive leading coefficient
    proportional to the nonzero rational polynomial p."""
    c = [F(int(x.p), int(x.q)) for x in p.coeffs()]
    den = 1
    for x in c:
        den = den * x.denominator // gcd(den, x.denominator)
    ints = [int(x * den) for x in c]
    g = 0
    for x in ints:
        g = gcd(g, x)
    ints = [x // g for x in ints]
    if ints[-1] < 0:
        ints = [-x for x in ints]
    return fmpz_poly(ints)


def coeffs(p):
    return [int(x) for x in p.coeffs()]


def ev(cs, x):
    """Evaluate a polynomial given by ascending coefficients at x."""
    r = 0
    for a in reversed(cs):
        r = r * x + a
    return r


def homog(cs, a, b):
    """Value of the binary form of degree len(cs)-1 at (a, b)."""
    n = len(cs) - 1
    return sum(cs[i] * a ** i * b ** (n - i) for i in range(n + 1))
