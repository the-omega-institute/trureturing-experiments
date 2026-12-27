"""Exact algebra for the complete four-cycle tables of Appendix J.3.1
(prop-seven-slot-wreath-field). Requires python-flint 0.9.0.
A cycle is j in {2, 3, 4}: the missing edges are 1j and kl (k < l). With the unit
Gram matrix G of the four anchors of seven_slot.py put
    a = G_1k, b = G_1l, c = G_jk, d = G_jl,
    A = ac + bd, B = ab + cd, C = ad + bc, N = a^2 + b^2 + c^2 + d^2,
and let x = G_1j, y = G_kl be the two missing entries. Then
    F(x, y) = (1 - x^2)(1 - y^2) - N + 2(Ax + By - Cxy) + (ad - bc)^2 = 0,
    D1 = 1 - x^2 - a^2 - c^2 + 2acx,  D2 = 1 - x^2 - b^2 - d^2 + 2bdx,
    g = 25/27 - (x^2 + y^2 + N)/3 - 2(Ax + By).
The curve B is 219 u^2 = D1, 219 v^2 = D2, 219 z^2 = g, with
    (1 - x^2) y = B - Cx + 219 uv.
In the basis of the anchors 1, j, k the Gram matrix is Q = [[1,x,a],[x,1,c],[a,c,1]],
the fourth anchor is Q^-1 (b, d, y), the residual is D = 7/3 Q^-1 - I - a4 a4^T,
H = D^-1, U = Q - H and G = H adj(U) H.
"""
from fractions import Fraction

from flint import (arb, ctx as fctx, fmpq, fmpq_mat, fmpq_poly, fmpz_poly, nmod_poly, fmpz_mod_poly_ctx,
                   fq_default_ctx, fq_default_poly_ctx)

from seven_slot import gram

X = fmpq_poly([0, 1])


def q_(z):
    if isinstance(z, fmpq):
        return z
    z = Fraction(z)
    return fmpq(z.numerator, z.denominator)


# ---------------------------------------------------------------- cycle data
class Cycle:
    def __init__(self, j):
        G = [[q_(e) for e in row] for row in gram()]
        k, l = [i for i in (2, 3, 4) if i != j]
        self.j, self.k, self.l = j, k, l
        a, b, c, d = G[0][k - 1], G[0][l - 1], G[j - 1][k - 1], G[j - 1][l - 1]
        self.a, self.b, self.c, self.d = a, b, c, d
        self.A, self.B, self.C = a * c + b * d, a * b + c * d, a * d + b * c
        self.N = a * a + b * b + c * c + d * d
        self.x0, self.y0 = G[0][j - 1], G[k - 1][l - 1]
        self.D1 = 1 - X * X - (a * a + c * c) + 2 * a * c * X
        self.D2 = 1 - X * X - (b * b + d * d) + 2 * b * d * X

    def F(self, x, y):
        return ((1 - x * x) * (1 - y * y) - self.N + 2 * (self.A * x + self.B * y - self.C * x * y)
                + (self.a * self.d - self.b * self.c) ** 2)

    def g(self, x, y):
        return fmpq(25, 27) - (x * x + y * y + self.N) / 3 - 2 * (self.A * x + self.B * y)


# ---------------------------------------------------------------- power series
class Ser:
    """Truncated power series in t with fmpq coefficients."""
    def __init__(self, c, n):
        c = [q_(e) for e in c][:n]
        self.c = c + [fmpq(0)] * (n - len(c))
        self.n = n

    @staticmethod
    def const(v, n):
        return Ser([v], n)

    def _co(self, o):
        return o if isinstance(o, Ser) else Ser.const(q_(o), self.n)

    def __add__(self, o):
        o = self._co(o)
        return Ser([p + q for p, q in zip(self.c, o.c)], self.n)
    __radd__ = __add__

    def __neg__(self):
        return Ser([-p for p in self.c], self.n)

    def __sub__(self, o):
        return self + (-self._co(o))

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        if not isinstance(o, Ser):
            o = q_(o)
            return Ser([p * o for p in self.c], self.n)
        r = [fmpq(0)] * self.n
        for i, p in enumerate(self.c):
            if p:
                for k in range(self.n - i):
                    r[i + k] += p * o.c[k]
        return Ser(r, self.n)
    __rmul__ = __mul__

    def inv(self):
        a0 = self.c[0]
        r = [1 / a0]
        for m in range(1, self.n):
            r.append(-sum(self.c[i] * r[m - i] for i in range(1, m + 1)) / a0)
        return Ser(r, self.n)

    def __truediv__(self, o):
        if not isinstance(o, Ser):
            return self * (1 / q_(o))
        return self * o.inv()

    def sqrt(self, r0):
        """The square root with constant term r0 (r0^2 must be the constant term)."""
        if r0 * r0 != self.c[0]:
            raise ValueError("constant term")
        r = [r0]
        for m in range(1, self.n):
            s = self.c[m] - sum(r[i] * r[m - i] for i in range(1, m))
            r.append(s / (2 * r0))
        return Ser(r, self.n)


def poly_at(p, s):
    """Evaluate the fmpq_poly p at a series s."""
    r = Ser.const(0, s.n)
    for co in reversed(p.coeffs()):
        r = r * s + co
    return r


def ratsqrt(v):
    v = q_(v)
    p, q = v.p, v.q
    a, b = fmpz_poly([-p, 0, 1]).roots(), fmpz_poly([-q, 0, 1]).roots()
    rp = [r for r, _ in a if r >= 0]
    rq = [r for r, _ in b if r > 0]
    if not rp or not rq:
        raise ValueError("not a rational square: %s" % v)
    return fmpq(rp[0], rq[0])


# ---------------------------------------------------------------- linear algebra
def nullspace(rows, ncols):
    """Basis of the right kernel of a rational matrix given as a list of rows."""
    if not rows:
        return [[fmpq(1) if i == k else fmpq(0) for i in range(ncols)] for k in range(ncols)]
    M = fmpq_mat(len(rows), ncols, [e for r in rows for e in r])
    R, rank = M.rref()
    piv, r = [], 0
    for cidx in range(ncols):
        if r < rank and R[r, cidx] != 0:
            piv.append(cidx)
            r += 1
    free = [cidx for cidx in range(ncols) if cidx not in piv]
    basis = []
    for f in free:
        v = [fmpq(0)] * ncols
        v[f] = fmpq(1)
        for i, p in enumerate(piv):
            v[p] = -R[i, f]
        basis.append(v)
    return basis


# ---------------------------------------------------------------- number fields
class NF:
    """Q[x]/(f) for an irreducible fmpq_poly f."""
    def __init__(self, f):
        self.f = f
        self.n = f.degree()

    def __call__(self, p):
        if not isinstance(p, fmpq_poly):
            p = fmpq_poly([q_(p)])
        return Kel(self, p % self.f)

    def gen(self):
        return self(X)


_SCALARS = (int, fmpq, Fraction)


class Kel:
    __slots__ = ("K", "p")

    def __init__(self, K, p):
        self.K, self.p = K, p

    def _co(self, o):
        if isinstance(o, Kel):
            return o
        if isinstance(o, _SCALARS):
            return self.K(o)
        return None

    def __pow__(self, e):
        r = self.K(1)
        for _ in range(e):
            r = r * self
        return r

    def __add__(self, o):
        o = self._co(o)
        if o is None:
            return NotImplemented
        return Kel(self.K, self.p + o.p)
    __radd__ = __add__

    def __neg__(self):
        return Kel(self.K, -self.p)

    def __sub__(self, o):
        o = self._co(o)
        if o is None:
            return NotImplemented
        return Kel(self.K, self.p - o.p)

    def __rsub__(self, o):
        o = self._co(o)
        if o is None:
            return NotImplemented
        return o - self

    def __mul__(self, o):
        if isinstance(o, Kel):
            return Kel(self.K, (self.p * o.p) % self.K.f)
        if isinstance(o, _SCALARS):
            return Kel(self.K, self.p * q_(o))
        return NotImplemented
    __rmul__ = __mul__

    def inv(self):
        """Inverse by solving the multiplication matrix (exact)."""
        if self.p.is_zero():
            raise ZeroDivisionError("zero in number field")
        n, f = self.K.n, self.K.f
        cols, t = [], self.p
        for i in range(n):
            c = t.coeffs() + [fmpq(0)] * (n - len(t.coeffs()))
            cols.append(c)
            t = (t * X) % f
        M = fmpq_mat(n, n, [cols[c][r] for r in range(n) for c in range(n)])
        rhs = fmpq_mat(n, 1, [fmpq(1)] + [fmpq(0)] * (n - 1))
        sol = M.solve(rhs)
        r = Kel(self.K, fmpq_poly([sol[i, 0] for i in range(n)]))
        if not (r * self - 1).is_zero():
            raise ArithmeticError("inverse")
        return r

    def __truediv__(self, o):
        if isinstance(o, Kel):
            return self * o.inv()
        if isinstance(o, _SCALARS):
            return Kel(self.K, self.p / q_(o))
        return NotImplemented

    def __rtruediv__(self, o):
        o = self._co(o)
        if o is None:
            return NotImplemented
        return o * self.inv()

    def __eq__(self, o):
        return (self - o).p.is_zero()

    def __ne__(self, o):
        return not self == o

    def is_zero(self):
        return self.p.is_zero()


# ---------------------------------------------------------------- Q(eta), eta^2 = -1/219
ETA2 = fmpq(-1, 219)


class E2:
    """a + b*eta over a base field whose elements support + - * / ."""
    __slots__ = ("a", "b")

    def __init__(self, a, b):
        self.a, self.b = a, b

    def __add__(self, o):
        if isinstance(o, E2):
            return E2(self.a + o.a, self.b + o.b)
        return E2(self.a + o, self.b)
    __radd__ = __add__

    def __neg__(self):
        return E2(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, E2):
            return E2(self.a * o.a + self.b * o.b * ETA2, self.a * o.b + self.b * o.a)
        return E2(self.a * o, self.b * o)
    __rmul__ = __mul__

    def inv(self):
        n = self.a * self.a - self.b * self.b * ETA2
        ni = 1 / n if isinstance(n, _SCALARS) else n.inv()
        return E2(self.a * ni, -self.b * ni)

    def __truediv__(self, o):
        if isinstance(o, E2):
            return self * o.inv()
        return E2(self.a / o, self.b / o)

    def __rtruediv__(self, o):
        return self.inv() * o


# ---------------------------------------------------------------- rank-four algebra 1, u, v, uv
def vmul(P, R, du, dv):
    """Product in the algebra with u^2 = du, v^2 = dv; vectors in the basis 1, u, v, uv."""
    out = [0, 0, 0, 0]
    for i in range(4):
        for j in range(4):
            t = P[i] * R[j]
            if i & j & 1:
                t = t * du
            if i & j & 2:
                t = t * dv
            out[i ^ j] = out[i ^ j] + t
    return out


def vnorm(P, du, dv):
    """Norm from the algebra to the base: first u -> -u, then v -> -v."""
    l = vmul(P, [P[0], -P[1], P[2], -P[3]], du, dv)
    return l[0] * l[0] - dv * l[2] * l[2], l


# ---------------------------------------------------------------- real roots
def sturm_seq(f):
    s = [f, f.derivative()]
    while not s[-1].is_zero() and s[-1].degree() > 0:
        r = -(s[-2] % s[-1])
        if r.is_zero():
            break
        s.append(r)
    return s


def _sign_changes(seq, t):
    vals = [p(t) for p in seq]
    vals = [v for v in vals if v != 0]
    return sum(1 for u, w in zip(vals, vals[1:]) if (u > 0) != (w > 0))


def count_roots(f, lo, hi):
    """Number of distinct real roots of a squarefree f in (lo, hi] (Sturm)."""
    s = sturm_seq(f)
    return _sign_changes(s, q_(lo)) - _sign_changes(s, q_(hi))


def isolate(f, lo, hi, width):
    """Disjoint rational intervals (a, b] of width <= width, each with one root of f in (lo, hi]."""
    s = sturm_seq(f)
    out, todo = [], [(q_(lo), q_(hi))]
    while todo:
        a, b = todo.pop()
        n = _sign_changes(s, a) - _sign_changes(s, b)
        if n == 0:
            continue
        if n == 1 and b - a <= width:
            out.append((a, b))
            continue
        m = (a + b) / 2
        todo += [(m, b), (a, m)]
    return sorted(out)


def root_bound(f):
    c = f.coeffs()
    lead = abs(c[-1])
    return 1 + max(abs(e) for e in c[:-1]) / lead


def arb_eval(p, xb):
    """Interval value of the rational polynomial p on the ball xb (Horner)."""
    r = arb(0)
    for c in reversed(p.coeffs()):
        r = r * xb + arb(c)
    return r


def arb_sign(fn, f, box, prec=128):
    """Certified sign of fn at the unique root of f in box = (a, b]. fn maps an arb ball
    to an arb ball (interval arithmetic); the box is bisected and the working precision
    raised until the enclosure excludes zero."""
    a, b = box
    for _ in range(400):
        old = fctx.prec
        fctx.prec = prec
        try:
            v = fn(arb((a + b) / 2, (b - a) / 2))
        finally:
            fctx.prec = old
        if v > 0:
            return 1, (a, b)
        if v < 0:
            return -1, (a, b)
        m = (a + b) / 2
        if f(m) == 0:
            raise ValueError("root at midpoint")
        if count_roots(f, a, m) == 1:
            b = m
        else:
            a = m
        prec = min(2 * prec, 1 << 16)
    raise ArithmeticError("sign not certified")


# ---------------------------------------------------------------- finite fields
def red(c, p):
    """Image of a p-integral rational in Z/p."""
    c = q_(c)
    if c.q % p == 0:
        raise ZeroDivisionError("denominator divisible by %d" % p)
    return int(c.p) * pow(int(c.q), -1, p) % p


# ================================================================ anchors
M5 = 5


def monomials(m):
    out = []
    for z in (0, 1):
        n = m if z else m + 3
        for u in (0, 1):
            for v in (0, 1):
                for k in range(n - u - v + 1):
                    out.append((z, k, u, v))
    return out


class Octic:
    """The rigid octic point of B for the cycle j built from p^*S + 5(P - sP)."""

    def __init__(self, j, m=M5):
        cy = self.cy = Cycle(j)
        self.m = m
        x0, y0 = cy.x0, cy.y0
        self.u0 = ratsqrt(cy.D1(x0) / 219)
        self.v0 = (y0 * (1 - x0 * x0) - cy.B + cy.C * x0) / (219 * self.u0)
        if self.v0 ** 2 != cy.D2(x0) / 219:
            raise ArithmeticError("v sign")
        self.z0 = ratsqrt(cy.g(x0, y0) / 219)
        self.mon = monomials(m)
        self.taylor = self._jets()
        self.w = self._section()
        self.f = self._octic()
        self.K = NF(self.f)
        self.coords = self._coords()

    def _basis(self, Xs, U, V, Z, zconst=None):
        out = []
        q = (1 - Xs * Xs).inv()
        for z, k, u, v in self.mon:
            t = Ser.const(1, Xs.n)
            for _ in range(k):
                t = t * Xs
            if u:
                t = t * U
            if v:
                t = t * V
            if z:
                t = t * (zconst if zconst is not None else Z)
            else:
                t = t * q
            out.append(t)
        return out

    def _jets(self):
        cy, m = self.cy, self.m
        n = 2 * m
        Xs = Ser([cy.x0, 1], n)
        U = poly_at(cy.D1, Xs) / 219
        U = U.sqrt(self.u0)
        V = (poly_at(cy.D2, Xs) / cy.D2(cy.x0)).sqrt(fmpq(1)) * self.v0
        Y = (cy.B - cy.C * Xs + 219 * U * V) / (1 - Xs * Xs)
        Z = (cy.g(Xs, Y) / 219).sqrt(self.z0)
        rows = []
        for su in (-1, 1):
            for sv in (-1, 1):
                if su != sv:
                    for zc in (1, -1):
                        B = self._basis(Xs, U * su, V * sv, None, zconst=zc)
                        for k in range(m):
                            rows.append([b.c[k] for b in B])
                else:
                    for sz in (-1, 1):
                        nn = 0 if (su == 1 and sz == 1) else (2 * m if (su == -1 and sz == 1) else m)
                        B = self._basis(Xs, U * su, V * sv, Z * sz)
                        for k in range(nn):
                            rows.append([b.c[k] for b in B])
        self.nrows_taylor = len(rows)
        return nullspace(rows, len(self.mon))

    def _boundary_rows(self):
        cy, m = self.cy, self.m
        eta = E2(fmpq(0), fmpq(1))
        one = E2(fmpq(1), fmpq(0))
        zero = E2(fmpq(0), fmpq(0))
        rows = []
        for sv in (-1, 1):
            su = -1
            vv = sv * su
            for zz in (0, 1):
                top = m if zz else m + 3
                row = []
                for z, k, u, v in self.mon:
                    if z == zz and k + u + v == top:
                        e = one
                        if u:
                            e = e * (eta * su)
                        if v:
                            e = e * (eta * vv)
                        row.append(e)
                    else:
                        row.append(zero)
                rows.append(row)
        for Xb in (-1, 1):
            for su in (-1, 1):
                for sv in (-1, 1):
                    Uc = eta * (su * (cy.a - cy.c * Xb))
                    Vc = eta * (sv * (cy.b - cy.d * Xb))
                    uv = Uc * Vc
                    inf = (cy.B - cy.C * Xb + 219 * uv.a) != 0
                    discard = su == -1
                    for zz, use in ((0, (not inf) or discard), (1, inf and discard)):
                        if not use:
                            continue
                        row = []
                        for z, k, u, v in self.mon:
                            if z != zz:
                                row.append(zero)
                                continue
                            e = one * fmpq(Xb) ** k
                            if u:
                                e = e * Uc
                            if v:
                                e = e * Vc
                            row.append(e)
                        rows.append(row)
        return rows

    def _section(self):
        Kb = self.taylor
        rows = self._boundary_rows()
        self.nrows_boundary = len(rows)
        # rows * Kb over Q(eta), realified
        M = [[sum((r[i] * Kb[c][i] for i in range(len(r))), E2(fmpq(0), fmpq(0))) for c in range(len(Kb))]
             for r in rows]
        nc = len(Kb)
        real = []
        for r in M:
            real.append([e.a for e in r] + [ETA2 * e.b for e in r])
            real.append([e.b for e in r] + [e.a for e in r])
        ker = nullspace(real, 2 * nc)
        self.boundary_kernel_dim = len(ker)
        lam = ker[0]
        lam = [E2(lam[i], lam[nc + i]) for i in range(nc)]
        w = []
        for i in range(len(self.mon)):
            s = E2(fmpq(0), fmpq(0))
            for c in range(nc):
                s = s + lam[c] * Kb[c][i]
            w.append(s)
        return w

    def _parts(self, Xv, zz):
        out = [0, 0, 0, 0]
        for (z, k, u, v), wi in zip(self.mon, self.w):
            if z == zz:
                out[u + 2 * v] = out[u + 2 * v] + wi * (Xv ** k)
        return out

    def _N(self, Xv, D, E):
        cy = self.cy
        q = 1 - Xv * Xv
        A = [e / q for e in self._parts(Xv, 0)]
        Bz = self._parts(Xv, 1)
        Y = [(cy.B - cy.C * Xv) / q, 0, 0, 219 / q]
        g0 = fmpq(25, 27) - (Xv * Xv + cy.N) / 3 - 2 * cy.A * Xv
        YY = vmul(Y, Y, D, E)
        g = [g0 - YY[0] / 3 - 2 * cy.B * Y[0], -YY[1] / 3, -YY[2] / 3, -YY[3] / 3 - 2 * cy.B * Y[3]]
        AA = vmul(A, A, D, E)
        BB = vmul(vmul(Bz, Bz, D, E), g, D, E)
        return A, Bz, [AA[i] - BB[i] / 219 for i in range(4)]

    def norm_value(self, Xv):
        cy = self.cy
        Xv = q_(Xv)
        D, E = cy.D1(Xv) / 219, cy.D2(Xv) / 219
        _, _, Nn = self._N(Xv, D, E)
        nv, _ = vnorm(Nn, D, E)
        q = 1 - Xv * Xv
        return nv * (q * q) / (Xv - cy.x0) ** (8 * self.m)

    def _octic(self):
        pts = list(range(2, 11))
        vals = [self.norm_value(p) for p in pts]
        pa = lagrange(pts, [v.a for v in vals])
        pb = lagrange(pts, [v.b for v in vals])
        chk = self.norm_value(11)
        self.interpolation_ok = (pa(11) == chk.a and pb(11) == chk.b)
        # pa + eta pb is a Q(eta)-multiple of a rational polynomial
        la, lb = pa.coeffs()[-1] if not pa.is_zero() else fmpq(0), pb.coeffs()[-1] if not pb.is_zero() else fmpq(0)
        # (pa + eta pb) / (la + eta lb)
        nrm = la * la - lb * lb * ETA2
        qa = (pa * la - pb * lb * ETA2) / nrm
        qb = (pb * la - pa * lb) / nrm
        self.norm_descends = qb.is_zero()
        f = qa.numer()
        cont = f.content()
        f = fmpz_poly([c // cont for c in f.coeffs()])
        if f.coeffs()[-1] < 0:
            f = -f
        return fmpq_poly(f)

    def _coords(self):
        cy, K = self.cy, self.K
        Xk = K.gen()
        D, E = K(cy.D1) / 219, K(cy.D2) / 219
        A, Bz, Nn = self._N(Xk, D, E)
        N1, N2, N3, N4 = Nn
        U = -(N1 * N1 + D * N2 * N2 - E * (N3 * N3 + D * N4 * N4)) / (2 * (N1 * N2 - E * N3 * N4))
        V = -(N1 + N2 * U) / (N3 + N4 * U)
        Z = -((A[0] + A[1] * U) + (A[2] + A[3] * U) * V) / ((Bz[0] + Bz[1] * U) + (Bz[2] + Bz[3] * U) * V)
        Y = (cy.B - cy.C * Xk + 219 * U * V) / (1 - Xk * Xk)
        out = []
        self.field_descends = True
        for e in (U, V, Z, Y):
            if not e.b.is_zero():
                self.field_descends = False
            out.append(e.a)
        return out


def lagrange(xs, ys):
    xs = [q_(x) for x in xs]
    r = fmpq_poly([0])
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        t = fmpq_poly([q_(yi)])
        for k, xk in enumerate(xs):
            if k != i:
                t = t * fmpq_poly([-xk, 1]) / (xi - xk)
        r = r + t
    return r


class Nonic:
    """The degree-nine fibre z = (co + k h) . (1, x, y, xy, u, v, uy, vy) of B for the cycle j."""

    def __init__(self, j, kpar):
        cy = self.cy = Cycle(j)
        self.k = q_(kpar)
        self.co, self.h = self._fit()
        self.vec = [c + self.k * hh for c, hh in zip(self.co, self.h)]
        self.raw = self.rootsnorm(self.vec)
        loc = (X * X - 1) * (X - cy.x0) * cy.D1 * cy.D2 * X
        self.f = primitive(clean(self.raw, loc))
        self.K = NF(self.f)
        self.coords = self._coords()

    def _fit(self):
        cy = self.cy
        n = 12
        x0, y0 = cy.x0, cy.y0
        Xs = Ser([x0, 1], n)
        u0 = ratsqrt(cy.D1(x0) / 219)
        v0 = ratsqrt(cy.D2(x0) / 219)
        uu = (poly_at(cy.D1, Xs) / 219).sqrt(u0)
        vv = (poly_at(cy.D2, Xs) / 219).sqrt(v0)
        self.sg = 1
        if 219 * u0 * v0 != (1 - x0 * x0) * y0 - cy.B + cy.C * x0:
            self.sg = -1
            vv = -vv
        yy = (cy.B - cy.C * Xs + 219 * uu * vv) / (1 - Xs * Xs)
        z0 = ratsqrt(cy.g(x0, y0) / 219)
        zz = (cy.g(Xs, yy) / 219).sqrt(z0)
        self.z0 = z0
        S = [Ser.const(1, n), Xs, yy, Xs * yy, uu, vv, uu * yy, vv * yy]
        jet = [[S[c].c[i] for c in range(8)] for i in range(7)]
        ker = nullspace(jet, 8)
        self.jet_kernel_dim = len(ker)
        h = ker[0]
        den = 1
        for e in h:
            den = den * int(e.q) // gcd_(den, int(e.q))
        hi = [int(e * den) for e in h]
        g = 0
        for e in hi:
            g = gcd_(g, abs(e))
        hi = [e // g for e in hi]
        if hi[7] < 0:
            hi = [-e for e in hi]
        # particular solution with last coordinate zero
        sol = nullspace([r[:7] + [-zz.c[i]] for i, r in enumerate(jet)], 8)
        if len(sol) != 1 or sol[0][7] == 0:
            raise ArithmeticError("jet system")
        co = [e / sol[0][7] for e in sol[0][:7]] + [fmpq(0)]
        return co, [fmpq(e) for e in hi]

    def rootsnorm(self, v):
        cy = self.cy
        du, dv = cy.D1 / 219, cy.D2 / 219
        S = 1 - X * X
        Y = [cy.B - cy.C * X, fmpq_poly([0]), fmpq_poly([0]), fmpq_poly([219])]
        base1 = [S * (v[0] + v[1] * X), S * v[4], S * v[5], fmpq_poly([0])]
        base2 = vmul([v[2] + v[3] * X, fmpq_poly([v[6]]), fmpq_poly([v[7]]), fmpq_poly([0])], Y, du, dv)
        base = [base1[i] + base2[i] for i in range(4)]
        YY = vmul(Y, Y, du, dv)
        bb = vmul(base, base, du, dv)
        e0 = S * S * (fmpq(25, 27) - (X * X + cy.N) / 3 - 2 * cy.A * X)
        eq = [(e0 if i == 0 else fmpq_poly([0])) - YY[i] / 3 - 2 * cy.B * Y[i] * S - 219 * bb[i] for i in range(4)]
        self.eq = eq
        nv, l = vnorm(eq, du, dv)
        if not (l[1].is_zero() and l[3].is_zero()):
            raise ArithmeticError("bad norm")
        return nv

    def _coords(self):
        cy, K = self.cy, self.K
        Xk = K.gen()
        du, dv = K(cy.D1) / 219, K(cy.D2) / 219
        eq = [K(e) for e in self.eq]
        l = vmul(eq, [eq[0], -eq[1], eq[2], -eq[3]], du, dv)
        V0 = -l[0] / l[2]
        U0 = -(eq[0] + eq[2] * V0) / (eq[1] + eq[3] * V0)
        Y = (cy.B - cy.C * Xk + 219 * U0 * V0) / (1 - Xk * Xk)
        v = self.vec
        Z = (v[0] + v[1] * Xk + v[2] * Y + v[3] * Xk * Y + v[4] * U0 + v[5] * V0
             + v[6] * U0 * Y + v[7] * V0 * Y)
        return [U0, V0, Z, Y]


def gcd_(a, b):
    while b:
        a, b = b, a % b
    return abs(a)


def primitive(f):
    """The primitive integer multiple of f with positive leading coefficient."""
    g = f.numer()
    cont = g.content()
    g = fmpz_poly([c // cont for c in g.coeffs()])
    if g.coeffs()[-1] < 0:
        g = -g
    return fmpq_poly(g)


def clean(f, loc):
    r = f
    while True:
        g = r.gcd(loc)
        if g.degree() < 1:
            break
        r = r / g if False else divmod(r, g)[0]
    return r / r.coeffs()[-1]


# ================================================================ frames, directions, residue places
def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def adj3(M):
    c = lambda i, j: (M[(j + 1) % 3][(i + 1) % 3] * M[(j + 2) % 3][(i + 2) % 3]
                      - M[(j + 1) % 3][(i + 2) % 3] * M[(j + 2) % 3][(i + 1) % 3])
    return [[c(i, j) for j in range(3)] for i in range(3)]


def inv3(M):
    A, d = adj3(M), det3(M)
    di = 1 / d if not isinstance(d, Kel) else d.inv()
    return [[A[i][j] * di for j in range(3)] for i in range(3)]


def mm(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j] for j in range(3)] for i in range(3)]


def mv(A, v):
    return [A[i][0] * v[0] + A[i][1] * v[1] + A[i][2] * v[2] for i in range(3)]


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def qf(M, u, v):
    return dot(u, mv(M, v))


class Frame:
    """The anchor frame of a cycle at a point (X, Y) of the anchor curve, in a field.
    cst maps a rational number into the field."""

    def __init__(self, cy, Xv, Yv, cst):
        self.cy, self.X, self.Y, self.cst = cy, Xv, Yv, cst
        a, b, c, d = (cst(t) for t in (cy.a, cy.b, cy.c, cy.d))
        one, zero = cst(1), cst(0)
        Q = [[one, Xv, a], [Xv, one, c], [a, c, one]]
        Qi = inv3(Q)
        a4 = mv(Qi, [b, d, Yv])
        s73 = cst(fmpq(7, 3))
        D = [[s73 * Qi[i][j] - (one if i == j else zero) - a4[i] * a4[j] for j in range(3)] for i in range(3)]
        H = inv3(D)
        U = [[Q[i][j] - H[i][j] for j in range(3)] for i in range(3)]
        self.Q, self.Qi, self.a4, self.D, self.H, self.U = Q, Qi, a4, D, H, U
        self.G = mm(mm(H, adj3(U)), H)
        self.plane = [one + Xv, cst(2) + cst(2) * Xv, cst(3) + Yv]

    def conics(self, t):
        """q1, q2 as coefficient lists [s^0, s^1, s^2] at the value t."""
        U, G, co = self.U, self.G, self.plane
        two = self.cst(2)
        q1 = [U[0][0] * t * t + two * U[0][2] * t + U[2][2], two * U[0][1] * t + two * U[1][2], U[1][1]]
        lin = co[0] * t + co[2]
        q2 = [G[0][0] * t * t + two * G[0][2] * t + G[2][2] + lin * lin,
              two * G[0][1] * t + two * G[1][2] + two * co[1] * lin, G[1][1] + co[1] * co[1]]
        return q1, q2

    def quartic(self):
        """Resultant in s of the two conics: coefficient list in t (degree <= 4)."""
        U, G, co = self.U, self.G, self.plane
        two = self.cst(2)
        ca = [U[1][1]]
        cb = [two * U[1][2], two * U[0][1]]
        cc = [U[2][2], two * U[0][2], U[0][0]]
        da = [G[1][1] + co[1] * co[1]]
        db = [two * G[1][2] + two * co[1] * co[2], two * G[0][1] + two * co[1] * co[0]]
        dc = [G[2][2] + co[2] * co[2], two * G[0][2] + two * co[0] * co[2], G[0][0] + co[0] * co[0]]
        P = lambda u, v: pmul(u, v)
        e1 = psub(P(ca, dc), P(da, cc))
        e2 = psub(P(ca, db), P(da, cb))
        e3 = psub(P(cb, dc), P(db, cc))
        return psub(P(e1, e1), P(e2, e3))

    def common_s(self, t):
        """The common root s of the two conics at t (assumes it is unique)."""
        q1, q2 = self.conics(t)
        # eliminate s^2: q2[2] q1 - q1[2] q2 is linear in s
        l0 = q2[2] * q1[0] - q1[2] * q2[0]
        l1 = q2[2] * q1[1] - q1[2] * q2[1]
        return -l0 / l1, q1, q2

    def columns(self, t, s):
        """The seven columns e1, e2, e3, a4, l, va, vb of the table at the direction (t, s)."""
        one, zero = self.cst(1), self.cst(0)
        H, U = self.H, self.U
        l = [t, s, one]
        w = dot(l, self.plane)
        h = mv(H, l)
        m = [one, zero, -h[0] / h[2]]
        n = [zero, one, -h[1] / h[2]]
        um, un = qf(U, m, n), qf(U, n, n)
        va = [m[i] + n[i] * ((-um + w / h[2]) / un) for i in range(3)]
        vb = [m[i] + n[i] * ((-um - w / h[2]) / un) for i in range(3)]
        cols = [[one, zero, zero], [zero, one, zero], [zero, zero, one], self.a4, l, va, vb]
        return cols

    def gram(self, cols):
        return [[qf(self.Q, u, v) for v in cols] for u in cols]


def psub(u, v):
    n = max(len(u), len(v))
    return [(u[i] if i < len(u) else 0) - (v[i] if i < len(v) else 0) for i in range(n)]


def pmul(u, v):
    out = [0] * (len(u) + len(v) - 1)
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            out[i + j] = out[i + j] + a * b
    return out


def peval(u, t):
    r = 0
    for c in reversed(u):
        r = r * t + c
    return r


EDGES = [(i, k) for k in range(4, 7) for i in range(k)]   # the fifteen varying edges


def entries(M):
    """Squared normalized inner products on the fifteen varying edges."""
    return [M[i][k] * M[i][k] / (M[i][i] * M[k][k]) for i, k in EDGES]


# ---------------------------------------------------------------- finite fields
class FF:
    """A finite field F_{p^e} with a constant map for p-integral rationals."""

    def __init__(self, p, modulus=None, degree=None):
        self.p = p
        if modulus is not None and modulus.degree() > 1:
            P = fmpz_mod_poly_ctx(p)
            self.ctx = fq_default_ctx(modulus=P([int(c) for c in modulus.coeffs()]))
            self.e = modulus.degree()
        else:
            self.e = degree or 1
            self.ctx = fq_default_ctx(p, self.e)
        self.R = fq_default_poly_ctx(self.ctx)

    def cst(self, q):
        return self.ctx(red(q, self.p))

    def poly_at(self, f, xv):
        r = self.ctx(0)
        for c in reversed(f.coeffs()):
            r = r * xv + self.cst(c)
        return r

    def embed(self, other_elem, image_of_gen):
        """Image of an element of another field F_p[z]/(m) under z -> image_of_gen."""
        r = self.ctx(0)
        for c in reversed(other_elem.to_list()):
            r = r * image_of_gen + self.ctx(int(c))
        return r


def nmod_factor(f, p):
    """(degree list, factors) of the rational polynomial f modulo p; None if f mod p
    drops degree or is not squarefree."""
    g = nmod_poly([red(c, p) for c in f.coeffs()], p)
    if g.degree() != f.degree() or g.gcd(g.derivative()).degree() != 0:
        return None
    return [fa for fa, _ in g.factor()[1]]


def _int(c):
    l = c.to_list()
    return int(l[0]) if l else 0


def sign_rows(anchor, p):
    try:
        return _sign_rows(anchor, p)
    except ZeroDivisionError:
        return None


def _sign_rows(anchor, p):
    """Rows (e, [(d, h5, h6), ...]) of the Frobenius at p on the table points over
    each prime of the anchor field above p; h5, h6 are the nonsquare bits of the
    squared lengths n5, n6 in the full residue field. None if p is not good."""
    cy, f, Yp = anchor.cy, anchor.f, anchor.coords[3].p
    facs = nmod_factor(f, p)
    if facs is None:
        return None
    rows = []
    for bb in facs:
        e = bb.degree()
        F1 = FF(p, modulus=bb)
        X1 = F1.ctx.gen() if e > 1 else F1.ctx(int(-int(bb.coeffs()[0]) * pow(int(bb.coeffs()[1]), -1, p) % p))
        Y1 = F1.poly_at(Yp, X1)
        fr = Frame(cy, X1, Y1, F1.cst)
        qc = fr.quartic()
        qpol = F1.R(qc)
        if qpol.degree() != 4 or qpol.gcd(qpol.derivative()).degree() != 0:
            return None
        out = []
        for qq, _ in qpol.factor()[1]:
            dq = qq.degree()
            if dq == 1:
                F2, X2, Y2, fr2 = F1, X1, Y1, fr
                c = qq.coeffs()
                t = -c[0] / c[1]
            else:
                F2 = FF(p, degree=e * dq)
                if e > 1:
                    bb2 = F2.R([F2.ctx(int(c)) for c in bb.coeffs()])
                    X2 = bb2.roots()[0][0]
                    qq2 = F2.R([F2.embed(c, X2) for c in qq.coeffs()])
                else:
                    X2 = F2.ctx(_int(X1))
                    qq2 = F2.R([F2.ctx(_int(c)) for c in qq.coeffs()])
                Y2 = F2.poly_at(Yp, X2)
                fr2 = Frame(cy, X2, Y2, F2.cst)
                t = qq2.roots()[0][0]
            s, q1, q2 = fr2.common_s(t)
            if any(not v.is_zero() for v in (peval(q1, s), peval(q2, s))):
                return None
            cols = fr2.columns(t, s)
            nn = [qf(fr2.Q, v, v) for v in cols[4:]]
            if any(v.is_zero() for v in nn):
                return None
            bits = [0 if v.is_square() else 1 for v in nn]
            if sum(bits) % 2:
                raise ArithmeticError("sign product at %d" % p)
            out.append((dq, bits[0], bits[1]))
        rows.append((e, out))
    return rows
