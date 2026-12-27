#!/usr/bin/env python3
"""Exact checks for five-reading-irrational-minimum.md: the least number of
irrational directed probabilities in a real fixed state realizing five of the six
readings of the anchors of squared length 7884 at retention 97/195.

Requires python-flint 0.9.0. Run from the repository root:
    python experiments/quantum-geometry/appendix-j-tight-frames/five-reading-irrational-minimum.py
"""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import gcd, isqrt

from flint import fmpq, fmpq_mpoly_ctx, fmpq_poly, fmpz_mat, fmpz_poly

from seven_slot import SCALES, V, Checker, det, gram

check = Checker()
R3 = range(3)
G = gram()
q = [[Fr(1, 7884), 0, 0], [0, Fr(7, 7884), 0], [0, 0, Fr(7, 7884)]]
qinv = [[Fr(7884), 0, 0], [0, Fr(7884, 7), 0], [0, 0, Fr(7884, 7)]]
PAIRS = [(i, j) for i in range(4) for j in range(i + 1, 4)]
X1 = fmpq_poly([0, 1])
AV = dict(zip(PAIRS, (-492, 5266, 520, 5514, 1104, 1584)))   # 7884 g
Rm = [[73, 59, 25], [-22, 10, 26], [-11, 5, -25]]               # the matrix L of the page
e = [442, -140, 525]


def q_(z):
    if isinstance(z, fmpq):
        return z
    z = Fr(z)
    return fmpq(z.numerator, z.denominator)


def fr(c):
    return Fr(int(c.p), int(c.q))


def col(i):
    return [Fr(V[k][i]) for k in R3]


def qdot(a, b):
    return sum(q[k][k] * a[k] * b[k] for k in R3)


def adj3(m):
    c = lambda i, j: (m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3]
                      - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3])
    return [[c(j, i) for j in R3] for i in R3]


def inv3(m):
    d = det(m)
    return [[z / d for z in row] for row in adj3(m)]


def mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]


def mv(a, v):
    return [sum(a[i][k] * v[k] for k in range(len(v))) for i in range(len(a))]


def is_square(z):
    z = Fr(z)
    n = z.numerator * z.denominator
    return n >= 0 and isqrt(n) ** 2 == n


def sturm(f):
    """Number of distinct real roots of a nonzero fmpq_poly."""
    f = f / f.gcd(f.derivative())
    if f.degree() < 1:
        return 0
    seq = [f, f.derivative()]
    while seq[-1].degree() > 0:
        seq.append(-(seq[-2] % seq[-1]))

    def changes(sign):
        s = [g[g.degree()] * (sign ** g.degree()) for g in seq]
        s = [z > 0 for z in s if z != 0]
        return sum(a != b for a, b in zip(s, s[1:]))
    return changes(-1) - changes(1)


def rational_roots(f):
    if f.degree() < 1:
        return []
    return [-g[0] / g[1] for g, _ in f.factor()[1] if g.degree() == 1]


def reflected(j, i):
    """The anchors with column j replaced by its q-reflection in the plane of the two
    anchors other than i and j."""
    k, l = [t for t in range(4) if t not in (i, j)]
    a, b, vj = col(k), col(l), col(j)
    gm = [[qdot(a, a), qdot(a, b)], [qdot(b, a), qdot(b, b)]]
    dg = gm[0][0] * gm[1][1] - gm[0][1] ** 2
    ra = [qdot(a, vj), qdot(b, vj)]
    c0 = (gm[1][1] * ra[0] - gm[0][1] * ra[1]) / dg
    c1 = (-gm[0][1] * ra[0] + gm[0][0] * ra[1]) / dg
    cols = [col(t) for t in range(4)]
    cols[j] = [2 * (c0 * a[t] + c1 * b[t]) - vj[t] for t in R3]
    return cols


def residual(cols):
    D = [[Fr(7, 3) * qinv[r][s] - sum(c[r] * c[s] for c in cols) for s in R3] for r in R3]
    H = inv3(D)
    K = [[q[r][s] - H[r][s] for s in R3] for r in R3]
    return D, H, K


# ---------------------------------------------------------------- polynomials in x, y
ctx = fmpq_mpoly_ctx.get(("x", "y"), "lex")
x, y = ctx.gens()
ctxXY = fmpq_mpoly_ctx.get(("X", "Y"), "lex")
XX, YY = ctxXY.gens()


def primitive_mpoly(p):
    """p divided by a rational constant so that its coefficients are coprime integers."""
    d = p.to_dict()
    den = 1
    for c in d.values():
        den = den * int(c.q) // gcd(den, int(c.q))
    g = 0
    for c in d.values():
        g = gcd(g, int(c * den))
    return p * fmpq(den, g)


def form(M, a, b):
    return sum((q_(M[r][s]) * a[r] * b[s] for r in R3 for s in R3), ctx.from_dict({}))


def ycoeffs(p):
    """p as a list [P_0(x), P_1(x), ...] of coefficients of powers of y."""
    out = {}
    for (ex, ey), c in p.to_dict().items():
        out.setdefault(ey, {})[ex] = c
    deg = max(out) if out else 0
    res = []
    for e in range(deg + 1):
        cs = out.get(e, {})
        m = max(cs) if cs else 0
        res.append(fmpq_poly([cs.get(t, fmpq(0)) for t in range(m + 1)]))
    return res


def univ(p, var):
    """A polynomial in one of x, y only, as an fmpq_poly."""
    d = p.to_dict()
    k = 0 if var == "x" else 1
    deg = max((e[k] for e in d), default=0)
    c = [fmpq(0)] * (deg + 1)
    for e, v in d.items():
        assert e[1 - k] == 0
        c[e[k]] = v
    return fmpq_poly(c)


class NF:
    """Arithmetic in Q[x]/(h) for an irreducible h."""

    def __init__(self, h):
        self.h = h

    def red(self, f):
        return f % self.h

    def inv(self, f):
        g, s, _ = (f % self.h).xgcd(self.h)
        assert g.degree() == 0 and g != 0
        return (s / g[0]) % self.h

    def poly_gcd(self, a, b):
        """gcd of two polynomials in y with coefficients in Q[x]/(h), monic."""
        a = [self.red(c) for c in a]
        b = [self.red(c) for c in b]

        def trim(p):
            while p and p[-1] == 0:
                p = p[:-1]
            return p
        a, b = trim(a), trim(b)
        while b:
            while len(a) >= len(b):
                f = (a[-1] * self.inv(b[-1])) % self.h
                sh = len(a) - len(b)
                a = [((a[t] - (f * b[t - sh] if t >= sh else 0)) % self.h) for t in range(len(a))]
                a = trim(a)
                if not a:
                    break
            a, b = b, a
        if not a:
            return []
        lead = self.inv(a[-1])
        return [(c * lead) % self.h for c in a]


def normal_form(p, cn):
    """Reduce p modulo the conic cn = c2 y^2 + c1(x) y + c0(x), c2 a nonzero constant."""
    C = ycoeffs(cn)
    assert len(C) == 3 and C[2].degree() == 0 and C[2] != 0
    P = ycoeffs(p)
    while len(P) > 2:
        top = P.pop()
        f = top / C[2][0]
        P[-1] = P[-1] - f * C[1]
        P[-2] = P[-2] - f * C[0]
    while len(P) < 2:
        P.append(fmpq_poly([0]))
    return P


def plane_quartic(fa, fb, a0, cn):
    """The homogeneous quartic relation Phi(T0, T1, T2) with Phi(A, F_a, F_b) = 0 on the
    conic; returns Phi(1, X, Y) and the dimension of the space of such quartics."""
    monos = [(4 - s - t, s, t) for s in range(5) for t in range(5 - s)]
    pw = {}
    for base, nm in ((a0, 0), (fa, 1), (fb, 2)):
        acc = ctx.from_dict({(0, 0): 1})
        for e in range(5):
            pw[(nm, e)] = acc
            acc = acc * base
    rows = []
    for m in monos:
        val = pw[(0, m[0])] * pw[(1, m[1])] * pw[(2, m[2])]
        P0, P1 = normal_form(val, cn)
        assert P0.degree() <= 8 and P1.degree() <= 7
        vec = [P0[t] for t in range(9)] + [P1[t] for t in range(8)]
        rows.append([fr(c) for c in vec])
    # columns = monomials; clear denominators per column
    cols, dens = [], []
    for r in rows:
        den = 1
        for c in r:
            den = den * c.denominator // gcd(den, c.denominator)
        cols.append([int(c * den) for c in r])
        dens.append(den)
    M = fmpz_mat([[cols[mi][t] for mi in range(len(monos))] for t in range(17)])
    ker, nul = M.nullspace()
    vec = [int(ker[t, 0]) * dens[t] for t in range(len(monos))]
    phi = sum((vec[t] * XX ** monos[t][1] * YY ** monos[t][2] for t in range(len(monos)) if vec[t]),
              ctxXY.from_dict({}))
    return phi, nul


def rational_singular_points(phi):
    px, py = phi.derivative(0), phi.derivative(1)
    r1 = phi.resultant(px, "Y")
    r2 = phi.resultant(py, "Y")

    def to_poly(r):
        d = r.to_dict()
        deg = max(e[0] for e in d)
        c = [fmpq(0)] * (deg + 1)
        for e, v in d.items():
            c[e[0]] = v
        return fmpq_poly(c)
    g = to_poly(r1).gcd(to_poly(r2))
    pts = []
    for x0 in rational_roots(g):
        sub = [to_poly_y(f.compose(ctxXY.from_dict({(0, 0): x0}), YY)) for f in (phi, px, py)]
        h = sub[0].gcd(sub[1]).gcd(sub[2])
        for y0 in rational_roots(h):
            pts.append((x0, y0))
    return pts


def to_poly_y(p):
    d = p.to_dict()
    deg = max((e[1] for e in d), default=0)
    c = [fmpq(0)] * (deg + 1)
    for e, v in d.items():
        assert e[0] == 0
        c[e[1]] = v
    return fmpq_poly(c)


def top_part(p):
    """Homogeneous part of degree 2 of a quadric in x, y, as a binary form [c_xx, c_xy, c_yy]."""
    d = p.to_dict()
    return [d.get((2, 0), fmpq(0)), d.get((1, 1), fmpq(0)), d.get((0, 2), fmpq(0))]


def common_zero_at_infinity(polys):
    forms = [top_part(p) for p in polys]
    if all(f[0] == 0 for f in forms):          # the direction (1:0:0)
        return True
    g = None
    for f in forms:
        u = fmpq_poly([f[2], f[1], f[0]])    # value at (t:1:0)
        g = u if g is None else g.gcd(u)
    return g.degree() > 0


def fiber(fa, fb, a0, cn, al, be):
    """Irrational real points of the conic with F_a = al A and F_b = be A (chart z = 1).
    Returns a list of (h, r) with the point x = root of h, y = r(x)."""
    p1 = fa - q_(al) * a0
    p2 = fb - q_(be) * a0
    assert not common_zero_at_infinity([cn, p1, p2])
    z = univ(cn.resultant(p1, "y"), "x").gcd(univ(cn.resultant(p2, "y"), "x"))
    z = z.gcd(univ(p1.resultant(p2, "y"), "x"))
    out = []
    if z.degree() < 1:
        return out
    for h, _ in z.factor()[1]:
        nf = NF(h)
        gg = nf.poly_gcd(ycoeffs(cn), ycoeffs(p1))
        gg = nf.poly_gcd(gg, ycoeffs(p2))
        if len(gg) <= 1:
            continue
        assert len(gg) == 2, "vertical ambiguity"
        r = (-gg[0]) % h
        if h.degree() >= 2 and sturm(h) > 0:
            out.append((h, r))
    return out


def value_mod(num, den, h, r):
    """num/den at the point (x, r(x)) of Q[x]/(h)."""
    nf = NF(h)

    def ev(p):
        acc = fmpq_poly([0])
        for e, P in enumerate(ycoeffs(p)):
            acc = (acc + P * r ** e) % h
        return acc
    return (ev(num) * nf.inv(ev(den))) % h


def conj_poly(f, h):
    """f(x) at the conjugate root tr - x, reduced mod the quadratic h."""
    tr = -h[1] / h[2]
    return f(fmpq_poly([tr, -1])) % h


def readings(cols, H, K):
    """The cone, the scale A and the five reading numerators of a line (x : y : 1)."""
    li = [x, y, ctx.from_dict({(0, 0): 1})]
    cn = primitive_mpoly(form(K, li, li))
    a0 = primitive_mpoly(form(H, li, li))
    F = []
    for c in cols:
        lin = sum((q_(q[k][k] * c[k]) * li[k] for k in R3), ctx.from_dict({}))
        F.append(primitive_mpoly(lin * lin))
    F.append(primitive_mpoly(-form(mm(mm(H, adj3(K)), H), li, li)))
    return cn, a0, F


def disc2(h):
    return fr(h[1]) ** 2 - 4 * fr(h[2]) * fr(h[0])


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def red(z, m):
    z = Fr(z)
    return z.numerator * pow(z.denominator, -1, m) % m


class Ext:
    """Q(s, t) with s^2 = r and t^2 = T0 + T1 s; elements c0 + c1 s + c2 t + c3 s t."""

    def __init__(self, r, T=(Fr(0), Fr(0))):
        self.r, self.T = Fr(r), (Fr(T[0]), Fr(T[1]))

    def sm(self, a, b):           # product in Q(s)
        return (a[0] * b[0] + self.r * a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def mul(self, u, v):
        al, be, ga, de = (u[0], u[1]), (u[2], u[3]), (v[0], v[1]), (v[2], v[3])
        p0 = self.sm(al, ga)
        p1 = self.sm(self.sm(be, de), self.T)
        p2 = self.sm(al, de)
        p3 = self.sm(be, ga)
        return (p0[0] + p1[0], p0[1] + p1[1], p2[0] + p3[0], p2[1] + p3[1])

    def sinv(self, a):
        n = a[0] * a[0] - self.r * a[1] * a[1]
        return (a[0] / n, -a[1] / n)

    def inv(self, u):
        al, be = (u[0], u[1]), (u[2], u[3])
        n = self.sm(al, al)
        bb = self.sm(self.sm(be, be), self.T)
        n = (n[0] - bb[0], n[1] - bb[1])
        ni = self.sinv(n)
        a2, b2 = self.sm(al, ni), self.sm(be, ni)
        return (a2[0], a2[1], -b2[0], -b2[1])


def eadd(u, v):
    return tuple(a + b for a, b in zip(u, v))


def esub(u, v):
    return tuple(a - b for a, b in zip(u, v))


EZ, E1 = (Fr(0),) * 4, (Fr(1), Fr(0), Fr(0), Fr(0))


def pmul(E, p, w):
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in w.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            out[m] = eadd(out.get(m, EZ), E.mul(c1, c2))
    return {m: c for m, c in out.items() if any(c)}


def padd(p, w, sign=1):
    out = dict(p)
    for m, c in w.items():
        out[m] = eadd(out.get(m, EZ), c) if sign == 1 else esub(out.get(m, EZ), c)
    return {m: c for m, c in out.items() if any(c)}


def emat_inv3(E, m):
    """Inverse of a 3 x 3 matrix over Ext by the adjugate."""
    c = lambda i, j: esub(E.mul(m[(i + 1) % 3][(j + 1) % 3], m[(i + 2) % 3][(j + 2) % 3]),
                          E.mul(m[(i + 1) % 3][(j + 2) % 3], m[(i + 2) % 3][(j + 1) % 3]))
    adj = [[c(j, i) for j in R3] for i in R3]
    d = EZ
    for k in R3:
        d = eadd(d, E.mul(m[0][k], adj[k][0]))
    di = E.inv(d)
    return [[E.mul(adj[i][j], di) for j in R3] for i in R3]


def zcoeffs(p):
    cs = [{}, {}, {}]
    for (i, j, k), c in p.items():
        cs[k][(i, j, 0)] = c
    return cs


def poly_rational_parts(p, nb):
    """Split a polynomial in X, Y over Ext into nb rational polynomials (basis 1, s, t, st)."""
    parts = []
    for comp in range(4):
        if nb == 2 and comp in (1, 3):
            continue
        d = {m: c[comp] for m, c in p.items() if c[comp] != 0}
        parts.append(d)
    return parts


def to_mpoly(d):
    return ctxXY.from_dict({(m[0], m[1]): q_(c) for m, c in d.items()})


def unread_case(i, j, r, sa, sb, pick):
    """True if no completing column has rational readings against both anchors of pick."""
    k, l = [t for t in range(4) if t not in (i, j)]
    o = [i, j, k, l]
    nb = 2 if r == 1 else 4
    S = (Fr(1), Fr(0)) if r == 1 else (Fr(0), Fr(1))   # the scale sqrt(r)
    E0 = Ext(r)
    def ent(a, b, sign):
        g = G[o[a]][o[b]] * sign
        return (S[0] * g, S[1] * g)
    a_, b_ = ent(0, 2, 1), ent(0, 3, sa)
    c_, d_ = ent(1, 2, 1), ent(1, 3, sb)
    f_ = ent(2, 3, 1)
    sm = E0.sm
    one = (Fr(1), Fr(0))
    def lin(*terms):
        out = (Fr(0), Fr(0))
        for coef, val in terms:
            out = (out[0] + coef * val[0], out[1] + coef * val[1])
        return out
    ff = sm(f_, f_)
    A_ = lin((1, one), (-1, ff), (-1, sm(a_, a_)), (-1, sm(b_, b_)), (2, sm(sm(a_, b_), f_)))
    B_ = lin((1, one), (-1, ff), (-1, sm(c_, c_)), (-1, sm(d_, d_)), (2, sm(sm(c_, d_), f_)))
    T = sm(A_, B_)
    # t is not in Q(s): the norm of T to Q is not a rational square
    normT = T[0] * T[0] - E0.r * T[1] * T[1] if r != 1 else T[0]
    field_ok = not is_square(normT) if r != 1 else not is_square(T[0])
    E = Ext(r, T)
    num = lin((1, sm(a_, c_)), (1, sm(b_, d_)), (-1, sm(f_, lin((1, sm(a_, d_)), (1, sm(b_, c_))))))
    den = E0.sinv(lin((1, one), (-1, ff)))
    x12 = E.mul((num[0], num[1], Fr(1), Fr(0)), (den[0], den[1], Fr(0), Fr(0)))
    def emb(z):
        return (z[0], z[1], Fr(0), Fr(0))
    M = [[E1 if a == b else None for b in range(4)] for a in range(4)]
    M[0][1] = M[1][0] = x12
    for (a, b), val in (((0, 2), a_), ((0, 3), b_), ((1, 2), c_), ((1, 3), d_), ((2, 3), f_)):
        M[a][b] = M[b][a] = emb(val)
    ffp = elimination(E, M, pick)
    prim = [to_mpoly(d) for d in poly_rational_parts(ffp, nb)]
    prim = [p for p in prim if not p.is_zero()]
    pr = None
    for p in prim[1:]:
        rr = prim[0].resultant(p, "Y")
        if not rr.is_zero():
            up = univ_X(rr)
            pr = up if pr is None else pr.gcd(up)
            if pr.degree() == 0:
                break
    if pr is None:
        raise AssertionError("dependent")
    for x0 in rational_roots(pr):
        common = None
        for p in prim:
            up = to_poly_y(p.compose(ctxXY.from_dict({(0, 0): x0}), YY))
            common = up if common is None else common.gcd(up)
        if common.is_zero():
            raise AssertionError("line")
        if rational_roots(common):
            return False, field_ok
    return True, field_ok


def elimination(E, M, pick):
    """A(X, Y)^2 - X Y B(X, Y)^2 for a unit column with inner products x, y with the anchors
    of pick (X = x^2, Y = y^2), from the resultant in the third inner product z."""
    p0 = list(pick) + [t for t in range(4) if t not in pick]
    Gm = [[M[p0[a]][p0[b]] for b in range(4)] for a in range(4)]
    Rr = Gm[:3]
    qm = emat_inv3(E, [row[:3] for row in Rr])
    G3 = [row[:3] for row in Rr]
    # the fourth anchor is a unit vector in the span of the first three: the Gram rank is three
    last = [Rr[a][3] for a in R3]
    norm = EZ
    for a in R3:
        for b in R3:
            norm = eadd(norm, E.mul(E.mul(last[a], qm[a][b]), last[b]))
    assert norm == E1, "Gram matrix of rank four"
    Dm = [[esub(tuple(Fr(7, 3) * c for c in G3[a][b]),
                 eadd(eadd(eadd(E.mul(Rr[a][0], Rr[b][0]), E.mul(Rr[a][1], Rr[b][1])),
                           E.mul(Rr[a][2], Rr[b][2])), E.mul(Rr[a][3], Rr[b][3])))
           for b in R3] for a in R3]
    Hm = emat_inv3(E, Dm)
    Km = [[esub(qm[a][b], Hm[a][b]) for b in R3] for a in R3]
    P = zcoeffs(sym_form(E, Km, None))
    Q = zcoeffs(padd(sym_form(E, qm, None), {(0, 0, 0): E1}, -1))
    t1 = padd(pmul(E, P[2], Q[0]), pmul(E, P[0], Q[2]), -1)
    t2 = padd(pmul(E, P[2], Q[1]), pmul(E, P[1], Q[2]), -1)
    t3 = padd(pmul(E, P[1], Q[0]), pmul(E, P[0], Q[1]), -1)
    res = padd(pmul(E, t1, t1), pmul(E, t2, t3), -1)
    uu, vv = {}, {}
    for (i0, j0, _), cf in res.items():
        if i0 % 2 != j0 % 2:
            raise AssertionError("parity")
        if i0 % 2:
            vv[((i0 - 1) // 2, (j0 - 1) // 2)] = cf
        else:
            uu[(i0 // 2, j0 // 2)] = cf
    return padd(pmul(E, uu, uu), pmul(E, {(1, 1): E1}, pmul(E, vv, vv)), -1)


def univ_X(p):
    d = p.to_dict()
    deg = max(e[0] for e in d)
    c = [fmpq(0)] * (deg + 1)
    for e, v in d.items():
        assert e[1] == 0
        c[e[0]] = v
    return fmpq_poly(c)


def sym_form(E, M, _):
    out = {}
    for r_ in R3:
        for s_ in R3:
            mon = [0, 0, 0]
            mon[r_] += 1
            mon[s_] += 1
            out[tuple(mon)] = eadd(out.get(tuple(mon), EZ), M[r_][s_])
    return {m: c for m, c in out.items() if any(c)}


print("# 0. rank at least three")
res17 = []
for om in PAIRS:
    tris = [t for t in combinations(range(4), 3) if not set(om) <= set(t)]
    UW = []
    for t in tris:
        es = list(combinations(t, 2))
        UW.append((sum(AV[ed] ** 2 for ed in es), AV[es[0]] * AV[es[1]] * AV[es[2]]))
    f1 = fmpz_poly([1, 0, -UW[0][0], 2 * UW[0][1]])
    res17.append(tuple(int(f1.resultant(fmpz_poly([1, 0, -UW[1][0], 2 * sg * UW[1][1]]))) % 17
                       for sg in (1, -1)))
check.eq("resultants of the two triangle determinants modulo 17, omissions 12, ..., 34", res17,
         [(7, 8), (15, 10), (1, 14), (1, 13), (11, 15), (5, 7)])

print("# 2. rational unread entry: lines with two rational readings")
CONFIGS = [("original", [col(t) for t in range(4)])]
for (i, j) in PAIRS:
    if (i, j) != (0, 1):
        CONFIGS.append(("reflection %d%d" % (i + 1, j + 1), reflected(j, i)))
EXPECTED = {"original": [(0, 3), (1, 3), (2, 3)],
            "reflection 13": [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
            "reflection 23": [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
            "reflection 14": [(0, 3), (1, 3), (2, 3)],
            "reflection 24": [(0, 3), (1, 3), (2, 3)],
            "reflection 34": [(0, 3), (1, 3), (2, 3)]}
CONE = {}
for name, cols in CONFIGS:
    D, H, K = residual(cols)
    minors = [D[0][0], D[0][0] * D[1][1] - D[0][1] * D[1][0], det(D)]
    cn, a0, F = readings(cols, H, K)
    CONE[name] = (cols, D, H, K, cn, a0, F)
    found, ok_quartic = [], True
    for a, b in combinations(range(5), 2):
        phi, nul = plane_quartic(F[a], F[b], a0, cn)
        ok_quartic = ok_quartic and nul == 1 and phi.total_degree() == 4
        for al, be in rational_singular_points(phi):
            for h, r in fiber(F[a], F[b], a0, cn, al, be):
                found.append(((a, b), h, r))
    pairs_found = sorted(set(p for p, _, _ in found))
    check("%s: D is positive definite, det K != 0 (the cone is smooth), and for each of the ten pairs "
          "of readings the image of the cone is a plane quartic (a one-dimensional space of quartic "
          "relations)" % name, all(m > 0 for m in minors) and det(K) != 0 and ok_quartic)
    masks = [[m for m in range(5) if value_mod(F[m], a0, h, r).degree() <= 0] for _, h, r in found]
    check("%s: real irrational lines with two rational readings occur for the pairs %s, each one "
          "conjugate pair over a real quadratic field, with no third rational reading"
          % (name, [(a + 1, b + 1) for a, b in pairs_found]),
          pairs_found == EXPECTED[name] and len(found) == len(pairs_found)
          and all(h.degree() == 2 and sturm(h) == 2 for _, h, _ in found)
          and all(mk == list(p) for mk, (p, _, _) in zip(masks, found)))
    ds = [disc2(h) for _, h, _ in found]
    distinct = all(d > 0 and not is_square(d) for d in ds) and all(
        not is_square(ds[s] * ds[t]) for s in range(len(found)) for t in range(s + 1, len(found)))
    horth = []
    for _, h, r in found:
        xb = conj_poly(X1, h)
        rb = conj_poly(r, h)
        l1 = [X1 % h, r, fmpq_poly([1])]
        l2 = [xb, rb, fmpq_poly([1])]
        val = sum((q_(H[s][t]) * l1[s] * l2[t] for s in R3 for t in R3), fmpq_poly([0])) % h
        horth.append(val)
    check("%s: the real quadratic fields of these lines are pairwise distinct and no line is "
          "H-orthogonal to its conjugate" % name,
          distinct and all(v.degree() <= 0 and v != 0 for v in horth))

# reflection 13 with a rational line
cols, D, H, K, cn, a0, F = CONE["reflection 13"]
u = [21331951022670707, 790021568945986, 365148551136577]
den = 1
for row in K:
    for z in row:
        den = den * z.denominator // gcd(den, z.denominator)
Ki = [[int(z * den) for z in row] for row in K]
gk = 0
for row in Ki:
    for z in row:
        gk = gcd(gk, z)
Ki = [[z // gk for z in row] for row in Ki]
check("reflection 13: u = (21331951022670707, 790021568945986, 365148551136577) lies on the cone",
      sum(Ki[r][s] * u[r] * u[s] for r in R3 for s in R3) == 0)
bq = [X1, fmpq_poly([1]), fmpq_poly([0])]
ukb = sum(u[r] * Ki[r][s] * bq[s] for r in R3 for s in R3)
bkb = sum(Ki[r][s] * bq[r] * bq[s] for r in R3 for s in R3)
L = [2 * ukb * bq[r] - bkb * u[r] for r in R3]
Lq = lambda M, a, b: sum((q_(M[r][s]) * a[r] * b[s] for r in R3 for s in R3), fmpq_poly([0]))
AL = Lq(H, L, L)
DK = mm(D, K)
dets, degs_ok = [], True
for t in range(5):
    if t < 4:
        zz = [fmpq_poly([q_(v)]) for v in mv(mm(D, q), cols[t])]
        want = 6
    else:
        Dq = mm(D, q)
        zz = [sum((q_(Dq[r][s]) * L[s] for s in R3), fmpq_poly([0])) for r in R3]
        want = 10
    lhz = sum((q_(H[r][s]) * L[r] * zz[s] for r in R3 for s in R3), fmpq_poly([0]))
    beta = [AL * zz[r] - lhz * L[r] for r in R3]
    kb = [sum((q_(DK[r][s]) * beta[s] for s in R3), fmpq_poly([0])) for r in R3]
    m3 = [L, zz, kb]
    dd = (m3[0][0] * (m3[1][1] * m3[2][2] - m3[1][2] * m3[2][1])
          - m3[0][1] * (m3[1][0] * m3[2][2] - m3[1][2] * m3[2][0])
          + m3[0][2] * (m3[1][0] * m3[2][1] - m3[1][1] * m3[2][0]))
    dets.append(dd)
    degs_ok = degs_ok and dd.degree() == want
check("reflection 13, rational line l(t): the five conditions for equal readings at the two other "
      "lines are binary forms of degrees %s with nonzero leading coefficient and no rational root"
      % [d.degree() for d in dets], degs_ok and all(not rational_roots(d) for d in dets))

print("# 3. irrational unread entry")
# non-vacuity: on the original anchors the elimination polynomial vanishes at the two
# rational readings of the unit column along the rational line L e
Eq = Ext(1)
Mo = [[(G[a][b], Fr(0), Fr(0), Fr(0)) for b in range(4)] for a in range(4)]
lv = mv(Rm, e)
Al = sum(z * w for z, w in zip(e, e))
rd = [qdot(col(t), lv) ** 2 / Al for t in range(4)]
ok_nv = True
for pick in combinations(range(4), 2):
    poly = elimination(Eq, Mo, pick)
    val = sum((c[0] * rd[pick[0]] ** m[0] * rd[pick[1]] ** m[1] for m, c in poly.items()), Fr(0))
    ok_nv = ok_nv and val == 0 and len(poly) > 0
check("non-vacuity: for the original anchors the elimination polynomial of each pair of anchors "
      "vanishes at the readings of the rational line L e", ok_nv)

for (i, j) in PAIRS:
    n_ok = n_field = n = 0
    for r in SCALES:
        for sa, sb in product((1, -1), repeat=2):
            if r == 1 and sa == 1 and sb == 1:
                continue
            for pick in combinations(range(4), 2):
                ok, fok = unread_case(i, j, r, sa, sb, pick)
                n += 1
                n_ok += ok
                n_field += fok
    check("deletion %d%d: on all 15 branches with an irrational unread entry the field Q(s, t) has "
          "degree 4 (2 for r = 1), and for all 6 pairs of anchors no completing column has rational "
          "readings against both (%d cases)" % (i + 1, j + 1, n), n == 90 and n_ok == 90 and n_field == 90)

print("# 4. eight slots")
p8, c0, f8 = Fr(3, 8), Fr(97, 195), Fr(15, 64)
hv = lambda v: f8 * v * v - c0 * (1 - 2 * p8) * v + (1 - 2 * c0)
disc8 = (c0 * (1 - 2 * p8)) ** 2 - 4 * f8 * (1 - 2 * c0)
check("gap equation f v^2 - c(1-2p) v + 1 - 2c: discriminant 1621 (2/780)^2, both roots positive, "
      "h(0) = 1/195 > 0 > h(1/16) = -1841/1064960, so the smaller root is below 1/16",
      disc8 == 1621 * Fr(2, 780) ** 2 and (1 - 2 * c0) / f8 > 0 and c0 * (1 - 2 * p8) / f8 > 0
      and hv(Fr(0)) == Fr(1, 195) and hv(Fr(1, 16)) == Fr(-1841, 1064960))
bound = p8 * p8 * Fr(1, 16) ** 2 / 8
Y13 = Fr(3, 4753) * Fr(5266, 7884) ** 2
Y23 = Fr(3, 4753) * Fr(5514, 7884) ** 2
check("k_- < p^2 (1/16)^2 / 8 = 9/131072, while Y_13 = %s and Y_23 = %s exceed it" % (Y13, Y23),
      bound == Fr(9, 131072) and Y13 == Fr(6932689, 24619532364) and Y13 > bound and Y23 > bound)
# w = 1/v: (1-2c) w^2 - c(1-2p) w + f = 0
trw, nw = c0 * (1 - 2 * p8) / (1 - 2 * c0), f8 / (1 - 2 * c0)
Nw2f = nw * nw + f8 * (trw * trw - 2 * nw) + f8 * f8
Nlam = p8 ** 4 / (64 * Nw2f)
check("1/v has trace 97/4 and norm 2925/64; N(1/v^2 + 15/64) = 15 (97/8)^2, so N(lambda) for "
      "lambda = p^2 v^2 / [8(1 + f v^2)] = p^2 / [8(w^2 + f)] lies in the square class 15",
      trw == Fr(97, 4) and nw == Fr(2925, 64) and Nw2f == 15 * Fr(97, 8) ** 2
      and is_square(Nlam / 15) and not is_square(Nlam))
# v^2 irrational: v = (alpha + beta sqrt1621), alpha, beta nonzero
check("v = [c(1-2p) +- sqrt(disc)]/(2f) with c(1-2p) != 0 and disc not a rational square, so v^2 is "
      "irrational and so is the diagonal probability 1/[8(1 + f v^2)]",
      c0 * (1 - 2 * p8) != 0 and not is_square(disc8))

# the omitted entry: (Dz - H)^2 = F
ctx6 = fmpq_mpoly_ctx.get(("a", "b", "c", "d", "t", "z"), "lex")
a6, b6, c6, d6, t6, z6 = ctx6.gens()
o6 = ctx6.from_dict({(0,) * 6: 1})
M6 = [[o6, z6, a6, b6], [z6, o6, c6, d6], [a6, c6, o6, t6], [b6, d6, t6, o6]]


def det4(m):
    s_ = ctx6.from_dict({})
    for j_ in range(4):
        minor = [row[:j_] + row[j_ + 1:] for row in m[1:]]
        d3 = (minor[0][0] * (minor[1][1] * minor[2][2] - minor[1][2] * minor[2][1])
              - minor[0][1] * (minor[1][0] * minor[2][2] - minor[1][2] * minor[2][0])
              + minor[0][2] * (minor[1][0] * minor[2][1] - minor[1][1] * minor[2][0]))
        s_ = s_ + (m[0][j_] * d3 if j_ % 2 == 0 else -m[0][j_] * d3)
    return s_


D6 = 1 - t6 * t6
H6 = a6 * c6 + b6 * d6 - t6 * (a6 * d6 + b6 * c6)
F6 = (D6 - a6 * a6 - b6 * b6 + 2 * t6 * a6 * b6) * (D6 - c6 * c6 - d6 * d6 + 2 * t6 * c6 * d6)
check("the 4 x 4 unit Gram determinant equals -[(Dz - H)^2 - F]/D with D = 1 - t^2",
      det4(M6) * D6 == -((D6 * z6 - H6) ** 2 - F6))


table, union = [], [0] * 6
for ell, v0, s0 in ((11, 6, 3), (31, 7, 11), (31, 7, 20)):
    pp, cc = red(p8, ell), red(c0, ell)
    ff = pp * (1 - pp) % ell
    okr = (ff * v0 * v0 - cc * (1 - 2 * pp) * v0 + 1 - 2 * cc) % ell == 0 \
        and (2 * ff * v0 - cc * (1 - 2 * pp)) % ell != 0 and (2 * s0) % ell != 0
    lam = pp * pp * v0 * v0 * pow(8 * (1 + ff * v0 * v0), -1, ell) % ell
    okr = okr and (4753 * 7884 ** 2 * lam * s0 * s0 - 3) % ell == 0
    row = []
    for idx, om in enumerate(PAIRS):
        i_, j_ = om
        k_, l_ = [t for t in range(4) if t not in om]
        def gterms(sv, signs):
            E_ = lambda u_, w_: sv * AV[tuple(sorted((u_, w_)))] % ell
            a_, b_ = E_(i_, k_), signs[0] * E_(i_, l_)
            c_, d_ = E_(j_, k_), signs[1] * E_(j_, l_)
            t_ = E_(k_, l_)
            Dd = (1 - t_ * t_) % ell
            Hh = (a_ * c_ + b_ * d_ - t_ * (a_ * d_ + b_ * c_)) % ell
            Ff = (Dd - a_ * a_ - b_ * b_ + 2 * t_ * a_ * b_) * (Dd - c_ * c_ - d_ * d_ + 2 * t_ * c_ * d_) % ell
            return Dd, Hh, Ff
        mask = 0
        for bit, signs in enumerate(product((1, -1), repeat=2)):
            D0_, H0_, F0_ = gterms(s0, signs)
            if D0_ and H0_ and pow(F0_, (ell - 1) // 2, ell) == ell - 1:
                mask |= 1 << bit
        union[idx] |= mask
        row.append(format(mask, "x"))
    table.append((okr, row))
check("the three residue embeddings (11,6,3), (31,7,11), (31,7,20) are simple roots of "
      "the gap equation and of s^2 = 3/(4753 7884^2 lambda)", all(ok for ok, _ in table))
check.eq("masks at 11, 31, 31 of sign pairs with DH a unit and F a nonsquare",
         [r for _, r in table], [["f", "0", "3", "c", "c", "2"], ["9", "a", "5", "5", "a", "f"],
                                     ["9", "5", "a", "a", "5", "f"]])
check("every column of the masks has union f, so z^2 is not in K = Q(sqrt 1621) for every omitted "
      "edge and every sign pattern", union == [15] * 6)

print("# 5. the table attaining twenty")
D0 = residual([col(t) for t in range(4)])[0]
RqR = mm(mm([list(r) for r in zip(*Rm)], q), Rm)
K0 = [[int(3942 * (RqR[r][s] - (r == s))) for s in R3] for r in R3]
check("L L^T = (7/3) q^-1 - C C^T for the matrix L of the page, K = 3942 (L^T q L - I) is "
      "integral of trace zero, e^T K e = 0 and -e^T adj(K) e = 497238132889",
      mm(Rm, [list(r) for r in zip(*Rm)]) == D0 and all(3942 * (RqR[r][s] - (r == s)) == K0[r][s]
                                                        for r in R3 for s in R3)
      and sum(K0[r][r] for r in R3) == 0 and sum(K0[r][s] * e[r] * e[s] for r in R3 for s in R3) == 0
      and -sum(adj3(K0)[r][s] * e[r] * e[s] for r in R3 for s in R3) == 497238132889)


ee = sum(t * t for t in e)
vals = []
for v in [col(t) for t in range(4)] + [mv(Rm, e)]:
    a = [7884 * z for z in mv([list(r) for r in zip(*Rm)], [q[k][k] * v[k] for k in R3])]
    ae = sum(s * t for s, t in zip(a, e))
    b = [ee * a[k] - ae * e[k] for k in R3]
    dv = det3(e, b, mv(K0, b))
    vals.append(int(dv) % 59 if Fr(dv).denominator == 1 else None)
check.eq("det(e, b, Kb) mod 59 for the four anchors and Le", vals, [8, 56, 21, 22, 44])

print("# 6. varying retention")
p7 = Fr(3, 7)


def fam(v):
    """c(v), the other root v' and the four candidate coefficients k(v,0), k(v,1), k(v',0), k(v',1)."""
    B = p7 * (1 - p7) * v * v
    c = (1 + B) / (2 + (1 - 2 * p7) * v)
    v2 = c * (1 - 2 * p7) / (p7 * (1 - p7)) - v
    def k(w, e_):
        Bw = p7 * (1 - p7) * w * w
        return (p7 * w) ** 2 / ((7 + e_ * (1 + Bw)) * (1 + Bw))
    return c, v2, [k(v, 0), k(v, 1), k(v2, 0), k(v2, 1)]


c45, v45, k45 = fam(Fr(7, 45))
check("at v = 7/45: c = 97/195, the other root is 7/52 and the spectral ratios k(v,0)/k are "
      "1, 772/675, 4/3, 773/507", c45 == Fr(97, 195) and v45 == Fr(7, 52)
      and [k45[0] / kk for kk in k45] == SCALES)


def fam_mod(v0, P):
    """The same quantities modulo P for v congruent to v0 (None if a denominator vanishes)."""
    try:
        pi = red(p7, P)
        B = pi * (1 - pi) * v0 * v0 % P
        c = (1 + B) * pow((2 + (1 - 2 * pi) * v0) % P, -1, P) % P
        v2 = (c * (1 - 2 * pi) * pow(pi * (1 - pi), -1, P) - v0) % P
        def k(w, e_):
            Bw = pi * (1 - pi) * w * w % P
            return (pi * w) ** 2 * pow((7 + e_ * (1 + Bw)) * (1 + Bw) % P, -1, P) % P
        return c, v2, [k(v0, 0), k(v0, 1), k(v2, 0), k(v2, 1)]
    except ValueError:
        return None


def nonsq(a, P):
    a %= P
    return a != 0 and pow(a, (P - 1) // 2, P) == P - 1


ratios11 = [Fr(1, 8), Fr(1, 7), Fr(1, 5), Fr(1, 4), Fr(2, 7), Fr(1, 3), Fr(2, 5)]
ratios67 = [Fr(1, 6), Fr(3, 8)]
cm11, v211, k11 = fam_mod(7, 11)
cm67, v267, k67 = fam_mod(21, 67)


def delta_mod(r, c, P):
    rr = red(r, P)
    return (c * c * (1 - 2 * rr) ** 2 + 4 * rr * (1 - rr) * (2 * c - 1)) % P


d11 = [delta_mod(r, cm11, 11) for r in ratios11]
d67 = [delta_mod(r, cm67, 67) for r in ratios67]
check("for v = 7 mod 11 and v = 21 mod 67: Delta_r is a nonsquare (%s mod 11, %s mod 67) for every "
      "upper ratio r = k/m < 1/2 with m <= 8 other than 3/7" % (d11, d67),
      d11 == [2, 7, 8, 8, 2, 7, 2] and d67 == [5, 8] and all(nonsq(z, 11) for z in d11)
      and all(nonsq(z, 67) for z in d67)
      and sorted(set(ratios11 + ratios67 + [Fr(3, 7)])) ==
      sorted(set(Fr(kk, m) for m in range(2, 9) for kk in range(1, m) if Fr(kk, m) < Fr(1, 2))))
cvar = fmpq_poly([0, 1])
disc_c = (cvar / 7) ** 2 - 4 * fmpq(12, 49) * (1 - 2 * cvar)
check("c(v) = 1/2 at v = 0 and v = 7/24 and below 1/2 in between (sampled); the equation c(v) = c, "
      "that is (12/49) v^2 - (c/7) v + 1 - 2c = 0, has discriminant (c^2 + 96c - 48)/49 = "
      "((c + 48)^2 - 3 * 28^2)/49, so the least value of c on (0, 7/24) is 28 sqrt(3) - 48, taken at "
      "the double root v = 7c/24",
      fam(Fr(0))[0] == Fr(1, 2) and fam(Fr(7, 24))[0] == Fr(1, 2)
      and all(fam(Fr(n, 480))[0] < Fr(1, 2) for n in range(1, 140))
      and disc_c * 49 == fmpq_poly([-48, 96, 1]) and 48 * 48 - 3 * 28 * 28 == -48)
same = []
for P in (17, 19, 137):
    v0 = red(Fr(7, 45), P)
    fm = fam_mod(v0, P)
    same.append(fm is not None and [fm[2][0] * pow(kk, -1, P) % P for kk in fm[2]]
                == [red(s, P) for s in SCALES])
check("for v = 7/45 modulo 17, 19, 137 (residues %s) the four spectral ratios reduce to those of "
      "v = 7/45" % [red(Fr(7, 45), P) for P in (17, 19, 137)],
      all(same) and [red(Fr(7, 45), P) for P in (17, 19, 137)] == [13, 1, 58])


def missing_square_poly(i, j, r, su, sv):
    """f(z) = Res_x(Res_y(D, y^2 - r), x^2 - z) (Res_x(D(x, 1), x^2 - z) for r = 1), where D is
    the unit Gram determinant with x on the deleted edge and y g on the others; not rescaled."""
    k, l = [t for t in range(4) if t not in (i, j)]
    per = [i, j, k, l]
    ctx2 = fmpq_mpoly_ctx.get(("x", "y"), "lex")
    xx, yy = ctx2.gens()
    one = ctx2.from_dict({(0, 0): 1})
    M = [[one if a == b else None for b in range(4)] for a in range(4)]
    for a in range(4):
        for b in range(a + 1, 4):
            if (a, b) == (0, 1):
                ent = xx
            else:
                sg = su if (a, b) == (0, 3) else sv if (a, b) == (1, 3) else 1
                ent = yy * q_(G[per[a]][per[b]] * sg)
            M[a][b] = M[b][a] = ent
    def detm(m):
        if len(m) == 1:
            return m[0][0]
        out = ctx2.from_dict({})
        for c_ in range(len(m)):
            t_ = m[0][c_] * detm([row[:c_] + row[c_ + 1:] for row in m[1:]])
            out = out + t_ if c_ % 2 == 0 else out - t_
        return out
    Dxy = detm(M)
    ev, od = [fmpq(0)] * 5, [fmpq(0)] * 5
    for (ex, ey), cf in Dxy.to_dict().items():
        w_ = cf * q_(r) ** (ey // 2)
        if ey % 2 == 0:
            ev[ex] += w_
        else:
            od[ex] += w_
    Ep, Op = fmpq_poly(ev), fmpq_poly(od)
    g_ = Ep + Op if r == 1 else Ep * Ep - q_(r) * Op * Op
    ge, go = fmpq_poly(g_.coeffs()[0::2]), fmpq_poly(g_.coeffs()[1::2])
    return ge * ge - X1 * go * go


def transfers(f, P):
    """f has P-integral coefficients, a unit leading coefficient and no root modulo P."""
    co = [fr(c) for c in f.coeffs()]
    if any(c.denominator % P == 0 for c in co) or red(co[-1], P) == 0:
        return False
    return all(sum(red(c, P) * pow(t, e_, P) for e_, c in enumerate(co)) % P for t in range(P))


ok_tr = True
for (i, j) in PAIRS:
    for r in SCALES:
        for su, sv in product((1, -1), repeat=2):
            if r == 1 and su == 1 and sv == 1:
                continue
            f = missing_square_poly(i, j, r, su, sv)
            ok_tr = ok_tr and f.degree() == (2 if r == 1 else 4) and any(transfers(f, P) for P in (17, 19, 137))
check("for each deletion and each of the 15 branches other than the original one, the missing-square "
      "polynomial f (not rescaled) is integral with a unit leading coefficient and has no root "
      "modulo one of 17, 19, 137; this persists for every v = 7/45 modulo 17, 19, 137", ok_tr)

check.finish()
