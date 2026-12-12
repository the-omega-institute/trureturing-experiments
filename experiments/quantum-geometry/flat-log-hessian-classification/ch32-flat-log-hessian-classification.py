#!/usr/bin/env python3
"""Exact survey of logarithmic Hessian metrics g = -Hess log N of homogeneous forms.

Flatness test.  Put G = -Hess log N and T = -D^3 log N at a point.  The metric g is
flat on an open set exactly when

    T_i adj(G) T_j = T_j adj(G) T_i        for all i, j, at every point.

For a family that depends polynomially on a parameter the entries of both sides are
polynomials in the parameter.  The monic gcd of all entries over a few rational
points vanishes at every parameter value for which the metric is flat.

The claims proved by a run are the non-flat ones: a nonzero commutator at one point
excludes flatness.  The forms reported as flat are covered by proofs in the README.

Sections
  A  ternary cubics
  B  exponent families  N = F_1^(w_1(mu)) ... F_k^(w_k(mu))  in three variables
  C  line arrangements with weights constant on orbits
  D  arrangements defined over quadratic fields
  E  four variables
  F  limit of Totaro's ratio at a component
  G  norm forms of etale algebras
  H  the residue condition at each line of a weighted line arrangement

Standard library only; all arithmetic is exact.
"""
from fractions import Fraction as Fr
import sys

# ---------------------------------------------------------------- multivariate polynomials
# a polynomial is a dict {exponent tuple: rational coefficient}

def padd(p, q, c=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + c * v
    return {k: v for k, v in r.items() if v != 0}


def pscale(p, c):
    return {k: v * c for k, v in p.items()} if c != 0 else {}


def pmul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def pprod(*ps):
    r = ps[0]
    for p in ps[1:]:
        r = pmul(r, p)
    return r


def ppow(p, k):
    r = {tuple([0] * len(next(iter(p)))): Fr(1)}
    for _ in range(k):
        r = pmul(r, p)
    return r


def pdiff(p, i):
    r = {}
    for k, v in p.items():
        if k[i]:
            kk = list(k)
            kk[i] -= 1
            r[tuple(kk)] = v * k[i]
    return r


def npow(x, e):
    r = 1
    for _ in range(e):
        r = r * x
    return r


def peval(p, pt):
    total = 0
    for mon, c in p.items():
        term = c
        for x, e in zip(pt, mon):
            if e:
                term = term * npow(x, e)
        total = total + term
    return total


def degree(p):
    return max(sum(k) for k in p)


def variables(n):
    return [{tuple(1 if j == i else 0 for j in range(n)): Fr(1)} for i in range(n)]


def linear(*coeffs):
    n = len(coeffs)
    return {tuple(1 if j == i else 0 for j in range(n)): Fr(c) for i, c in enumerate(coeffs) if c != 0}


# ---------------------------------------------------------------- univariate polynomials
# a polynomial in the parameter is a list of rationals, low degree first

def utrim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def uadd(a, b):
    if len(a) < len(b):
        a, b = b, a
    r = list(a)
    for i, v in enumerate(b):
        r[i] = r[i] + v
    return utrim(r)


def uscale(a, c):
    return utrim([v * c for v in a])


def usub(a, b):
    return uadd(a, uscale(b, -1))


def umul(a, b):
    if not a or not b:
        return []
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u == 0:
            continue
        for j, v in enumerate(b):
            r[i + j] += u * v
    return utrim(r)


def udivmod(a, b):
    a = list(a)
    q = [Fr(0)] * max(1, len(a) - len(b) + 1)
    while a and len(a) >= len(b):
        c = a[-1] / b[-1]
        s = len(a) - len(b)
        q[s] = c
        for i, v in enumerate(b):
            a[s + i] -= c * v
        a = utrim(a)
    return utrim(q), a


def umonic(a):
    return uscale(a, 1 / a[-1]) if a else []


def ugcd(a, b):
    a, b = utrim(a), utrim(b)
    while b:
        a, b = b, udivmod(a, b)[1]
    return umonic(a)


def ueval(p, x):
    r = Fr(0)
    for c in reversed(p):
        r = r * x + c
    return r


def udet(m):
    n = len(m)
    if n == 1:
        return m[0][0]
    if n == 2:
        return usub(umul(m[0][0], m[1][1]), umul(m[0][1], m[1][0]))
    r = []
    for j in range(n):
        if not m[0][j]:
            continue
        t = umul(m[0][j], udet([row[:j] + row[j + 1:] for row in m[1:]]))
        r = uadd(r, t) if j % 2 == 0 else usub(r, t)
    return r


def uadj(m):
    n = len(m)
    a = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            c = udet([row[:j] + row[j + 1:] for k, row in enumerate(m) if k != i])
            a[j][i] = c if (i + j) % 2 == 0 else uscale(c, -1)
    return a


def rational_roots(g):
    """Rational roots p/q with |p| <= 60, q <= 12, with multiplicities; returns (roots, cofactor)."""
    cur = list(g)
    found = []
    for r in sorted({Fr(p, q) for q in range(1, 13) for p in range(-60, 61)}):
        m = 0
        while len(cur) > 1 and ueval(cur, r) == 0:
            cur = udivmod(cur, [-r, Fr(1)])[0]
            m += 1
        if m:
            found.append((r, m))
    return found, umonic(cur)


# ---------------------------------------------------------------- the flatness test

class Jet:
    """A polynomial with its first three derivatives."""

    def __init__(self, p):
        n = len(next(iter(p)))
        self.n = n
        self.p = p
        self.d1 = [pdiff(p, i) for i in range(n)]
        self.d2 = [[pdiff(self.d1[i], j) for j in range(n)] for i in range(n)]
        self.d3 = [[[pdiff(self.d2[i][j], k) for k in range(n)] for j in range(n)] for i in range(n)]

    def at(self, pt):
        n = self.n
        return (peval(self.p, pt), [peval(q, pt) for q in self.d1],
                [[peval(self.d2[i][j], pt) for j in range(n)] for i in range(n)],
                [[[peval(self.d3[i][j][k], pt) for k in range(n)] for j in range(n)] for i in range(n)])


def log_tensors(jet, n):
    """G = -Hess log F and T = -D^3 log F from the jet of F at a point."""
    f, f1, f2, f3 = jet
    g = [[-f2[a][b] / f + f1[a] * f1[b] / f**2 for b in range(n)] for a in range(n)]
    t = [[[-f3[a][b][c] / f + (f2[a][b] * f1[c] + f2[a][c] * f1[b] + f2[b][c] * f1[a]) / f**2
           - 2 * f1[a] * f1[b] * f1[c] / f**3 for c in range(n)] for b in range(n)] for a in range(n)]
    return g, t


def weight_poly(w):
    return utrim([Fr(c) for c in w]) if isinstance(w, (list, tuple)) else utrim([Fr(w)])


MU = [0, 1]


def family(factors):
    """Tensors of N = prod F_k^(w_k), w_k a number or a coefficient list in the parameter."""
    data = [(Jet(p), weight_poly(w)) for p, w in factors]
    n = data[0][0].n

    def at(pt):
        g = [[[] for _ in range(n)] for _ in range(n)]
        t = [[[[] for _ in range(n)] for _ in range(n)] for _ in range(n)]
        for jet, w in data:
            j = jet.at(pt)
            if j[0] == 0:
                return None
            gk, tk = log_tensors(j, n)
            for a in range(n):
                for b in range(n):
                    g[a][b] = uadd(g[a][b], uscale(w, gk[a][b]))
                    for c in range(n):
                        t[a][b][c] = uadd(t[a][b][c], uscale(w, tk[a][b][c]))
        return g, t
    return at, n


def pencil(n0, n1):
    """Tensors, cleared of denominators, of the pencil N = N0 + t N1."""
    j0, j1 = Jet(n0), Jet(n1)
    n = j0.n

    def at(pt):
        a, b = j0.at(pt), j1.at(pt)
        f = utrim([a[0], b[0]])
        f1 = [utrim([a[1][i], b[1][i]]) for i in range(n)]
        f2 = [[utrim([a[2][i][j], b[2][i][j]]) for j in range(n)] for i in range(n)]
        f3 = [[[utrim([a[3][i][j][k], b[3][i][j][k]]) for k in range(n)] for j in range(n)] for i in range(n)]
        ff = umul(f, f)
        g = [[usub(umul(f1[i], f1[j]), umul(f, f2[i][j])) for j in range(n)] for i in range(n)]
        t = [[[uadd(uadd(uscale(umul(ff, f3[i][j][k]), -1),
                         umul(f, uadd(uadd(umul(f2[i][j], f1[k]), umul(f2[i][k], f1[j])), umul(f2[j][k], f1[i])))),
                    uscale(umul(umul(f1[i], f1[j]), f1[k]), -2)) for k in range(n)] for j in range(n)] for i in range(n)]
        return g, t
    return at, n


def commutators(g, t):
    """Nonzero entries of T_i adj(G) T_j - T_j adj(G) T_i, i < j."""
    n = len(g)
    adj = uadj(g)
    at = [[[None] * n for _ in range(n)] for _ in range(n)]
    for j in range(n):
        for l in range(n):
            for k in range(n):
                s = []
                for a in range(n):
                    if adj[l][a] and t[j][a][k]:
                        s = uadd(s, umul(adj[l][a], t[j][a][k]))
                at[j][l][k] = s
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            for r in range(n):
                for k in range(n):
                    s = []
                    for l in range(n):
                        if t[i][r][l] and at[j][l][k]:
                            s = uadd(s, umul(t[i][r][l], at[j][l][k]))
                        if t[j][r][l] and at[i][l][k]:
                            s = usub(s, umul(t[j][r][l], at[i][l][k]))
                    if s:
                        out.append(s)
    return out


POINTS = {
    3: [(Fr(3, 7), Fr(5, 11), Fr(13, 17)), (Fr(-2, 5), Fr(7, 3), Fr(11, 13)), (Fr(9, 4), Fr(-5, 7), Fr(2, 19))],
    4: [(Fr(3, 7), Fr(5, 11), Fr(13, 17), Fr(-2, 3)), (Fr(-2, 5), Fr(7, 3), Fr(11, 13), Fr(1, 4))],
    5: [(Fr(3, 7), Fr(5, 11), Fr(13, 17), Fr(-2, 3), Fr(7, 5))],
}


def scan(tensors):
    """Returns (kind, roots, cofactor): the parameter values at which all commutators vanish.

    kind is 'degenerate' (det G vanishes identically at every sample point), 'flat'
    (all commutators vanish identically) or 'roots'.  A root is listed as
    (value, multiplicity, det G vanishes there at every sample point).
    """
    at, n = tensors
    gcd_c = None
    gcd_d = None
    zero = True
    used = 0
    for pt in POINTS[n]:
        res = at(pt)
        if res is None:
            continue
        g, t = res
        dg = udet(g)
        if not dg:
            continue
        used += 1
        for p in commutators(g, t):
            zero = False
            gcd_c = umonic(p) if gcd_c is None else ugcd(gcd_c, p)
        gcd_d = umonic(dg) if gcd_d is None else ugcd(gcd_d, dg)
    if used == 0:
        return "degenerate", [], []
    if zero:
        return "flat", [], []
    roots, cofactor = rational_roots(gcd_c)
    return "roots", [(r, m, ueval(gcd_d, r) == 0) for r, m in roots], cofactor


def describe(result):
    kind, roots, cofactor = result
    if kind == "degenerate":
        return "degenerate"
    if kind == "flat":
        return "flat for every value"
    if not roots and len(cofactor) <= 1:
        return "curved for every value"
    parts = [f"{r}{' (degenerate)' if dg else ''}" for r, m, dg in roots]
    text = "commutators vanish only at " + ", ".join(parts) if parts else "no rational value"
    if len(cofactor) > 1:
        text += f"; cofactor of degree {len(cofactor) - 1}: {[str(c) for c in cofactor]}"
    return text


def nondegenerate_roots(result):
    return [r for r, m, dg in result[1] if not dg]


def show(name, result):
    print(f"  {name:58s} {describe(result)}")
    return result


# ---------------------------------------------------------------- A  ternary cubics

def section_a():
    print("A. ternary cubics with nonzero Hessian determinant")
    x, y, z = variables(3)
    cube = lambda p: ppow(p, 3)
    fermat = padd(padd(cube(x), cube(y)), cube(z))
    xyz = pprod(x, y, z)
    cases = [
        ("triangle xyz", xyz, "flat"),
        ("Fermat cubic x^3+y^3+z^3", fermat, "curved"),
        ("nodal cubic x^3+y^3+xyz", padd(padd(cube(x), cube(y)), xyz), "curved"),
        ("cuspidal cubic y^2 z-x^3", padd(pprod(y, y, z), cube(x), -1), "curved"),
        ("conic and secant z(xy-z^2)", pmul(z, padd(pmul(x, y), pmul(z, z), -1)), "curved"),
        ("conic and tangent x(xz-y^2)", pmul(x, padd(pmul(x, z), pmul(y, y), -1)), "curved"),
    ]
    for name, form, expected in cases:
        res = show(name, scan(family([(form, 1)])))
        assert (res[0] == "flat") == (expected == "flat")
        assert expected == "flat" or (res[0] == "roots" and not res[1] and len(res[2]) <= 1)
    res = show("Hesse pencil xyz + t(x^3+y^3+z^3)", scan(pencil(xyz, fermat)))
    assert res[0] == "roots" and [(r, dg) for r, m, dg in res[1]] == [(Fr(-1, 3), False), (Fr(0), False)]
    assert res[2] == [Fr(1, 9), Fr(-1, 3), Fr(1)]
    print("    cofactor t^2 - t/3 + 1/9 has the roots t = -1/(3 lam) with lam^2+lam+1 = 0; with t = -1/3 these are")
    print("    the three members x^3+y^3+z^3-3 lam xyz, lam^3 = 1, each a product of three lines")


# ---------------------------------------------------------------- B  exponent families

def section_b():
    print("B. exponent families in three variables (parameter mu)")
    x, y, z = variables(3)
    half = Fr(1, 2)
    conic = padd(pmul(x, z), pmul(y, y), -1)
    cusp = padd(pprod(y, y, z), ppow(x, 3), -1)
    nodal = padd(padd(ppow(x, 3), ppow(y, 3)), pprod(x, y, z))
    s3 = linear(1, 1, 1)
    xyz = pprod(x, y, z)
    always = [
        ("x^mu yz", [(x, MU), (y, 1), (z, 1)]),
        ("x^mu yz(y+z)", [(x, MU), (pprod(y, z, linear(0, 1, 1)), 1)]),
        ("x^mu yz(y+z)(y-2z)", [(x, MU), (pprod(y, z, linear(0, 1, 1), linear(0, 1, -2)), 1)]),
        ("x^mu (y^4+yz^3+2z^4)", [(x, MU), (padd(padd(ppow(y, 4), pmul(y, ppow(z, 3))), ppow(z, 4), 2), 1)]),
    ]
    for name, factors in always:
        assert show(name, scan(family(factors)))[0] == "flat"
    never = [("z^mu (xy-z^2), secant line", [(z, MU), (padd(pmul(x, y), pmul(z, z), -1), 1)]),
             ("z^mu (y^2 z-x^3), flex tangent", [(z, MU), (cusp, 1)]),
             ("(xyz)^mu (xy+yz+zx)", [(xyz, MU), (padd(padd(pmul(x, y), pmul(y, z)), pmul(z, x)), 1)]),
             ("(xyz)^mu (x^2+y^2+z^2-2xy-2yz-2zx)",
              [(xyz, MU), (padd(padd(padd(pmul(x, x), pmul(y, y)), pmul(z, z)),
                                padd(padd(pmul(x, y), pmul(y, z)), pmul(z, x)), -2), 1)]),
             ("(xyz)^mu (x^3+y^3+z^3)", [(xyz, MU), (padd(padd(ppow(x, 3), ppow(y, 3)), ppow(z, 3)), 1)])]
    for b in (half, 1, Fr(3, 2), 2, 3, -2, -half):
        never.append((f"x^mu z^({b}) (xz-y^2), two tangents", [(x, MU), (z, b), (conic, 1)]))
    for b in (1, 2, -1, half):
        for c in (1, 2, -1, half):
            never.append((f"x^mu z^({b}) y^({c}) (xz-y^2)", [(x, MU), (z, b), (y, c), (conic, 1)]))
    for b in (half, 1, Fr(3, 2), 2, 3, -1, -2, -half):
        never.append((f"y^mu z^({b}) (y^2 z-x^3)", [(y, MU), (z, b), (cusp, 1)]))
    for b in (1, 2, -1):
        for c in (1, 2, -1):
            never.append((f"y^mu z^({b}) x^({c}) (y^2 z-x^3)", [(y, MU), (z, b), (x, c), (cusp, 1)]))
    for b in (0, 1, 2, half):
        never.append((f"x^mu y^({b}) (x^3+y^3+xyz)", [(x, MU), (nodal, 1)] + ([(y, b)] if b else [])))
    count = 0
    for name, factors in never:
        res = scan(family(factors))
        assert res[0] == "roots" and not nondegenerate_roots(res) and len(res[2]) <= 1, (name, describe(res))
        count += 1
    print(f"  {count} families with a conic or a cubic factor and lines: no nondegenerate flat value")
    special = [
        ("x^mu (xz-y^2), tangent line", [(x, MU), (conic, 1)], [(Fr(-1), True)]),
        ("x^mu z^(-1) (xz-y^2)", [(x, MU), (z, -1), (conic, 1)], [(Fr(0), True)]),
        ("y^mu (y^2 z-x^3), cusp tangent", [(y, MU), (cusp, 1)], [(Fr(-2), True)]),
        ("x^mu y^(-1) (x^3+y^3+xyz)", [(x, MU), (y, -1), (nodal, 1)], [(Fr(-1), True)]),
    ]
    for name, factors, expected in special:
        res = show(name, scan(family(factors)))
        assert [(r, dg) for r, m, dg in res[1]] == expected and len(res[2]) <= 1
    lines4 = 0
    for b, c in ((1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (half, 1), (-1, 1), (-1, -1), (-1, 2)):
        res = scan(family([(s3, MU), (x, 1), (y, b), (z, c)]))
        assert [(r, dg) for r, m, dg in res[1]] == [(Fr(0), False)] and len(res[2]) <= 1
        lines4 += 1
    print(f"  (x+y+z)^mu x y^b z^c, {lines4} choices of (b, c): commutators vanish only at mu = 0")


# ---------------------------------------------------------------- C  arrangements with orbit weights

def fermat_type(m, n=3):
    v = variables(n)
    out = None
    for i in range(n):
        for j in range(i + 1, n):
            f = padd(ppow(v[i], m), ppow(v[j], m), -1)
            out = f if out is None else pmul(out, f)
    return out


def section_c():
    print("C. line arrangements with weights constant on orbits (parameter mu)")
    x, y, z = variables(3)
    xyz = pprod(x, y, z)
    s = padd(padd(ppow(x, 3), ppow(y, 3)), ppow(z, 3))
    c9 = fermat_type(3)
    nine = padd(pscale(ppow(xyz, 3), 27), ppow(s, 3), -1)          # c12 / (xyz), nine lines
    c12 = pmul(xyz, nine)
    a3 = [linear(1, 0, 0), linear(0, 1, 0), linear(0, 0, 1), linear(1, -1, 0), linear(0, 1, -1), linear(1, 0, -1)]
    b3long = fermat_type(2)
    pencils = [padd(ppow(x, 3), ppow(y, 3), -1), padd(ppow(y, 3), ppow(z, 3), -1), padd(ppow(z, 3), ppow(x, 3), -1)]
    table = [
        ("C9 (nine lines), no parameter", [(c9, 1)], "flat"),
        ("C9 c12^mu (21 lines)", [(c9, 1), (c12, MU)], [Fr(0)]),
        ("C9 (xyz)^mu", [(c9, 1), (xyz, MU)], [Fr(0)]),
        ("C9 (c12/xyz)^mu", [(c9, 1), (nine, MU)], [Fr(0)]),
        ("(x^3-y^3)^mu (y^3-z^3)(z^3-x^3)", [(pencils[0], MU), (pencils[1], 1), (pencils[2], 1)], [Fr(1)]),
        ("(x^3-y^3)^mu (y^3-z^3)^2 (z^3-x^3)^3", [(pencils[0], MU), (pencils[1], 2), (pencils[2], 3)], []),
        ("five lines x^mu y(x+y) z(x+z), two triple points", [(x, MU), (pprod(y, linear(1, 1, 0), z, linear(1, 0, 1)), 1)], []),
        ("c12 (twelve Hesse lines), no parameter", [(c12, 1)], []),
        ("(xyz)^mu c12/xyz", [(xyz, MU), (nine, 1)], []),
        ("A3 with weights a_i a_j, a = (1,1,1,mu)", list(zip(a3, [MU, MU, MU, 1, 1, 1])), []),
        ("A3 with weights a_i a_j, a = (1,1,mu,mu)", list(zip(a3, [MU, MU, [0, 0, 1], 1, MU, MU])), []),
        ("A3 with weights a_i a_j, a = (1,2,3,mu)", list(zip(a3, [MU, [0, 2], [0, 3], 2, 6, 3])), []),
        ("B3: (xyz)^mu (x^2-y^2)(y^2-z^2)(z^2-x^2)", [(xyz, MU), (b3long, 1)], []),
        ("G(4,2,3): (xyz)^mu prod (x_i^4-x_j^4)", [(xyz, MU), (fermat_type(4), 1)], []),
        ("G(6,2,3): (xyz)^mu prod (x_i^6-x_j^6)", [(xyz, MU), (fermat_type(6), 1)], []),
    ]
    for name, factors, expected in table:
        res = show(name, scan(family(factors)))
        if expected == "flat":
            assert res[0] == "flat"
        else:
            assert res[0] == "roots" and nondegenerate_roots(res) == expected and len(res[2]) <= 1, describe(res)


# ---------------------------------------------------------------- D  quadratic fields

def quadratic_field(disc):
    class Quad:
        """a + b sqrt(disc) with rational a, b."""
        __slots__ = ("a", "b")

        def __init__(self, a=0, b=0):
            self.a = Fr(a)
            self.b = Fr(b)

        @staticmethod
        def lift(v):
            return v if isinstance(v, Quad) else Quad(v)

        def __add__(self, o):
            o = Quad.lift(o)
            return Quad(self.a + o.a, self.b + o.b)

        __radd__ = __add__

        def __neg__(self):
            return Quad(-self.a, -self.b)

        def __sub__(self, o):
            o = Quad.lift(o)
            return Quad(self.a - o.a, self.b - o.b)

        def __rsub__(self, o):
            return Quad.lift(o) - self

        def __mul__(self, o):
            o = Quad.lift(o)
            return Quad(self.a * o.a + disc * self.b * o.b, self.a * o.b + self.b * o.a)

        __rmul__ = __mul__

        def inverse(self):
            n = self.a * self.a - disc * self.b * self.b
            return Quad(self.a / n, -self.b / n)

        def __eq__(self, o):
            o = Quad.lift(o)
            return self.a == o.a and self.b == o.b

        def __hash__(self):
            return hash((self.a, self.b))
    return Quad


def ndet(m):
    n = len(m)
    if n == 1:
        return m[0][0]
    total = 0
    for j in range(n):
        term = m[0][j] * ndet([row[:j] + row[j + 1:] for row in m[1:]])
        total = total + term if j % 2 == 0 else total - term
    return total


def nadj(m):
    n = len(m)
    a = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            c = ndet([row[:j] + row[j + 1:] for k, row in enumerate(m) if k != i])
            a[j][i] = c if (i + j) % 2 == 0 else -c
    return a


def arrangement_defect(lines, weights, pt, field):
    """Number of nonzero commutator entries of prod l_k^(m_k) at pt; None if the metric is degenerate."""
    n = len(pt)
    zero = field(0)
    g = [[zero] * n for _ in range(n)]
    t = [[[zero] * n for _ in range(n)] for _ in range(n)]
    for coeffs, m in zip(lines, weights):
        value = zero
        for c, xv in zip(coeffs, pt):
            value = value + field.lift(c) * xv
        inv = value.inverse()
        r = [field.lift(c) * inv for c in coeffs]
        for i in range(n):
            for j in range(n):
                g[i][j] = g[i][j] + m * r[i] * r[j]
                for k in range(n):
                    t[i][j][k] = t[i][j][k] - 2 * m * r[i] * r[j] * r[k]
    if ndet(g) == 0:
        return None
    adj = nadj(g)
    bad = 0
    for i in range(n):
        for j in range(i + 1, n):
            for r_ in range(n):
                for k in range(n):
                    acc = zero
                    for l in range(n):
                        for a in range(n):
                            acc = acc + t[i][r_][l] * adj[l][a] * t[j][a][k] - t[j][r_][l] * adj[l][a] * t[i][a][k]
                    if not acc == 0:
                        bad += 1
    return bad


def section_d():
    print("D. arrangements defined over quadratic fields: nonzero commutator entries at each sample point")
    q5 = quadratic_field(5)
    tau = q5(Fr(1, 2), Fr(1, 2))
    h3 = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for s1 in (1, -1):
        for s2 in (1, -1):
            v = (q5(1), tau * s1, (tau - 1) * s2)
            for sh in range(3):
                h3.append(tuple(v[(i - sh) % 3] for i in range(3)))
    pts5 = [(q5(Fr(3, 7)), q5(Fr(5, 11)), q5(Fr(13, 17))), (q5(Fr(-2, 5), Fr(1, 3)), q5(Fr(7, 3)), q5(Fr(11, 13), Fr(2, 7))),
            (q5(Fr(9, 4)), q5(Fr(-5, 7), Fr(1, 5)), q5(Fr(2, 19)))]
    counts = [arrangement_defect(h3, [1] * 15, pt, q5) for pt in pts5]
    print(f"  H3 (15 lines), unit weights:                              {counts}")
    assert all(c for c in counts)
    qw = quadratic_field(-3)
    om = qw(Fr(-1, 2), Fr(1, 2))
    om2 = om * om
    assert om2 * om == 1 and om2 + om + 1 == 0
    nine = []
    for zeta in (qw(1), om, om2):
        nine += [(1, -zeta, 0), (0, 1, -zeta), (-zeta, 0, 1)]
    ptsw = [(qw(Fr(3, 7)), qw(Fr(5, 11)), qw(Fr(13, 17))), (qw(Fr(-2, 5), Fr(1, 3)), qw(Fr(7, 3), Fr(2, 9)), qw(Fr(11, 13), Fr(-2, 7))),
            (qw(Fr(9, 4), Fr(1, 2)), qw(Fr(-5, 7)), qw(Fr(2, 19), Fr(3, 5)))]
    counts = [arrangement_defect(nine, [1] * 9, pt, qw) for pt in ptsw]
    print(f"  C9 as nine lines over Q(omega), unit weights:             {counts}")
    assert counts == [0, 0, 0]
    counts = [arrangement_defect(nine, [1, 1, 1, 2, 2, 2, 3, 3, 3], pt, qw) for pt in ptsw]
    print(f"  C9 lines with weight k+1 on the lines with zeta = omega^k: {counts}")
    assert all(c for c in counts)


# ---------------------------------------------------------------- E  four variables

def section_e():
    print("E. four variables")
    v = variables(4)
    m4 = pprod(*v)
    q4 = padd(padd(padd(ppow(v[0], 4), ppow(v[1], 4)), ppow(v[2], 4)), ppow(v[3], 4))
    blocks = pmul(padd(pmul(v[0], v[0]), pmul(v[1], v[1])), padd(pmul(v[2], v[2]), pmul(v[3], v[3])))
    c9 = pprod(padd(ppow(v[0], 3), ppow(v[1], 3), -1), padd(ppow(v[1], 3), ppow(v[2], 3), -1), padd(ppow(v[2], 3), ppow(v[0], 3), -1))
    assert show("C9(x1,x2,x3) x4^mu", scan(family([(c9, 1), (v[3], MU)])))[0] == "flat"
    assert show("(x1^2+x2^2)^mu (x3^2+x4^2)", scan(family([(padd(pmul(v[0], v[0]), pmul(v[1], v[1])), MU),
                                                         (padd(pmul(v[2], v[2]), pmul(v[3], v[3])), 1)])))[0] == "flat"
    cases = [
        ("x1x2x3x4 + t(x1^4+x2^4+x3^4+x4^4)", pencil(m4, q4), [Fr(0)]),
        ("(x1^2+x2^2)(x3^2+x4^2) + t x1x2x3x4", pencil(blocks, m4), [Fr(0)]),
        ("(x1^2+x2^2)(x3^2+x4^2) + t(x1^4+x4^4)", pencil(blocks, padd(ppow(v[0], 4), ppow(v[3], 4))), [Fr(0)]),
        ("(x1+x2+x3+x4)^mu x1x2x3x4", family([(linear(1, 1, 1, 1), MU), (m4, 1)]), [Fr(0)]),
        ("(x1x2x3x4)^mu prod (x_i^3-x_j^3), 18 hyperplanes", family([(m4, MU), (fermat_type(3, 4), 1)]), []),
        ("(x1x2x3x4)^mu prod (x_i^2-x_j^2), D4 and B4", family([(m4, MU), (fermat_type(2, 4), 1)]), []),
    ]
    for name, tensors, expected in cases:
        res = show(name, scan(tensors))
        assert res[0] == "roots" and nondegenerate_roots(res) == expected and len(res[2]) <= 1, describe(res)


# ---------------------------------------------------------------- F  Totaro's ratio at a component

def clebsch(t):
    a3, a2, b2 = t[2][2][2], t[0][2][2], t[1][2][2]
    a1, b1, c1 = t[0][0][2], t[0][1][2], t[1][1][2]
    a0, b0, c0, d0 = t[0][0][0], t[0][0][1], t[0][1][1], t[1][1][1]
    return (-(a0 * a2 - a1 * a1) * c1 * c1 + (a0 * a3 - a1 * a2) * c0 * c1 - (a1 * a3 - a2 * a2) * c0 * c0
            - b0 * b0 * a3 * c1 + b0 * b1 * (3 * a2 * c1 + a3 * c0) - (b0 * b2 + 2 * b1 * b1) * (a1 * c1 + a2 * c0)
            + b1 * b2 * (a0 * c1 + 3 * a1 * c0) - b2 * b2 * a0 * c0
            + d0 * (b0 * (a1 * a3 - a2 * a2) - b1 * (a0 * a3 - a1 * a2) + b2 * (a0 * a2 - a1 * a1))
            + (b0 * b2 - b1 * b1) ** 2)


def totaro_invariants(factors, pt):
    """(d, S(N)/N^4, H(N)/N^3) for N = prod F_k^(m_k) at pt."""
    d = sum(Fr(m) * degree(p) for p, m in factors)
    l1 = [Fr(0)] * 3
    l2 = [[Fr(0)] * 3 for _ in range(3)]
    l3 = [[[Fr(0)] * 3 for _ in range(3)] for _ in range(3)]
    for p, m in factors:
        f, f1, f2, f3 = Jet(p).at(pt)
        u = [v / f for v in f1]
        for i in range(3):
            l1[i] += m * u[i]
            for j in range(3):
                l2[i][j] += m * (f2[i][j] / f - u[i] * u[j])
                for k in range(3):
                    l3[i][j][k] += m * (f3[i][j][k] / f - (f2[i][j] * u[k] + f2[i][k] * u[j] + f2[j][k] * u[i]) / f
                                        + 2 * u[i] * u[j] * u[k])
    n2 = [[l2[i][j] + l1[i] * l1[j] for j in range(3)] for i in range(3)]
    n3 = [[[l3[i][j][k] + l2[i][j] * l1[k] + l2[i][k] * l1[j] + l2[j][k] * l1[i] + l1[i] * l1[j] * l1[k]
            for k in range(3)] for j in range(3)] for i in range(3)]
    return d, clebsch(n3), ndet(n2)


def totaro_ratio(factors, pt):
    """R = (d-1)^2 S(N) N^2 / ((d-2)^2 H(N)^2); R = 1 on an open set exactly when the metric is flat."""
    d, s, h = totaro_invariants(factors, pt)
    return (d - 1) ** 2 * s / ((d - 2) ** 2 * h ** 2), d


def section_f():
    print("F. Totaro's ratio R = (d-1)^2 S N^2 / ((d-2)^2 H^2); R = 1 on an open set exactly when flat")
    x, y, z = variables(3)
    conic = padd(pmul(x, z), pmul(y, y), -1)
    pt = POINTS[3][0]
    q0 = peval(conic, pt)
    bad_ratio = bad_hessian = 0
    size = 18
    for m in range(1, size + 1):
        for k in range(1, size + 1):
            d, s, h = totaro_invariants([(conic, m), (x, k)], pt)
            if (d - 1) ** 2 * s * m * (d - m) != (d - 2) ** 2 * h ** 2 * (m * (d - m) - (d - 1)):
                bad_ratio += 1
            if h != 2 * (d - 1) * m * m * (m + k) / q0 ** 3:
                bad_hessian += 1
    print(f"  model N = (xz-y^2)^m x^k on the {size} x {size} grid of (m, k), both sides of degree <= 16:")
    print(f"    R m (d-m) = m (d-m) - (d-1) fails at {bad_ratio} points;  H/N^3 = 2 (d-1) m^2 (m+k) / (xz-y^2)^3 fails at {bad_hessian} points")
    assert bad_ratio == 0 and bad_hessian == 0
    print("  approach to a component of multiplicity m along a line; predicted limit 1 - (d-1)/(m (d-m)), and 1 at a line")
    cubic = padd(padd(pprod(y, y, z), ppow(x, 3), -1), pprod(x, z, z), -1)
    s3 = linear(1, 1, 1)
    assert peval(conic, (Fr(1), Fr(1, 3), Fr(1, 9))) == 0 and peval(cubic, (Fr(0), Fr(0), Fr(1))) == 0
    assert totaro_ratio([(pprod(x, y, z), 1)], POINTS[3][0])[0] == 1
    assert totaro_ratio([(fermat_type(3), 1)], POINTS[3][0])[0] == 1
    cases = [
        ("conic x", [(conic, 1), (x, 1)], "conic"),
        ("conic^2 x", [(conic, 2), (x, 1)], "conic"),
        ("conic^2 x (x+y+z)", [(conic, 2), (x, 1), (s3, 1)], "conic"),
        ("conic^3 x^2 (x+y+z)", [(conic, 3), (x, 2), (s3, 1)], "conic"),
        ("conic^(5/2) x (x+y+z)", [(conic, Fr(5, 2)), (x, 1), (s3, 1)], "conic"),
        ("cubic (x+y+z)", [(cubic, 1), (s3, 1)], "cubic"),
        ("cubic^2 (x+y+z)", [(cubic, 2), (s3, 1)], "cubic"),
        ("cubic^3 (x+y+z)", [(cubic, 3), (s3, 1)], "cubic"),
        ("x yz(x-y)(y-z)(x-z) near the line x = 0", [(pprod(x, y, z, linear(1, -1, 0), linear(0, 1, -1), linear(1, 0, -1)), 1)], "line"),
        ("xyz(x+y+z) near the line x = 0", [(pprod(x, y, z, s3), 1)], "line"),
    ]
    for name, factors, base in cases:
        values = []
        for k in (4, 8, 16):
            eps = Fr(1, 10**k)
            if base == "conic":
                pt = (Fr(1), Fr(1, 3), Fr(1, 9) + eps)
            elif base == "cubic":
                pt = (eps, Fr(0), Fr(1))
            else:
                pt = (eps, Fr(1, 3), Fr(2, 7))
            ratio, d = totaro_ratio(factors, pt)
            values.append(ratio)
        m = Fr(factors[0][1])
        predicted = Fr(1) if base == "line" else 1 - (d - 1) / (m * (d - m))
        errors = [abs(v - predicted) for v in values]
        print(f"  {name:42s} d = {str(d):4s} predicted {str(predicted):6s} |R - predicted| at 1e-4, 1e-8, 1e-16:"
              f" {float(errors[0]):.1e}, {float(errors[1]):.1e}, {float(errors[2]):.1e}")
        assert errors[2] < Fr(1, 10**12) and errors[1] <= Fr(1, 10**5) and (errors[0] == 0 or errors[2] < errors[0])


# ---------------------------------------------------------------- G  norm forms

def sturm_real_roots(f):
    """Number of distinct real roots of a squarefree polynomial (coefficients low degree first)."""
    chain = [utrim(f), utrim([c * i for i, c in enumerate(f)][1:])]
    while chain[-1]:
        rem = udivmod(chain[-2], chain[-1])[1]
        chain.append(uscale(rem, -1))
    chain = [p for p in chain if p]

    def changes(sign_of):
        signs = [s for s in (sign_of(p) for p in chain) if s != 0]
        return sum(1 for a, b in zip(signs, signs[1:]) if a != b)
    plus = lambda p: 1 if p[-1] > 0 else -1
    minus = lambda p: (1 if p[-1] > 0 else -1) * (-1 if (len(p) - 1) % 2 else 1)
    return changes(minus) - changes(plus)


def norm_form(f):
    """Norm form of Q[x]/(f), f monic given by its coefficients below the leading one."""
    n = len(f)
    comp = [[Fr(0)] * n for _ in range(n)]
    for i in range(1, n):
        comp[i][i - 1] = Fr(1)
    for i in range(n):
        comp[i][n - 1] = -Fr(f[i])
    powers = [[[Fr(int(i == j)) for j in range(n)] for i in range(n)]]
    for _ in range(n - 1):
        prev = powers[-1]
        powers.append([[sum(prev[i][k] * comp[k][j] for k in range(n)) for j in range(n)] for i in range(n)])
    v = variables(n)
    entries = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            e = {}
            for k in range(n):
                e = padd(e, v[k], powers[k][i][j])
            entries[i][j] = e

    def det(m):
        if len(m) == 1:
            return m[0][0]
        total = {}
        for j in range(len(m)):
            if not m[0][j]:
                continue
            total = padd(total, pmul(m[0][j], det([row[:j] + row[j + 1:] for row in m[1:]])), 1 if j % 2 == 0 else -1)
        return total
    return det(entries)


def inertia(m):
    """(positive, negative, zero) eigenvalue counts of a rational symmetric matrix, by Descartes' rule."""
    n = len(m)
    coeffs = [Fr(1)]
    aux = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        am = [[sum(m[i][l] * aux[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        c = -sum(am[i][i] for i in range(n)) / k
        coeffs.append(c)
        aux = [[am[i][j] + (c if i == j else 0) for j in range(n)] for i in range(n)]
    zero = 0
    while coeffs and coeffs[-1] == 0:
        coeffs.pop()
        zero += 1
    signs = [1 if c > 0 else -1 for c in coeffs if c != 0]
    positive = sum(1 for a, b in zip(signs, signs[1:]) if a != b)
    return positive, n - zero - positive, zero


def section_g():
    print("G. norm forms N of Q[x]/(f): flatness, signature of -Hess log N and of Hess N on N > 0")
    algebras = [("x^2-2", [-2, 0]), ("x^2+1", [1, 0]), ("x^2-x-1", [-1, -1]), ("x^3-3", [-3, 0, 0]),
                ("x^3-3x+1", [1, -3, 0]), ("x^3-x-1", [-1, -1, 0]), ("x^4+1", [1, 0, 0, 0]), ("x^4-2", [-2, 0, 0, 0]),
                ("x^4-4x^2+2", [2, 0, -4, 0]), ("x^4-x-1", [-1, -1, 0, 0]), ("x^5-2", [-2, 0, 0, 0, 0])]
    for name, f in algebras:
        n = len(f)
        r = sturm_real_roots([Fr(c) for c in f] + [Fr(1)])
        s = (n - r) // 2
        form = norm_form(f)
        assert degree(form) == n
        if n >= 3:
            flat = scan(family([(form, 1)]))[0] == "flat"
        else:
            flat = True                                   # two variables: the level set is a curve
        jet = Jet(form)
        pt = None
        for cand in [tuple(Fr(1) if k == 0 else Fr(1, 7 + 4 * k) for k in range(n))] + POINTS.get(n, []):
            for sign in (1, -1):
                trial = tuple(sign * c for c in cand)
                if peval(form, trial) > 0:
                    pt = trial
                    break
            if pt:
                break
        j = jet.at(pt)
        g, _ = log_tensors(j, n)
        sig_log = inertia(g)
        sig_amb = inertia(j[2])
        print(f"  {name:12s} (r, s) = ({r}, {s})  flat: {flat}  -Hess log N: {sig_log[:2]}  Hess N at N > 0: {sig_amb[:2]}")
        assert flat and sig_log == (r + s, s, 0) and sig_amb == (s + 1, r + s - 1, 0)


# ---------------------------------------------------------------- H  residue condition

def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def finv(v):
    return v.inverse() if hasattr(v, "inverse") else Fr(1) / v


def residue_condition(lines, weights):
    """For each line H, whether the weighted mean lines at the points of H have a common point.

    At a point P of H the other lines through P, normalised to take the value 1 at a fixed
    point Z of H, are averaged with their weights.  The condition at H is that these mean
    lines, one for each point of H on another line, are concurrent.
    """
    out = []
    for h, alpha in enumerate(lines):
        others = [k for k in range(len(lines)) if k != h]
        spans = [q for q in (cross(alpha, e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))) if any(not c == 0 for c in q)]
        basis = [spans[0]] + [q for q in spans[1:] if any(not c == 0 for c in cross(spans[0], q))][:1]
        z = None
        for c in range(1, 60):
            cand = tuple(basis[0][i] + c * basis[1][i] for i in range(3))
            if all(not dot(lines[k], cand) == 0 for k in others):
                z = cand
                break
        assert z is not None and dot(alpha, z) == 0
        groups = []
        for k in others:
            pt = cross(alpha, lines[k])
            assert any(not c == 0 for c in pt)
            scale = weights[k] * finv(dot(lines[k], z))
            cov = tuple(scale * c for c in lines[k])
            for g in groups:
                if all(c == 0 for c in cross(g[0], pt)):
                    g[1] = tuple(g[1][i] + cov[i] for i in range(3))
                    g[2] = g[2] + weights[k]
                    break
            else:
                groups.append([pt, cov, weights[k]])
        assert all(not g[2] == 0 for g in groups)
        means = [g[1] for g in groups]
        r = len(means)
        out.append(all(dot(means[i], cross(means[j], means[k])) == 0
                       for i in range(r) for j in range(i + 1, r) for k in range(j + 1, r)))
    return out


def closure_condition(lines, weights):
    """For each line H, whether S(n_H, v, w) = 0 for v, w in H at two sample points of H.

    h and S are the metric and the cubic form of the other lines and n_H = adj(h) dl_H is an
    h-normal of H.  The entry is None when h restricted to H is degenerate at every point tried.
    """
    out = []
    for h_index, alpha in enumerate(lines):
        others = [k for k in range(len(lines)) if k != h_index]
        spans = [q for q in (cross(alpha, e) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))) if any(not c == 0 for c in q)]
        basis = [spans[0]] + [q for q in spans[1:] if any(not c == 0 for c in cross(spans[0], q))][:1]
        tangent = basis[1]
        zero_everywhere = True
        used = 0
        for c in range(1, 60):
            point = tuple(basis[0][i] + c * basis[1][i] for i in range(3))
            values = [dot(lines[k], point) for k in others]
            if any(v == 0 for v in values):
                continue
            inverse = [finv(v) for v in values]
            metric = [[sum((weights[k] * lines[k][i] * lines[k][j] * w * w for k, w in zip(others, inverse)), 0 * inverse[0])
                       for j in range(3)] for i in range(3)]
            adjugate = nadj(metric)
            normal = tuple(sum((adjugate[i][j] * alpha[j] for j in range(3)), 0 * inverse[0]) for i in range(3))
            if dot(alpha, normal) == 0:
                continue
            used += 1
            for v, w in ((tangent, tangent), (tangent, point), (point, point)):
                value = sum((weights[k] * dot(lines[k], normal) * dot(lines[k], v) * dot(lines[k], w) * u * u * u
                             for k, u in zip(others, inverse)), 0 * inverse[0])
                if not value == 0:
                    zero_everywhere = False
            if used == 2:
                break
        assert used in (0, 2)
        out.append(zero_everywhere if used else None)
    return out


def section_h():
    print("H. residue condition at each line: lines where it holds / number of lines, and flatness")
    qw = quadratic_field(-3)
    om = qw(Fr(-1, 2), Fr(1, 2))
    om2 = om * om
    qi = quadratic_field(-1)
    im = qi(0, 1)
    q5 = quadratic_field(5)
    tau = q5(Fr(1, 2), Fr(1, 2))

    def fermat_lines(roots):
        out = []
        for zeta in roots:
            out += [(1, -zeta, 0), (0, 1, -zeta), (-zeta, 0, 1)]
        return out

    coordinate = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    nine = fermat_lines([qw(1), om, om2])
    hesse12 = coordinate + [(1, a, b) for a in (qw(1), om, om2) for b in (qw(1), om, om2)]
    h3 = list(coordinate)
    for s1 in (1, -1):
        for s2 in (1, -1):
            v = (q5(1), tau * s1, (tau - 1) * s2)
            for sh in range(3):
                h3.append(tuple(v[(i - sh) % 3] for i in range(3)))
    a3 = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, -1), (1, 0, -1)]
    a = (1, 2, 3, 5)
    a3_product = [a[0] * a[3], a[1] * a[3], a[2] * a[3], a[0] * a[1], a[1] * a[2], a[0] * a[2]]
    b3 = coordinate + fermat_lines([1, -1])
    g443 = fermat_lines([qi(1), im, qi(-1), -im])
    zeta6 = -om2
    g663 = fermat_lines([qw(1), zeta6, zeta6 * zeta6, qw(-1), -zeta6, -(zeta6 * zeta6)])
    assert zeta6 * zeta6 * zeta6 == -1
    cases = [
        ("pencil and a line: x^2 y z (y+z)^3 (y-2z)", [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1), (0, 1, -2)], [2, 1, 1, 3, 1], "flat", None),
        ("dual Hesse arrangement (C9), unit weights", nine, [1] * 9, "flat", None),
        ("C9 lines, weight k+1 on the lines with zeta = omega^k", nine, [1, 1, 1, 2, 2, 2, 3, 3, 3], "curved", None),
        ("four lines xyz(x+y+z), weights 1, 2, 3, 5", coordinate + [(1, 1, 1)], [1, 2, 3, 5], "curved", 0),
        ("A3, unit weights", a3, [1] * 6, "curved", 6),
        ("A3, weights a_i a_j with a = (1, 2, 3, 5)", a3, a3_product, "curved", 6),
        ("A3, weights 1, 1, 1, 1, 1, 2", a3, [1, 1, 1, 1, 1, 2], "curved", None),
        ("B3, unit weights", b3, [1] * 9, "curved", None),
        ("Hesse arrangement (c12, twelve lines), unit weights", hesse12, [1] * 12, "curved", None),
        ("G(4,4,3), twelve lines, unit weights", g443, [1] * 12, "curved", None),
        ("G(6,6,3), eighteen lines, unit weights", g663, [1] * 18, "curved", None),
        ("H3, fifteen lines, unit weights", h3, [1] * 15, "curved", None),
    ]
    fields = {id(nine): qw, id(hesse12): qw, id(g663): qw, id(g443): qi, id(h3): q5}
    undefined = compared = 0
    for name, lines, weights, expected, holds in cases:
        res = residue_condition(lines, weights)
        closure = closure_condition(lines, weights)
        assert all(c is None or c == r for c, r in zip(closure, res))
        undefined += sum(1 for c in closure if c is None)
        compared += sum(1 for c in closure if c is not None)
        field = fields.get(id(lines))
        if field is None:
            field = quadratic_field(-3)
        pts = [(field(Fr(3, 7)), field(Fr(5, 11), Fr(1, 3)), field(Fr(13, 17))),
               (field(Fr(-2, 5), Fr(1, 3)), field(Fr(7, 3), Fr(2, 9)), field(Fr(11, 13), Fr(-2, 7)))]
        defects = [arrangement_defect(lines, weights, pt, field) for pt in pts]
        flat = all(c == 0 for c in defects)
        print(f"  {name:56s} {sum(res):2d} / {len(res):2d}   {'flat' if flat else 'curved'}")
        assert flat == (expected == "flat")
        assert not flat or all(res)
        assert holds is None or sum(res) == holds
    print(f"  the closure condition S(n_H, v, w) = 0 on H agrees with the residue condition at all {compared} lines")
    assert undefined == 0
    x, y, z = variables(3)
    cube = lambda q: ppow(q, 3)
    restricted = [(x, 2), (padd(cube(x), cube(y), -1), 2), (padd(cube(x), cube(z), -1), 2), (padd(cube(y), cube(z), -1), 1)]
    res = scan(family(restricted))
    print("  restriction of prod_{i<j} (x_i^3-x_j^3), four variables, to a hyperplane x_1 = zeta x_2:")
    print(f"    x^2 (x^3-y^3)^2 (x^3-z^3)^2 (y^3-z^3)                {describe(res)}")
    assert res[0] == "roots" and not res[1] and len(res[2]) <= 1


def main():
    section_a()
    section_b()
    section_c()
    section_d()
    section_e()
    section_f()
    section_g()
    section_h()
    print("all checks passed")


if __name__ == "__main__":
    sys.exit(main())
