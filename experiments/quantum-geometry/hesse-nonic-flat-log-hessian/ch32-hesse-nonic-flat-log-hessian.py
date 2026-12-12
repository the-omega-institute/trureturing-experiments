#!/usr/bin/env python3
"""Exact replay for the flat logarithmic Hessian metric of the dual Hesse nonic.

    C9 = (x^3 - y^3)(y^3 - z^3)(z^3 - x^3),        g = -Hess log C9.

Only the Python standard library is used and all arithmetic is exact (integers, rationals,
pairs of rationals for Q(omega)).  A polynomial identity is checked either symbolically in
Z[x, y, z] or by evaluation on a product grid with more nodes per variable than the degree of
the identity, which proves it.  Checks at sample points are labelled as samples.

Sections
  A  symbolic identities between the Maschke invariants C6, C9, C12 and c12
  B  Clebsch covariant and Totaro's curvature formula
  C  flat coordinates and two further Hessian identities (grid proofs, companion matrices)
  D  associativity equations for -log C9 (grid proof, independent of C)
  E  Levi-Civita connection as a Dunkl-type connection on 21 lines (grid proof over Q(omega))
  F  Dunkl Hessians for the root systems D_n and B_n (random exact data)
  G  signature against the sign of c12 and of xyz * Nm (samples)
  H  curvature of neighbouring forms (exact evaluation at one point each)
"""
from __future__ import annotations

import argparse
import random
from fractions import Fraction as Fr

# --------------------------------------------------------------------------------------------
# polynomials in n variables: {exponent tuple: coefficient}
# --------------------------------------------------------------------------------------------


def padd(p, q, c=1):
    r = dict(p)
    for m, v in q.items():
        w = r.get(m, 0) + c * v
        if w == 0:
            r.pop(m, None)
        else:
            r[m] = w
    return r


def pmul(p, q):
    r = {}
    for m1, v in p.items():
        for m2, w in q.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            r[m] = r.get(m, 0) + v * w
    return {m: v for m, v in r.items() if v != 0}


def pscale(p, c):
    return {m: v * c for m, v in p.items()} if c != 0 else {}


def psum(*ps):
    r = {}
    for p in ps:
        r = padd(r, p)
    return r


def pprod(*ps):
    r = ps[0]
    for p in ps[1:]:
        r = pmul(r, p)
    return r


def ppow(p, n):
    r = {tuple(0 for _ in next(iter(p))): 1}
    for _ in range(n):
        r = pmul(r, p)
    return r


def pdiff(p, i):
    r = {}
    for m, v in p.items():
        if m[i]:
            mm = m[:i] + (m[i] - 1,) + m[i + 1:]
            r[mm] = r.get(mm, 0) + v * m[i]
    return r


def peval(p, pt):
    total = Fr(0)
    for m, v in p.items():
        term = Fr(v)
        for x, e in zip(pt, m):
            if e:
                term *= x ** e
        total += term
    return total


def degree(p):
    return max(sum(m) for m in p)


def mono(*e, c=1):
    return {tuple(e): c}


def pdet3(M):
    def minor(a, b, c, d):
        return padd(pmul(a, d), pmul(b, c), -1)
    return psum(pmul(M[0][0], minor(M[1][1], M[1][2], M[2][1], M[2][2])),
                pscale(pmul(M[0][1], minor(M[1][0], M[1][2], M[2][0], M[2][2])), -1),
                pmul(M[0][2], minor(M[1][0], M[1][1], M[2][0], M[2][1])))


def hessian_det(f):
    d1 = [pdiff(f, i) for i in range(3)]
    return pdet3([[pdiff(d1[i], j) for j in range(3)] for i in range(3)])


# --------------------------------------------------------------------------------------------
# the Maschke invariants of the Hessian group G25 and the product c12 of its 12 mirrors
# --------------------------------------------------------------------------------------------

X3, Y3, Z3 = mono(3, 0, 0), mono(0, 3, 0), mono(0, 0, 3)
S3 = psum(X3, Y3, Z3)
XYZ = mono(1, 1, 1)
C6 = padd(psum(pmul(X3, X3), pmul(Y3, Y3), pmul(Z3, Z3)), psum(pmul(X3, Y3), pmul(Y3, Z3), pmul(Z3, X3)), -10)
C9 = pprod(padd(X3, Y3, -1), padd(Y3, Z3, -1), padd(Z3, X3, -1))
C12 = pmul(S3, padd(ppow(S3, 3), mono(3, 3, 3, c=216)))
c12 = pmul(XYZ, padd(mono(3, 3, 3, c=27), ppow(S3, 3), -1))
# R(T) = T^3 - E1 T^2 + E2 T - E3
E1 = pscale(C6, 3)
E2 = pscale(padd(pmul(C6, C6), C12, -1), 3)
E3 = pscale(pmul(C9, C9), 432)
# rational form: (x, y, z) -> (x, 3^(1/3) y, 3^(2/3) z)
N9 = pprod(padd(X3, pscale(Y3, 3), -1), padd(Y3, pscale(Z3, 3), -1), padd(pscale(Z3, 9), X3, -1))
SN = psum(X3, pscale(Y3, 3), pscale(Z3, 9))
TN = mono(1, 1, 1, c=9)
NM = padd(SN, TN, -1)                       # x^3 + 3 y^3 + 9 z^3 - 9 xyz


def twist(p):
    r = {}
    for (i, j, k), v in p.items():
        q, rem = divmod(j + 2 * k, 3)
        assert rem == 0, "monomial is not invariant under diag(1, omega, omega^2)"
        r[(i, j, k)] = v * 3 ** q
    return r


def section_a():
    print("== A. symbolic identities in Z[x, y, z]")
    q = psum(pscale(pmul(C9, C9), 432), pscale(ppow(C6, 3), -1), pscale(pmul(C6, C12), 3))
    syz = psum(pmul(q, q), pscale(ppow(C12, 3), -4), pscale(ppow(c12, 3), -6912))
    assert syz == {}
    print("  (432 C9^2 - C6^3 + 3 C6 C12)^2 = 4 C12^3 + 6912 c12^3 : True")
    hd = hessian_det(C9)
    assert padd(hd, pscale(pmul(C9, c12), -864), -1) == {}
    print(f"  det Hess(C9) = -864 C9 c12 : True  ({len(hd)} monomials, degree {degree(hd)})")
    disc = psum(pmul(pmul(E1, E1), pmul(E2, E2)), pscale(ppow(E2, 3), -4), pscale(pmul(ppow(E1, 3), E3), -4),
                pscale(pprod(E1, E2, E3), 18), pscale(pmul(E3, E3), -27))
    assert padd(disc, pscale(ppow(c12, 3), -(432 ** 2)), -1) == {}
    print("  disc R = -432^2 c12^3 for R(T) = T^3 - 3 C6 T^2 + 3 (C6^2 - C12) T - 432 C9^2 : True")
    jac = pdet3([[pdiff(f, i) for i in range(3)] for f in (C6, C9, C12)])
    assert padd(jac, pscale(pmul(c12, c12), -2592), -1) == {}
    print("  det d(C6, C9, C12)/d(x, y, z) = -2592 c12^2 : True")
    assert twist(C9) == pscale(N9, 3)
    quad = psum(pmul(SN, SN), pmul(SN, TN), pmul(TN, TN))
    assert padd(twist(c12), pscale(pprod(XYZ, NM, quad), -3), -1) == {}
    for f in (C6, C12):
        assert all(isinstance(v, int) for v in twist(f).values())
    print("  C9(x, 3^(1/3) y, 3^(2/3) z) = 3 (x^3 - 3y^3)(y^3 - 3z^3)(9z^3 - x^3) : True")
    print("  c12(x, 3^(1/3) y, 3^(2/3) z) = -3 xyz Nm (s^2 + s t + t^2), s = x^3 + 3y^3 + 9z^3, t = 9xyz, Nm = s - t : True")
    print("  the same substitution turns C6 and C12 into polynomials with integer coefficients : True")


# --------------------------------------------------------------------------------------------
# B. Clebsch covariant S(f) (Totaro, section 3) and the criterion (d-1)^2 S f^2 = (d-2)^2 H^2
# --------------------------------------------------------------------------------------------


def clebsch(f):
    def d3(i, j, k):
        return pdiff(pdiff(pdiff(f, i), j), k)
    a3 = d3(2, 2, 2)
    a2, b2 = d3(0, 2, 2), d3(1, 2, 2)
    a1, b1, c1 = d3(0, 0, 2), d3(0, 1, 2), d3(1, 1, 2)
    a0, b0, c0, d0 = d3(0, 0, 0), d3(0, 0, 1), d3(0, 1, 1), d3(1, 1, 1)
    a02 = padd(pmul(a0, a2), pmul(a1, a1), -1)
    a03 = padd(pmul(a0, a3), pmul(a1, a2), -1)
    a13 = padd(pmul(a1, a3), pmul(a2, a2), -1)
    bb = padd(pmul(b0, b2), pmul(b1, b1), -1)
    return psum(
        pscale(pprod(a02, c1, c1), -1),
        pprod(a03, c0, c1),
        pscale(pprod(a13, c0, c0), -1),
        pscale(pprod(b0, b0, a3, c1), -1),
        pprod(b0, b1, padd(pscale(pmul(a2, c1), 3), pmul(a3, c0))),
        pscale(pmul(padd(pmul(b0, b2), pscale(pmul(b1, b1), 2)), padd(pmul(a1, c1), pmul(a2, c0))), -1),
        pprod(b1, b2, padd(pmul(a0, c1), pscale(pmul(a1, c0), 3))),
        pscale(pprod(b2, b2, a0, c0), -1),
        pmul(d0, psum(pmul(b0, a13), pscale(pmul(b1, a03), -1), pmul(b2, a02))),
        pmul(bb, bb),
    )


def totaro_defect(f):
    d = degree(f)
    h = hessian_det(f)
    return padd(pscale(pprod(clebsch(f), f, f), (d - 1) ** 2), pscale(pmul(h, h), (d - 2) ** 2), -1)


def section_b():
    print("== B. Clebsch covariant S and the criterion (d-1)^2 S(f) f^2 = (d-2)^2 H(f)^2 for flat -Hess log f")
    fermat = psum(mono(3, 0, 0), mono(0, 3, 0), mono(0, 0, 3))
    hesse_pencil = padd(fermat, mono(1, 1, 1, c=12))                    # x^3 + y^3 + z^3 + 6 m xyz, m = 2
    assert clebsch(fermat) == {} and clebsch(XYZ) == {(0, 0, 0): 1}
    assert clebsch(hesse_pencil) == {(0, 0, 0): 1296 * (2 ** 4 - 2)}
    print("  S(x^3+y^3+z^3) = 0, S(xyz) = 1, S(x^3+y^3+z^3+6m xyz) = 1296 (m^4 - m) at m = 2 : True")
    assert clebsch(C6) == {}
    print("  S(C6) = 0 : True")
    s9 = clebsch(C9)
    assert padd(s9, pscale(pmul(c12, c12), 571536), -1) == {}
    print("  S(C9) = 571536 c12^2 : True")
    for label, f, flat in (("xyz", XYZ, True), ("C9", C9, True), ("x^3+y^3+z^3", fermat, False), ("C6", C6, False)):
        defect = totaro_defect(f)
        assert (defect == {}) == flat
        print(f"  criterion for {label}: {'holds' if flat else 'fails'}")


# --------------------------------------------------------------------------------------------
# C. companion-matrix identities on the grid (1, y, z), 0 <= y, z < size
# --------------------------------------------------------------------------------------------


def mm(a, b):
    return [[a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j] for j in range(3)] for i in range(3)]


def mlin(*terms):
    return [[sum(cf * m[i][j] for cf, m in terms) for j in range(3)] for i in range(3)]


def adj3(g):
    a = [[0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [q for q in range(3) if q != i]
            c = [q for q in range(3) if q != j]
            a[j][i] = (-1) ** (i + j) * (g[r[0]][c[0]] * g[r[1]][c[1]] - g[r[0]][c[1]] * g[r[1]][c[0]])
    return a


def det3(g):
    return (g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
            + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]))


def trace_product(a, b):
    return sum(a[p][q] * b[q][p] for p in range(3) for q in range(3))


def at_x1(p):
    return [(int(v), m[1], m[2]) for m, v in p.items()]


def section_c(size):
    print("== C. flat coordinates: identities in the roots rho_i of R(T), proved on a grid")
    n1 = [pdiff(C9, i) for i in range(3)]
    n2 = [[pdiff(n1[i], j) for j in range(3)] for i in range(3)]
    p4 = padd(pmul(C6, C6), pscale(C12, 2))                 # 3 (x_1^4 + x_2^4 + x_3^4) in Dubrovin's coordinates
    d6 = [pdiff(C6, i) for i in range(3)]
    h6 = [[pdiff(d6[i], j) for j in range(3)] for i in range(3)]
    hp = [[pdiff(pdiff(p4, i), j) for j in range(3)] for i in range(3)]
    es = (E1, E2, E3)
    c_n, c_n1, c_n2 = at_x1(C9), [at_x1(p) for p in n1], [[at_x1(p) for p in row] for row in n2]
    c_e = [at_x1(p) for p in es]
    c_de = [[at_x1(pdiff(p, i)) for i in range(3)] for p in es]
    c_c6, c_d6 = at_x1(C6), [at_x1(p) for p in d6]
    c_h6, c_hp = [[at_x1(p) for p in row] for row in h6], [[at_x1(p) for p in row] for row in hp]
    ident = [[int(i == j) for j in range(3)] for i in range(3)]
    fails = [0, 0, 0]
    total = nondegenerate = 0
    for y in range(size):
        yp = [y ** e for e in range(19)]
        for z in range(size):
            zp = [z ** e for e in range(19)]

            def ev(cl):
                return sum(cf * yp[j] * zp[k] for cf, j, k in cl)
            n = ev(c_n)
            v1 = [ev(q) for q in c_n1]
            v2 = [[ev(q) for q in row] for row in c_n2]
            e = [ev(q) for q in c_e]
            de = [[ev(q) for q in row] for row in c_de]
            v6, w6 = ev(c_c6), [ev(q) for q in c_d6]
            g6 = [[ev(q) for q in row] for row in c_h6]
            gp = [[ev(q) for q in row] for row in c_hp]
            cm = [[0, 0, e[2]], [1, 0, -e[1]], [0, 1, e[0]]]              # companion matrix of R
            cm2 = mm(cm, cm)
            rp = mlin((3, cm2), (-2 * e[0], cm), (e[1], ident))           # R'(cm)
            dm = mm(cm, rp)                                               # rho R'(rho)
            wm = mm(dm, rp)                                               # rho R'(rho)^2
            det_rp, det_d, det_w = det3(rp), det3(dm), det3(wm)
            a_rp, a_d, a_w = adj3(rp), adj3(dm), adj3(wm)
            a_rp2, a_d2 = mm(a_rp, a_rp), mm(a_d, a_d)
            ra = [mlin((-de[0][i], cm2), (de[1][i], cm), (-de[2][i], ident)) for i in range(3)]
            ok = [True, True, True]
            for i in range(3):
                for j in range(i, 3):
                    rr = mm(ra[i], ra[j])
                    if (4 * v1[i] * v1[j] - 3 * n * v2[i][j]) * det_d * det_d != n * n * trace_product(rr, a_d2):
                        ok[0] = False
                    if 18 * g6[i][j] * det_w != 5 * trace_product(rr, a_w):
                        ok[1] = False
                    lhs = det_rp * det_rp * (45 * gp[i][j] - 54 * v6 * g6[i][j] + 45 * w6[i] * w6[j])
                    if lhs != 55 * trace_product(rr, a_rp2):
                        ok[2] = False
            total += 1
            nondegenerate += n != 0 and det_d != 0
            for q in range(3):
                fails[q] += not ok[q]
    print(f"  grid {size} x {size} = {total} points (1, y, z); points with C9 != 0 and det(rho R'(rho)) != 0: {nondegenerate}")
    print(f"  I1 (degree 124): -Hess log C9 = (1/3) [sum_i dlog(rho_i)^2 - dlog(C9)^2]; fails at {fails[0]} points")
    print(f"  I2 (degree 94):  Hess C6 = (5/18) sum_i (d rho_i)^2 / rho_i; fails at {fails[1]} points")
    print(f"  I3 (degree 82):  Hess (C6^2 + 2 C12) = (11/9) sum_i (d rho_i)^2 + (6/5) C6 Hess C6 - (d C6)^2; "
          f"fails at {fails[2]} points")
    assert size >= 125 and fails == [0, 0, 0]


# --------------------------------------------------------------------------------------------
# D. associativity equations T_i adj(G) T_j = T_j adj(G) T_i for a ternary form
# --------------------------------------------------------------------------------------------


def associativity_grid(form, size):
    d = degree(form)
    f1 = [pdiff(form, i) for i in range(3)]
    f2 = [[pdiff(f1[i], j) for j in range(3)] for i in range(3)]
    f3 = [[[pdiff(f2[i][j], k) for k in range(3)] for j in range(3)] for i in range(3)]
    c0, c1 = at_x1(form), [at_x1(p) for p in f1]
    c2 = [[at_x1(p) for p in row] for row in f2]
    c3 = [[[at_x1(p) for p in row] for row in blk] for blk in f3]
    nonzero = nondegenerate = total = 0
    for y in range(size):
        yp = [y ** e for e in range(d + 1)]
        for z in range(size):
            zp = [z ** e for e in range(d + 1)]

            def ev(cl):
                return sum(cf * yp[j] * zp[k] for cf, j, k in cl)
            n = ev(c0)
            v1 = [ev(q) for q in c1]
            v2 = [[ev(q) for q in row] for row in c2]
            v3 = [[[ev(q) for q in row] for row in blk] for blk in c3]
            gm = [[v1[i] * v1[j] - n * v2[i][j] for j in range(3)] for i in range(3)]                # N^2 g
            tm = [[[-(n * n * v3[i][j][k] - n * (v2[i][j] * v1[k] + v2[i][k] * v1[j] + v2[j][k] * v1[i])
                     + 2 * v1[i] * v1[j] * v1[k]) for k in range(3)] for j in range(3)] for i in range(3)]  # N^3 D^3 phi
            ag = adj3(gm)
            bad = False
            for i in range(3):
                ti_ag = mm(tm[i], ag)
                for j in range(i + 1, 3):
                    if mm(ti_ag, tm[j]) != mm(mm(tm[j], ag), tm[i]):
                        bad = True
            total += 1
            nonzero += bad
            nondegenerate += n != 0 and det3(gm) != 0
    return total, nonzero, nondegenerate


def section_d(size):
    print("== D. associativity equations for phi = -log C9: T_i adj(G) T_j = T_j adj(G) T_i, entries of degree 80")
    total, nonzero, nondegenerate = associativity_grid(C9, size)
    print(f"  grid {size} x {size} = {total} points; points with a nonzero entry: {nonzero}; nondegenerate points: {nondegenerate}")
    assert size >= 81 and nonzero == 0
    control = pprod(padd(mono(2, 0, 0), mono(0, 2, 0), -1), padd(mono(0, 2, 0), mono(0, 0, 2), -1),
                    padd(mono(0, 0, 2), mono(2, 0, 0), -1))
    total, nonzero, _ = associativity_grid(control, 7)
    print(f"  control (x^2-y^2)(y^2-z^2)(z^2-x^2), grid 7 x 7: points with a nonzero entry: {nonzero} of {total}")
    assert nonzero > 0


# --------------------------------------------------------------------------------------------
# E. Dunkl form over Q(omega): pairs (a, b) = a + b omega, omega^2 = -1 - omega
# --------------------------------------------------------------------------------------------

W0, W1, WOM, WOM2 = (0, 0), (1, 0), (0, 1), (-1, -1)


def wadd(p, q):
    return (p[0] + q[0], p[1] + q[1])


def wneg(p):
    return (-p[0], -p[1])


def wmul(p, q):
    a, b = p
    c, d = q
    bd = b * d
    return (a * c - bd, a * d + b * c - bd)


def winv(p):
    a, b = p
    n = a * a - a * b + b * b
    return (Fr(a - b) / n, Fr(-b) / n)


def wconj(p):
    return (p[0] - p[1], -p[1])


def wzero(p):
    return p[0] == 0 and p[1] == 0


def wdot(l, v):
    r = W0
    for i in range(3):
        if not wzero(l[i]):
            r = wadd(r, wmul(l[i], v[i]))
    return r


LINES9 = []
for _zeta in (W1, WOM, WOM2):
    LINES9 += [[W1, wneg(_zeta), W0], [W0, W1, wneg(_zeta)], [wneg(_zeta), W0, W1]]
LINES12 = [[W1, W0, W0], [W0, W1, W0], [W0, W0, W1]] + [[W1, p, q] for p in (W1, WOM, WOM2) for q in (W1, WOM, WOM2)]


def dunkl_identity_holds(pt, weight12):
    """sum_{A9} l(u) l(v) l(w) / l(x)^3 == sum_H kappa_H l(u) l(v) / (l(x) l(a_H)) g(a_H, w), all 27 components."""
    lx9 = [wdot(l, pt) for l in LINES9]
    if any(wzero(v) for v in lx9):
        raise ValueError("point on the 9 lines")
    i1 = [winv(v) for v in lx9]
    i2 = [wmul(v, v) for v in i1]
    i3 = [wmul(a, b) for a, b in zip(i2, i1)]
    lhs = [[[W0] * 3 for _ in range(3)] for _ in range(3)]
    for l, cube in zip(LINES9, i3):
        nz = [i for i in range(3) if not wzero(l[i])]
        for i in nz:
            for j in nz:
                lij = wmul(l[i], l[j])
                for k in nz:
                    lhs[i][j][k] = wadd(lhs[i][j][k], wmul(wmul(lij, l[k]), cube))
    rhs = [[[W0] * 3 for _ in range(3)] for _ in range(3)]
    for lines, weight in ((LINES9, Fr(1)), (LINES12, weight12)):
        if weight == 0:
            continue
        for l in lines:
            lx = wdot(l, pt)
            if wzero(lx):
                raise ValueError("point on the arrangement")
            normal = [wconj(t) for t in l]
            la = wdot(l, normal)
            assert la[1] == 0 and la[0] > 0
            coef = wmul(winv(lx), (weight / la[0], 0))
            ga = [W0, W0, W0]                                   # g(a_H, e_k) = sum_{H'} l'_k l'(a_H) / l'(x)^2
            for lp, sq in zip(LINES9, i2):
                w = wmul(wdot(lp, normal), sq)
                for k in range(3):
                    if not wzero(lp[k]):
                        ga[k] = wadd(ga[k], wmul(lp[k], w))
            t = [wmul(coef, ga[k]) for k in range(3)]
            nz = [i for i in range(3) if not wzero(l[i])]
            for i in nz:
                for j in nz:
                    lij = wmul(l[i], l[j])
                    for k in range(3):
                        rhs[i][j][k] = wadd(rhs[i][j][k], wmul(lij, t[k]))
    return all(lhs[i][j][k][0] == rhs[i][j][k][0] and lhs[i][j][k][1] == rhs[i][j][k][1]
               for i in range(3) for j in range(3) for k in range(3))


def section_e(size):
    print("== E. u*v = sum_{9 lines} (l(u) l(v) / l(x)) pi_H(.) + kappa sum_{12 lines} (...), cleared identity of degree 36")
    ys, zs = list(range(2, 2 + size)), list(range(2 + size, 2 + 2 * size))
    for weight in (Fr(-1, 3), Fr(0), Fr(-1)):
        sample = [((1, 0), (y, 0), (z, 0)) for y in ys[:3] for z in zs[:3]]
        hits = sum(dunkl_identity_holds(p, weight) for p in sample)
        print(f"  control, kappa = {weight} on the 12 lines: identity holds at {hits} of {len(sample)} points")
        assert hits == 0
    fails = sum(not dunkl_identity_holds(((1, 0), (y, 0), (z, 0)), Fr(-1, 2)) for y in ys for z in zs)
    print(f"  kappa = -1/2: grid {size} x {size} = {size * size} points (1, y, z), y in [{ys[0]}, {ys[-1]}], "
          f"z in [{zs[0]}, {zs[-1]}], none on the 21 lines; identity fails at {fails} points")
    assert size >= 37 and fails == 0
    complex_points = [((Fr(-2, 5), Fr(1, 3)), (Fr(7, 3), Fr(2, 9)), (Fr(11, 13), Fr(-2, 7))),
                      ((Fr(3), Fr(-1, 2)), (Fr(1, 7), Fr(5)), (Fr(-4, 3), Fr(2, 5)))]
    assert all(dunkl_identity_holds(p, Fr(-1, 2)) for p in complex_points)
    print("  kappa = -1/2 at two non-real points of Q(omega)^3 : True")
    for lines, expected in ((LINES9, 3), (LINES12, 4)):
        total = [[W0] * 3 for _ in range(3)]
        for l in lines:
            normal = [wconj(t) for t in l]
            scale = (Fr(1) / wdot(l, normal)[0], 0)
            for i in range(3):
                for j in range(3):
                    total[i][j] = wadd(total[i][j], wmul(wmul(normal[i], l[j]), scale))
        assert all(total[i][j] == ((expected, 0) if i == j else (0, 0)) for i in range(3) for j in range(3))
    print("  sum of pi_H over the 9 lines = 3 id, over the 12 lines = 4 id : True")


# --------------------------------------------------------------------------------------------
# F. Dunkl connection of D_n (weight k on x_i +- x_j) and B_n (extra weight kp on x_i)
# --------------------------------------------------------------------------------------------


def dunkl_hessian(grad, hess, x, u, v, k, kp):
    """Hess_{D'} f (u, v) = d^2 f(u, v) - df(D'_u v) for constant u, v."""
    n = len(x)
    val = sum(hess[i][j] * u[i] * v[j] for i in range(n) for j in range(n))
    for i in range(n):
        val += kp * u[i] * v[i] / x[i] * grad[i]
        for j in range(i + 1, n):
            for sg in (1, -1):
                val += k * (u[i] + sg * u[j]) / (x[i] + sg * x[j]) * (v[i] + sg * v[j]) / 2 * (grad[i] + sg * grad[j])
    return val


def dunkl_form(x, u, k, kp):
    """Omega(u) = k sum_alpha (alpha(u) / alpha(x)) pi_alpha + kp sum_i (u_i / x_i) E_ii."""
    n = len(x)
    om = [[Fr(0)] * n for _ in range(n)]
    for i in range(n):
        om[i][i] += kp * u[i] / x[i]
        for j in range(i + 1, n):
            for sg in (1, -1):
                c = k * (u[i] + sg * u[j]) / (x[i] + sg * x[j]) / 2
                om[i][i] += c
                om[j][j] += c
                om[i][j] += sg * c
                om[j][i] += sg * c
    return om


def section_f(rnd, draws):
    print("== F. Dunkl Hessians for D_n / B_n at random exact data (x, u, v, k, kp)")
    zero = Fr(0)
    for n in (3, 4):
        ok = [True] * 5
        done = 0
        while done < draws:
            x = [Fr(rnd.randint(1, 30), rnd.randint(1, 9)) * rnd.choice((1, -1)) for _ in range(n)]
            if any(x[i] == x[j] or x[i] == -x[j] for i in range(n) for j in range(i)):
                continue
            done += 1
            u = [Fr(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(n)]
            v = [Fr(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(n)]
            k, kp = Fr(rnd.randint(-7, 7), rnd.randint(1, 9)), Fr(rnd.randint(-7, 7), rnd.randint(1, 9))
            diag = lambda vals: [[vals[i] if i == j else zero for j in range(n)] for i in range(n)]
            p = sum(t * t for t in x)
            # phi = -log(x_1 ... x_n)
            lhs = dunkl_hessian([-1 / t for t in x], diag([1 / (t * t) for t in x]), x, u, v, k, kp)
            rhs = ((1 - kp) * sum(u[i] * v[i] / x[i] ** 2 for i in range(n))
                   - k * sum(u[i] * v[j] / (x[i] * x[j]) for i in range(n) for j in range(n) if i != j))
            ok[0] = ok[0] and lhs == rhs
            # p = sum x_i^2
            lhs = dunkl_hessian([2 * t for t in x], diag([Fr(2)] * n), x, u, v, k, kp)
            ok[1] = ok[1] and lhs == 2 * (1 + (n - 1) * k + kp) * sum(u[i] * v[i] for i in range(n))
            # p4 = sum x_i^4
            lhs = dunkl_hessian([4 * t ** 3 for t in x], diag([12 * t * t for t in x]), x, u, v, k, kp)
            rhs = ((12 + 4 * kp) * sum(x[i] ** 2 * u[i] * v[i] for i in range(n))
                   + 4 * k * (sum(u[i] * v[i] * ((n - 2) * x[i] ** 2 + p) for i in range(n))
                              - sum(x[i] * x[j] * u[i] * v[j] for i in range(n) for j in range(n) if i != j)))
            ok[2] = ok[2] and lhs == rhs
            # D'_u E = (1 - k0) u for E = x, and [Omega(u), Omega(v)] = 0
            om_u, om_v = dunkl_form(x, u, k, kp), dunkl_form(x, v, k, kp)
            k0 = (n - 1) * k + kp
            ok[3] = ok[3] and all(sum(om_u[i][j] * x[j] for j in range(n)) == k0 * u[i] for i in range(n))
            uv = [[sum(om_u[i][q] * om_v[q][j] for q in range(n)) for j in range(n)] for i in range(n)]
            vu = [[sum(om_v[i][q] * om_u[q][j] for q in range(n)) for j in range(n)] for i in range(n)]
            ok[4] = ok[4] and uv == vu
        print(f"  n = {n}, {draws} draws: Hess(-log prod x_i): {ok[0]}; Hess(sum x_i^2): {ok[1]}; Hess(sum x_i^4): {ok[2]}; "
              f"Omega(u) x = k0 u: {ok[3]}; [Omega(u), Omega(v)] = 0: {ok[4]}")
        assert all(ok)
    k, n = Fr(1, 3), 3
    print(f"  n = 3, k = 1/3, kp = 0: eigenvalues of the constant form in ds_i: {1 - (n - 1) * k} (on (1,1,1)), {1 + k} (twice); "
          f"2 (1 + (n-1) k) = {2 * (1 + (n - 1) * k)}; degree n / (1 - (n-1) k) = {n / (1 - (n - 1) * k)}")


# --------------------------------------------------------------------------------------------
# G. signature samples
# --------------------------------------------------------------------------------------------


def log_hessian(form, pt):
    n = peval(form, pt)
    v1 = [peval(pdiff(form, i), pt) for i in range(3)]
    v2 = [[peval(pdiff(pdiff(form, i), j), pt) for j in range(3)] for i in range(3)]
    return [[(v1[i] * v1[j] - n * v2[i][j]) / (n * n) for j in range(3)] for i in range(3)]


def signature(g):
    tr = g[0][0] + g[1][1] + g[2][2]
    m2 = sum(g[i][i] * g[j][j] - g[i][j] * g[j][i] for i in range(3) for j in range(i + 1, 3))
    cf = [x for x in (Fr(1), -tr, m2, -det3(g)) if x != 0]
    pos = sum(1 for i in range(len(cf) - 1) if (cf[i] > 0) != (cf[i + 1] > 0))
    return pos, 3 - pos


def section_g(rnd, samples):
    print("== G. signature of -Hess log at random rational points (samples)")
    tally = {}
    while sum(tally.values()) < samples:
        pt = tuple(Fr(rnd.randint(-60, 60), rnd.randint(1, 20)) for _ in range(3))
        n, c = peval(C9, pt), peval(c12, pt)
        if n == 0 or c == 0:
            continue
        g = log_hessian(C9, pt)
        assert det3(g) == -108 * c / (n * n)
        assert sum(g[i][j] * pt[i] * pt[j] for i in range(3) for j in range(3)) == 9
        key = ("c12 < 0" if c < 0 else "c12 > 0", signature(g))
        tally[key] = tally.get(key, 0) + 1
    for key in sorted(tally):
        print(f"  C9: {key[0]}, signature {key[1]}: {tally[key]} points")
    assert set(tally) <= {("c12 < 0", (3, 0)), ("c12 > 0", (2, 1))}
    tally = {}
    while sum(tally.values()) < samples:
        pt = tuple(Fr(rnd.randint(-40, 40), rnd.randint(1, 12)) for _ in range(3))
        n, nm, xyz = peval(N9, pt), peval(NM, pt), pt[0] * pt[1] * pt[2]
        if n == 0 or nm == 0 or xyz == 0:
            continue
        g = log_hessian(N9, pt)
        s, t = peval(SN, pt), 9 * xyz
        assert det3(g) == 324 * xyz * nm * (s * s + s * t + t * t) / (n * n)
        key = ("xyz Nm > 0" if xyz * nm > 0 else "xyz Nm < 0", signature(g))
        tally[key] = tally.get(key, 0) + 1
    for key in sorted(tally):
        print(f"  (x^3-3y^3)(y^3-3z^3)(9z^3-x^3): {key[0]}, signature {key[1]}: {tally[key]} points")
    assert set(tally) <= {("xyz Nm > 0", (3, 0)), ("xyz Nm < 0", (2, 1))}
    tally = {}
    while sum(tally.values()) < samples // 4:
        pt = tuple(Fr(rnd.randint(-40, 40), rnd.randint(1, 12)) for _ in range(3))
        if peval(NM, pt) == 0:
            continue
        key = signature(log_hessian(NM, pt))
        tally[key] = tally.get(key, 0) + 1
    for key in sorted(tally):
        print(f"  Nm = x^3 + 3y^3 + 9z^3 - 9xyz: signature {key}: {tally[key]} points")
    assert set(tally) == {(2, 1)}


# --------------------------------------------------------------------------------------------
# H. curvature of -Hess log of a weighted product at one rational point (any number of variables)
# --------------------------------------------------------------------------------------------


def inverse(mat):
    n = len(mat)
    a = [list(row) + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(mat)]
    for col in range(n):
        piv = next((r for r in range(col, n) if a[r][col] != 0), None)
        if piv is None:
            raise ZeroDivisionError("degenerate metric")
        a[col], a[piv] = a[piv], a[col]
        iv = 1 / a[col][col]
        a[col] = [v * iv for v in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [v - f * w for v, w in zip(a[r], a[col])]
    return [row[n:] for row in a]


def curvature_entries(factors, pt):
    """Number of nonzero entries of T_i g^{-1} T_j - T_j g^{-1} T_i, phi = -sum_k m_k log P_k."""
    n = len(pt)
    g = [[Fr(0)] * n for _ in range(n)]
    t = [[[Fr(0)] * n for _ in range(n)] for _ in range(n)]
    for poly, m in factors:
        d1 = [pdiff(poly, i) for i in range(n)]
        d2 = [[pdiff(d1[i], j) for j in range(n)] for i in range(n)]
        v = peval(poly, pt)
        if v == 0:
            raise ZeroDivisionError("point on the zero set")
        a = [peval(q, pt) / v for q in d1]
        b = [[peval(d2[i][j], pt) / v for j in range(n)] for i in range(n)]
        for i in range(n):
            for j in range(n):
                g[i][j] += m * (a[i] * a[j] - b[i][j])
                for k in range(n):
                    c = peval(pdiff(d2[i][j], k), pt) / v
                    t[i][j][k] -= m * (c - b[i][j] * a[k] - b[i][k] * a[j] - b[j][k] * a[i] + 2 * a[i] * a[j] * a[k])
    gi = inverse(g)
    count = 0
    for i in range(n):
        ti_g = [[sum(t[i][p][q] * gi[q][r] for q in range(n)) for r in range(n)] for p in range(n)]
        for j in range(i + 1, n):
            tj_g = [[sum(t[j][p][q] * gi[q][r] for q in range(n)) for r in range(n)] for p in range(n)]
            for p in range(n):
                for r in range(n):
                    if sum(ti_g[p][q] * t[j][q][r] for q in range(n)) != sum(tj_g[p][q] * t[i][q][r] for q in range(n)):
                        count += 1
    return count


def fermat_type(m):
    xm, ym, zm = mono(m, 0, 0), mono(0, m, 0), mono(0, 0, m)
    return pprod(padd(xm, ym, -1), padd(ym, zm, -1), padd(zm, xm, -1))


def section_h():
    print("== H. curvature of -Hess log N at the rational point (3/7, 5/11, 13/17) (4 variables: (3/7, 5/11, 13/17, 2/19))")
    pt = (Fr(3, 7), Fr(5, 11), Fr(13, 17))
    reducible = pmul(mono(2, 0, 0), psum(mono(0, 4, 0), mono(0, 1, 3), mono(0, 0, 4, c=2)))
    d3 = fermat_type(2)
    cases = [
        ("xyz", [(XYZ, 1)], True),
        ("Nm = x^3 + 3y^3 + 9z^3 - 9xyz", [(NM, 1)], True),
        ("x^2 (y^4 + y z^3 + 2 z^4)", [(reducible, 1)], True),
        ("C9", [(C9, 1)], True),
        ("(x^3-3y^3)(y^3-3z^3)(9z^3-x^3)", [(N9, 1)], True),
        ("C6", [(C6, 1)], False),
        ("C12", [(C12, 1)], False),
        ("c12 (12 Hesse lines)", [(c12, 1)], False),
        ("C9 c12 (21 lines)", [(C9, 1), (c12, 1)], False),
        ("C9 xyz", [(C9, 1), (XYZ, 1)], False),
        ("(x^2-y^2)(y^2-z^2)(z^2-x^2)", [(d3, 1)], False),
        ("xyz (x^2-y^2)(y^2-z^2)(z^2-x^2)", [(d3, 1), (XYZ, 1)], False),
        ("(x^4-y^4)(y^4-z^4)(z^4-x^4)", [(fermat_type(4), 1)], False),
        ("(x^6-y^6)(y^6-z^6)(z^6-x^6)", [(fermat_type(6), 1)], False),
        ("xyz (x+y+z)", [(XYZ, 1), (psum(mono(1, 0, 0), mono(0, 1, 0), mono(0, 0, 1)), 1)], False),
    ]
    for mu in (Fr(-1), Fr(-2, 3), Fr(-1, 2), Fr(-1, 3), Fr(1, 3), Fr(1, 2), Fr(2)):
        cases.append((f"C9 c12^({mu})", [(C9, 1), (c12, mu)], False))
    for mu in (Fr(-1), Fr(-1, 2), Fr(1, 2), Fr(2)):
        cases.append((f"C9 (xyz)^({mu})", [(C9, 1), (XYZ, mu)], False))
    for label, factors, flat in cases:
        count = curvature_entries(factors, pt)
        print(f"  {label}: {'flat' if count == 0 else 'curved'} ({count} nonzero entries)")
        assert (count == 0) == flat
    cubes = [mono(*[3 if q == i else 0 for q in range(4)]) for i in range(4)]
    g334 = pprod(*[padd(cubes[i], cubes[j], -1) for i in range(4) for j in range(i + 1, 4)])
    xyzw = mono(1, 1, 1, 1)
    pt4 = (Fr(3, 7), Fr(5, 11), Fr(13, 17), Fr(2, 19))
    for label, factors, flat in (("x1 x2 x3 x4", [(xyzw, 1)], True),
                                 ("prod_{i<j<=4} (x_i^3 - x_j^3)", [(g334, 1)], False)):
        count = curvature_entries(factors, pt4)
        print(f"  {label}: {'flat' if count == 0 else 'curved'} ({count} nonzero entries)")
        assert (count == 0) == flat


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seed", type=int, default=1, help="seed of the sample sections F and G")
    parser.add_argument("--samples", type=int, default=400, help="number of sample points per family in section G")
    args = parser.parse_args()
    rnd = random.Random(args.seed)
    section_a()
    section_b()
    section_c(125)
    section_d(81)
    section_e(37)
    section_f(rnd, 40)
    section_g(rnd, args.samples)
    section_h()
    print("all checks passed")


if __name__ == "__main__":
    main()
