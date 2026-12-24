#!/usr/bin/env python3
"""Certificate: four-point radial cone graph (one hidden point, three arms, three terminal edges).

Certified statement (derivation in radial-cone-four-point-bound.md):
  Write each arm a in {A, B, C} as (x_a, 1, z_a) in the radial cone and put
      d = x + 3z + 8,  lam = (x - z)/d,  mu = (x + 3z - 4)/d.
  Let q be the mass of class (2,2,2) after the terminal edges are fitted to the three target pair
  tables, and q_tri the same quantity for the triangle.  If lam_a lam_b <= 1/25 for every pair of arms
  (true for every feasible graph by the product bound T1), then
      q - q_tri >= (1/100) lam_A lam_B lam_C          when max_a lam_a <= 1/5,
      q - q_tri >= (1/400) (1 - lam_A) lam_B lam_C    when lam_A >= 1/5 (A is then the only such arm),
  so q >= q_tri, with equality exactly when some arm is constant (x_a = z_a = 1).

Parts
  E  exact identities with sympy: class structure, the spectral form of the star sum, the two
     factorisations of its triple part, the slice matrix A.
  C  triangle constants with python-flint arb: Krawczyk enclosure of the triangle fit, then
     eta0 = S0^{-1} e_O, w = A eta0, J = diag(1/p0) A S0^{-1}, Pi = J A^T, q_tri.
  B  branch and bound over the two regions with numpy interval arithmetic (outward rounding after every
     operation, log1p enclosed by arb), proving LBn > threshold on every leaf box.
usage: python3 radial-cone-four-point-certificate.py [all|E|C|B1|B2]   (default all; B parts need C first in
the same run, which 'all' does; B1/B2 recompute C themselves)
"""
import sys
import time
import itertools
import numpy as np
import sympy as sp
from flint import arb, arb_mat, ctx

T_START = time.time()
FAILS = []


def check(cond, msg):
    if cond:
        print('  ok  ', msg)
    else:
        print('  FAIL', msg)
        FAILS.append(msg)


# =====================================================================================================
# Part E: exact model and identities
# =====================================================================================================
RAYS = [(c, l) for c in range(3) for l in range(4)]


def rel(r, s):
    return 0 if r == s else (1 if r[0] != s[0] else 2)


CNT, REP = {}, {}
for tr in itertools.product(RAYS, repeat=3):
    k = (rel(tr[0], tr[1]), rel(tr[0], tr[2]), rel(tr[1], tr[2]))
    CNT[k] = CNT.get(k, 0) + 1
    REP.setdefault(k, tr)
CL = sorted(CNT)
NU = [CNT[k] for k in CL]
ID = {k: i for i, k in enumerate(CL)}
E_, FAB, FAC, FBC, O_ = ID[(0, 0, 0)], ID[(0, 2, 2)], ID[(2, 0, 2)], ID[(2, 2, 0)], ID[(2, 2, 2)]
GAB, GAC, GBC = ID[(0, 1, 1)], ID[(1, 0, 1)], ID[(1, 1, 0)]
HAB, HAC, HBC = ID[(2, 1, 1)], ID[(1, 2, 1)], ID[(1, 1, 2)]
KK = ID[(1, 1, 1)]
MT = {(0, 0, 0): 2, (0, 1, 1): -1, (0, 2, 2): 2, (1, 0, 1): -1, (1, 1, 0): -1, (1, 1, 1): 2, (1, 1, 2): -1,
      (1, 2, 1): -1, (2, 0, 2): 2, (2, 1, 1): -1, (2, 2, 0): 2, (2, 2, 2): 2}
NT = {(0, 0, 0): (18, 18, 18), (0, 1, 1): (0, 0, -9), (0, 2, 2): (-6, -6, 18), (1, 0, 1): (0, -9, 0),
      (1, 1, 0): (-9, 0, 0), (1, 1, 1): (0, 0, 0), (1, 1, 2): (3, 0, 0), (1, 2, 1): (0, 3, 0),
      (2, 0, 2): (-6, 18, -6), (2, 1, 1): (0, 0, 3), (2, 2, 0): (18, -6, -6), (2, 2, 2): (-6, -6, -6)}
LT = {(0, 0, 0): 54, (0, 1, 1): 0, (0, 2, 2): -18, (1, 0, 1): 0, (1, 1, 0): 0, (1, 1, 1): 0, (1, 1, 2): 0,
      (1, 2, 1): 0, (2, 0, 2): -18, (2, 1, 1): 0, (2, 2, 0): -18, (2, 2, 2): 18}
QHAT_TERMS = {}
A_INT = None


def part_E():
    global QHAT_TERMS, A_INT
    print('Part E: exact identities')
    check(NU == [12, 96, 36, 96, 96, 384, 288, 288, 36, 288, 36, 72] and sum(NU) == 1728,
          'twelve classes with counts 12,96,36,96,96,384,288,288,36,288,36,72')
    inv = True
    for tr in itertools.product(RAYS, repeat=3):
        k = (rel(tr[0], tr[1]), rel(tr[0], tr[2]), rel(tr[1], tr[2]))
        pat = sorted((rel(h, tr[0]), rel(h, tr[1]), rel(h, tr[2])) for h in RAYS)
        pat0 = sorted((rel(h, REP[k][0]), rel(h, REP[k][1]), rel(h, REP[k][2])) for h in RAYS)
        inv &= (pat == pat0)
    check(inv, 'star sum depends on the terminal triple only through its class')
    # kernel in spectral form: w(rel) = (d/12) kappa(rel)
    x, z = sp.symbols('x z', positive=True)
    d = x + 3 * z + 8
    lam, mu = (x - z) / d, (x + 3 * z - 4) / d

    def kap(r, l, m):
        Bc = 1 if r in (0, 2) else 0
        Ic = 1 if r == 0 else 0
        return 1 + m * (3 * Bc - 1) + l * (12 * Ic - 3 * Bc)

    okk = all(sp.simplify(d / 12 * kap(r, lam, mu) - val) == 0 for r, val in ((0, x), (1, 1), (2, z)))
    check(okk, '(d/12) kappa(rel) = (x, 1, z) for rel = (0, 1, 2) with lam, mu as defined')
    lA, lB, lC, mA, mB, mC = sp.symbols('lA lB lC mA mB mC')
    g = {}
    for k in CL:
        tr = REP[k]
        g[k] = sp.expand(sp.Rational(1, 12) * sum(
            kap(rel(h, tr[0]), lA, mA) * kap(rel(h, tr[1]), lB, mB) * kap(rel(h, tr[2]), lC, mC) for h in RAYS))

    def pif(r, la, lb, ma, mb):
        return {0: 9 * la * lb + 2 * ma * mb, 2: -3 * la * lb + 2 * ma * mb, 1: -ma * mb}[r]

    def omega(k):
        return (MT[k] * mA * mB * mC + NT[k][0] * mA * lB * lC + NT[k][1] * mB * lA * lC
                + NT[k][2] * mC * lA * lB + LT[k] * lA * lB * lC)

    oks = all(sp.expand(g[k] - (1 + pif(k[0], lA, lB, mA, mB) + pif(k[1], lA, lC, mA, mC)
                                + pif(k[2], lB, lC, mB, mC) + omega(k))) == 0 for k in CL)
    check(oks, 'g_r = 144 s_r/(d_A d_B d_C) = 1 + pi_AB + pi_AC + pi_BC + omega_r (spectral tables)')
    # region I factorisation: mu_a = s_a lam_a
    sA, sB, sC = sp.symbols('sA sB sC')
    sub1 = {mA: sA * lA, mB: sB * lB, mC: sC * lC}
    P3 = lA * lB * lC

    def cp(r, ss):
        return {0: 9 + 2 * ss, 2: -3 + 2 * ss, 1: -ss}[r]

    ok1 = True
    for k in CL:
        cAB, cAC, cBC = cp(k[0], sA * sB), cp(k[1], sA * sC), cp(k[2], sB * sC)
        Wr = MT[k] * sA * sB * sC + NT[k][0] * sA + NT[k][1] * sB + NT[k][2] * sC + LT[k]
        Nt = Wr - lA * cAB * cAC - lB * cAB * cBC - lC * cAC * cBC - P3 * cAB * cAC * cBC
        Dp = (1 + lA * lB * cAB) * (1 + lA * lC * cAC) * (1 + lB * lC * cBC)
        prod_pi = (1 + pif(k[0], lA, lB, mA, mB)) * (1 + pif(k[1], lA, lC, mA, mC)) * (1 + pif(k[2], lB, lC, mB, mC))
        ok1 &= sp.expand(prod_pi.subs(sub1) - Dp) == 0
        ok1 &= sp.expand(g[k].subs(sub1) - prod_pi.subs(sub1) - P3 * Nt) == 0
    check(ok1, 'region I: g_r = prod_ab (1+pi_ab) * (1 + P3 Ntil_r / D_r), D_r = prod_ab (1+pi_ab)')
    # region II factorisation: lam_A = 1 - al, mu_A = 1 - al sg
    al, sg = sp.symbols('al sg')
    sub2 = {lA: 1 - al, mA: 1 - al * sg, mB: sB * lB, mC: sC * lC}
    ok2 = True
    QHAT_TERMS = {}
    for k in CL:
        R = sp.expand((g[k] - (1 + pif(k[0], lA, lB, mA, mB)) * (1 + pif(k[1], lA, lC, mA, mC))).subs(sub2))
        q, rem = sp.div(sp.Poly(R, al, sg, lB, sB, lC, sC), sp.Poly(al * lB * lC, al, sg, lB, sB, lC, sC))
        ok2 &= rem.is_zero
        qe = q.as_expr()
        ok2 &= not (qe.has(lB) or qe.has(lC))
        pq = sp.Poly(qe, al, sg, sB, sC)
        QHAT_TERMS[k] = [(tuple(m), int(c)) for m, c in zip(pq.monoms(), pq.coeffs())]
        ok2 &= all(c == int(c) for c in pq.coeffs())
    check(ok2, 'region II: g_r - (1+pi_AB)(1+pi_AC) = al lam_B lam_C Qhat_r with Qhat_r in Z[al, sg, sB, sC]')
    # pair factors depend on one pair coordinate only (structural: pif(k[p], ...) uses k[p] only)
    # slice directions
    T = [[int(k[p] == 0) for p in range(3)] + [int(k[p] == 2) for p in range(3)] for k in CL]
    Bm = sp.Matrix([[1] + t for t in T])
    A = sp.zeros(12, 5)
    for col, (top, bots) in enumerate([(E_, (GAB, GAC, GBC)), (FAB, (GAB, HAC, HBC)), (FAC, (GAC, HAB, HBC)),
                                       (FBC, (GBC, HAB, HAC)), (O_, (HAB, HAC, HBC))]):
        A[top, col] += 1
        A[KK, col] += 2
        for b in bots:
            A[b, col] -= 1
    check((A.T * Bm) == sp.zeros(5, 7) and A.rank() == 5 and Bm.rank() == 7,
          'A^T [1, T] = 0, rank A = 5, rank [1, T] = 7 (A spans the tangent space of the slice)')
    check(list(A[O_, :]) == [0, 0, 0, 0, 1], 'row O of A is e_O (only the y_O direction moves class O)')
    A_INT = np.array(A.tolist(), dtype=float)


# =====================================================================================================
# Part C: triangle constants (ball arithmetic)
# =====================================================================================================
CONST = {}


def part_C():
    print('Part C: triangle constants')
    ctx.prec = 200
    n0 = [sum(1 for p in range(3) if k[p] == 0) for k in CL]
    n2 = [sum(1 for p in range(3) if k[p] == 2) for k in CL]
    tgt0, tgt2 = arb(69) / 200, arb(27) / 40

    def moments(u, v):
        wts = [arb(NU[i]) * (u * n0[i] + v * n2[i]).exp() for i in range(12)]
        Zs = sum(wts)
        p = [w_ / Zs for w_ in wts]
        m0 = sum(p[i] * n0[i] for i in range(12))
        m2 = sum(p[i] * n2[i] for i in range(12))
        c00 = sum(p[i] * n0[i] * n0[i] for i in range(12)) - m0 * m0
        c02 = sum(p[i] * n0[i] * n2[i] for i in range(12)) - m0 * m2
        c22 = sum(p[i] * n2[i] * n2[i] for i in range(12)) - m2 * m2
        return p, m0, m2, c00, c02, c22

    u, v = arb('0.3'), arb('-0.1')
    for _ in range(80):
        _, m0, m2, c00, c02, c22 = moments(u, v)
        f0, f2 = (m0 - tgt0).mid(), (m2 - tgt2).mid()
        a, b, dd = c00.mid(), c02.mid(), c22.mid()
        det = a * dd - b * b
        du, dv = ((dd * f0 - b * f2) / det).mid(), ((-b * f0 + a * f2) / det).mid()
        u, v = (u - du).mid(), (v - dv).mid()
        if abs(float(du)) + abs(float(dv)) < 1e-55:
            break
    r = arb('1e-30')
    U, Vb = arb(u.mid(), r), arb(v.mid(), r)
    _, m0c, m2c, c00, c02, c22 = moments(u, v)
    a, b, dd = float(c00.mid()), float(c02.mid()), float(c22.mid())
    det = a * dd - b * b
    Cm = [[arb(dd / det), arb(-b / det)], [arb(-b / det), arb(a / det)]]
    _, _, _, J00, J02, J22 = moments(U, Vb)
    F0, F2 = m0c - tgt0, m2c - tgt2
    M = [[1 - (Cm[0][0] * J00 + Cm[0][1] * J02), -(Cm[0][0] * J02 + Cm[0][1] * J22)],
         [-(Cm[1][0] * J00 + Cm[1][1] * J02), 1 - (Cm[1][0] * J02 + Cm[1][1] * J22)]]
    dU, dV = U - u, Vb - v
    Ku = u - (Cm[0][0] * F0 + Cm[0][1] * F2) + M[0][0] * dU + M[0][1] * dV
    Kv = v - (Cm[1][0] * F0 + Cm[1][1] * F2) + M[1][0] * dU + M[1][1] * dV
    okK = (Ku.lower() > U.lower()) and (Ku.upper() < U.upper()) and (Kv.lower() > Vb.lower()) and (Kv.upper() < Vb.upper())
    check(bool(okK), 'Krawczyk: unique triangle fit (log X, log Z) in a box of radius 1e-30')
    p0, _, _, _, _, _ = moments(Ku, Kv)
    okm = True
    for pp in range(3):
        s0 = sum(p0[i] for i in range(12) if CL[i][pp] == 0)
        s2 = sum(p0[i] for i in range(12) if CL[i][pp] == 2)
        okm &= (s0 - arb(23) / 200).contains(0) and (s2 - arb(9) / 40).contains(0)
    check(okm, 'triangle law reproduces P(same ray) = 23/200, P(same coset, other ray) = 9/40 for every pair')
    print('     X_tri =', Ku.exp(), '\n     Z_tri =', Kv.exp())
    print('     q_tri =', p0[O_])
    Aa = arb_mat([[int(A_INT[i, j]) for j in range(5)] for i in range(12)])
    Dinv = arb_mat(12, 12)
    for i in range(12):
        Dinv[i, i] = 1 / p0[i]
    S0 = Aa.transpose() * Dinv * Aa
    S0i = S0.inv()
    eta0 = S0i * arb_mat([[0], [0], [0], [0], [1]])
    w = Aa * eta0
    J = Dinv * Aa * S0i
    Pi = J * Aa.transpose()
    # the triangle law has L = A^T log(p0/nu) = 0
    Lz = Aa.transpose() * arb_mat([[(p0[i] / NU[i]).log()] for i in range(12)])
    check(all(Lz[i, 0].contains(0) for i in range(5)), 'triangle law: A^T log(p0/nu) = 0 (enclosure contains 0)')

    def flo(x_):
        f = float(x_.mid() - x_.rad())
        while arb(f) > x_.lower():
            f = np.nextafter(f, -np.inf)
        return np.nextafter(f, -np.inf)

    def fhi(x_):
        f = float(x_.mid() + x_.rad())
        while arb(f) < x_.upper():
            f = np.nextafter(f, np.inf)
        return np.nextafter(f, np.inf)

    def mat_iv(M_, rows, cols):
        return (np.array([[flo(M_[i, j]) for j in range(cols)] for i in range(rows)]),
                np.array([[fhi(M_[i, j]) for j in range(cols)] for i in range(rows)]))

    CONST['eta'] = mat_iv(eta0, 5, 1)
    CONST['w'] = mat_iv(w, 12, 1)
    CONST['J'] = mat_iv(J, 12, 5)
    CONST['Pi'] = mat_iv(Pi, 12, 12)
    CONST['q'] = (flo(p0[O_]), fhi(p0[O_]))
    wl, wh = CONST['w']
    check(all((wl[i, 0] > 0) or (wh[i, 0] < 0) for i in range(12)), 'every w_k has a certified sign')
    neg = [''.join(map(str, CL[i])) for i in range(12) if wh[i, 0] < 0]
    print('     classes with w_k < 0:', neg)
    print('     eta0 =', [eta0[i, 0].str(12) for i in range(5)])


# =====================================================================================================
# Part B: interval arithmetic and branch and bound
# =====================================================================================================
NINF, PINF = -np.inf, np.inf


def dn(x):
    return np.nextafter(x, NINF)


def up(x):
    return np.nextafter(x, PINF)


RIG = True   # log1p enclosed by arb (rigorous); False only for fast exploratory runs


def log1p_iv(x):
    """enclosure (lo, hi) of log1p at float points x (x > -1)"""
    x = np.asarray(x, float)
    if not RIG:
        f = np.log1p(x)
        e = np.abs(f) * 1e-15 + 1e-300
        return f - e, f + e
    flat = x.ravel()
    good = (flat > -1.0) & np.isfinite(flat)
    uniq, inv = np.unique(flat[good], return_inverse=True)
    ctx.prec = 64
    los, his = [], []
    for v in uniq.tolist():
        a_ = arb(v).log1p()                      # v is a double, converted exactly
        los.append(float(a_.lower()))            # nearest double to the lower endpoint
        his.append(float(a_.upper()))
    lo_u = np.nextafter(np.array(los, float), NINF)   # one step outward covers the conversion
    hi_u = np.nextafter(np.array(his, float), PINF)
    lo = np.full(flat.shape, np.nan)
    hi = np.full(flat.shape, np.nan)
    lo[good] = lo_u[inv]
    hi[good] = hi_u[inv]
    return lo.reshape(x.shape), hi.reshape(x.shape)


def imul(alo, ahi, blo, bhi):
    p1, p2, p3, p4 = alo * blo, alo * bhi, ahi * blo, ahi * bhi
    return (dn(np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))),
            up(np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))))


def iadd(alo, ahi, blo, bhi):
    return dn(alo + blo), up(ahi + bhi)


def isub(alo, ahi, blo, bhi):
    return dn(alo - bhi), up(ahi - blo)


def idiv(alo, ahi, blo, bhi):
    bad = (blo <= 0) & (bhi >= 0)
    blo_ = np.where(bad, 1.0, blo)
    bhi_ = np.where(bad, 1.0, bhi)
    r1, r2, r3, r4 = alo / blo_, alo / bhi_, ahi / blo_, ahi / bhi_
    lo = np.where(bad, NINF, dn(np.minimum(np.minimum(r1, r2), np.minimum(r3, r4))))
    hi = np.where(bad, PINF, up(np.maximum(np.maximum(r1, r2), np.maximum(r3, r4))))
    return lo, hi


def iscale(c, alo, ahi):
    return (dn(c * alo), up(c * ahi)) if c >= 0 else (dn(c * ahi), up(c * alo))


def psi_pt(y, sgn):
    """bound of psi(y) = log(1+y)/y at float points; sgn -1 lower, +1 upper"""
    y = np.asarray(y, float)
    small = np.abs(y) < 1e-3
    ys = np.where(small, y, 0.0)
    S = np.zeros_like(ys)
    for nn in range(6, -1, -1):
        S = S * (-ys) + 1.0 / (nn + 1)
    R = np.abs(ys) ** 7 / (8 * (1 - np.abs(ys))) + 1e-15
    yb = np.where(small | ~(y > -1), 0.5, y)
    llo, lhi = log1p_iv(yb)
    qlo, qhi = idiv(llo, lhi, yb, yb)
    val = np.where(small, S + sgn * R, qlo if sgn < 0 else qhi)
    return np.where(y > -1, val, np.nan)


def dpsi_pt(y, sgn):
    """bound of psi'(y) = (y/(1+y) - log1p(y))/y^2 at float points"""
    y = np.asarray(y, float)
    small = np.abs(y) < 1e-3
    ys = np.where(small, y, 0.0)
    S = np.zeros_like(ys)
    for nn in range(8, 0, -1):
        S = S * ys + ((-1) ** nn) * nn / (nn + 1)
    R = np.abs(ys) ** 8 / (1 - np.abs(ys)) + 1e-14
    yb = np.where(small | ~(y > -1), 0.5, y)
    tlo, thi = idiv(yb, yb, *iadd(yb, yb, 1.0, 1.0))
    llo, lhi = log1p_iv(yb)
    nlo, nhi = isub(tlo, thi, llo, lhi)
    y2lo, y2hi = imul(yb, yb, yb, yb)
    qlo, qhi = idiv(nlo, nhi, y2lo, y2hi)
    val = np.where(small, S + sgn * R, qlo if sgn < 0 else qhi)
    return np.where(y > -1, val, np.nan)


def chit_pt(x, sgn):
    """bound of chit(x) = (x - log1p(x))/x^2 (decreasing on (-1, inf)) at float points"""
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-3
    xs = np.where(small, x, 0.0)
    S = 0.5 - xs / 3 + xs * xs / 4
    R = np.abs(xs) ** 3 / (5 * (1 - np.abs(xs))) + 1e-15
    xb = np.where(small | ~(x > -1), 0.5, x)
    llo, lhi = log1p_iv(xb)
    nlo, nhi = isub(xb, xb, llo, lhi)
    x2lo, x2hi = imul(xb, xb, xb, xb)
    qlo, qhi = idiv(nlo, nhi, x2lo, x2hi)
    val = np.where(small, S + sgn * R, qlo if sgn < 0 else qhi)
    return np.where(x > -1, val, np.nan)


class D:
    """interval value with interval gradient"""
    __slots__ = ('lo', 'hi', 'glo', 'ghi')

    def __init__(self, lo, hi, glo, ghi):
        self.lo, self.hi, self.glo, self.ghi = lo, hi, glo, ghi

    def __add__(self, o):
        if isinstance(o, (int, float)):
            lo, hi = iadd(self.lo, self.hi, float(o), float(o))
            return D(lo, hi, self.glo, self.ghi)
        lo, hi = iadd(self.lo, self.hi, o.lo, o.hi)
        glo, ghi = iadd(self.glo, self.ghi, o.glo, o.ghi)
        return D(lo, hi, glo, ghi)

    __radd__ = __add__

    def __neg__(self):
        return D(-self.hi, -self.lo, -self.ghi, -self.glo)

    def __sub__(self, o):
        return self + (-float(o)) if isinstance(o, (int, float)) else self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def scale(self, c):
        lo, hi = iscale(float(c), self.lo, self.hi)
        glo, ghi = iscale(float(c), self.glo, self.ghi)
        return D(lo, hi, glo, ghi)

    def __mul__(self, o):
        if isinstance(o, (int, float)):
            return self.scale(o)
        lo, hi = imul(self.lo, self.hi, o.lo, o.hi)
        a1 = imul(self.lo[:, None], self.hi[:, None], o.glo, o.ghi)
        a2 = imul(o.lo[:, None], o.hi[:, None], self.glo, self.ghi)
        glo, ghi = iadd(*a1, *a2)
        return D(lo, hi, glo, ghi)

    __rmul__ = __mul__

    def __truediv__(self, o):
        qlo, qhi = idiv(self.lo, self.hi, o.lo, o.hi)
        t = imul(qlo[:, None], qhi[:, None], o.glo, o.ghi)
        nlo, nhi = isub(self.glo, self.ghi, *t)
        glo, ghi = idiv(nlo, nhi, o.lo[:, None], o.hi[:, None])
        return D(qlo, qhi, glo, ghi)

    def psi(self):
        lo, hi = psi_pt(self.hi, -1), psi_pt(self.lo, +1)          # psi decreasing
        dlo, dhi = dpsi_pt(self.lo, -1), dpsi_pt(self.hi, +1)      # psi' increasing (psi convex)
        glo, ghi = imul(dlo[:, None], dhi[:, None], self.glo, self.ghi)
        return D(lo, hi, glo, ghi)


class V:
    """interval value"""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, o):
        if isinstance(o, (int, float)):
            return V(*iadd(self.lo, self.hi, float(o), float(o)))
        return V(*iadd(self.lo, self.hi, o.lo, o.hi))

    __radd__ = __add__

    def __neg__(self):
        return V(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-float(o)) if isinstance(o, (int, float)) else self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def scale(self, c):
        return V(*iscale(float(c), self.lo, self.hi))

    def __mul__(self, o):
        if isinstance(o, (int, float)):
            return self.scale(o)
        return V(*imul(self.lo, self.hi, o.lo, o.hi))

    __rmul__ = __mul__

    def __truediv__(self, o):
        return V(*idiv(self.lo, self.hi, o.lo, o.hi))

    def psi(self):
        return V(psi_pt(self.hi, -1), psi_pt(self.lo, +1))


def make_vars(lo, hi, cls):
    n, nv = lo.shape
    if cls is V:
        return [V(lo[:, i].copy(), hi[:, i].copy()) for i in range(nv)]
    out = []
    for i in range(nv):
        g = np.zeros((n, nv))
        g[:, i] = 1.0
        out.append(D(lo[:, i].copy(), hi[:, i].copy(), g, g.copy()))
    return out


def cpair(r, ss):
    if r == 0:
        return ss.scale(2) + 9.0
    if r == 2:
        return ss.scale(2) - 3.0
    return -ss


def Lv_from_I(It):
    out = []
    AT = A_INT.T
    for row in range(5):
        acc = None
        for kk in range(12):
            c = AT[row, kk]
            if c == 0:
                continue
            term = It[kk] if c == 1 else (-It[kk] if c == -1 else It[kk].scale(c))
            acc = term if acc is None else acc + term
        out.append(acc)
    return out


def region1(vs):
    """v = (lamA, lamB, lamC, sA, sB, sC); returns Ltil (5 objects), P = lamA lamB lamC"""
    lA, lB, lC, sA, sB, sC = vs
    ssAB, ssAC, ssBC = sA * sB, sA * sC, sB * sC
    sss = ssAB * sC
    P = lA * lB * lC
    lAB, lAC, lBC = lA * lB, lA * lC, lB * lC
    cAB = {r: cpair(r, ssAB) for r in (0, 1, 2)}
    cAC = {r: cpair(r, ssAC) for r in (0, 1, 2)}
    cBC = {r: cpair(r, ssBC) for r in (0, 1, 2)}
    It = []
    for k in CL:
        a, b, c = cAB[k[0]], cAC[k[1]], cBC[k[2]]
        Wr = sss.scale(MT[k]) + sA.scale(NT[k][0]) + sB.scale(NT[k][1]) + sC.scale(NT[k][2]) + float(LT[k])
        ab = a * b
        Nt = Wr - lA * ab - lB * (a * c) - lC * (b * c) - P * (ab * c)
        Den = ((lAB * a) + 1.0) * ((lAC * b) + 1.0) * ((lBC * c) + 1.0)
        x = Nt / Den
        It.append(x * (P * x).psi())
    return Lv_from_I(It), P


def region2(vs):
    """v = (al, sg, lamB, sB, lamC, sC), arm A = (1 - al, 1 - al sg); returns Lhat, P = al lamB lamC"""
    al, sg, lB, sB, lC, sC = vs
    lA = 1.0 - al
    mA = 1.0 - al * sg
    P = al * lB * lC
    sBm, sCm = sB * mA, sC * mA
    eB = {0: lA.scale(9) + sBm.scale(2), 2: lA.scale(-3) + sBm.scale(2), 1: -sBm}
    eC = {0: lA.scale(9) + sCm.scale(2), 2: lA.scale(-3) + sCm.scale(2), 1: -sCm}
    fB = {r: (lB * eB[r]) + 1.0 for r in (0, 1, 2)}
    fC = {r: (lC * eC[r]) + 1.0 for r in (0, 1, 2)}
    base = (al, sg, sB, sC)
    powc = {}

    def pw(i, e):
        if (i, e) not in powc:
            powc[(i, e)] = base[i] if e == 1 else pw(i, e - 1) * base[i]
        return powc[(i, e)]

    It = []
    for k in CL:
        q, const = None, 0.0
        for mon, coef in QHAT_TERMS[k]:
            t = None
            for i, e in enumerate(mon):
                if e:
                    t = pw(i, e) if t is None else t * pw(i, e)
            if t is None:
                const += coef
                continue
            t = t.scale(coef)
            q = t if q is None else q + t
        if const:
            q = q + const
        x = q / (fB[k[0]] * fC[k[1]])
        It.append(x * (P * x).psi())
    return Lv_from_I(It), P


def cmul(x, clo, chi):
    n = x.lo.shape[0]
    a, b = np.full(n, clo), np.full(n, chi)
    lo, hi = imul(x.lo, x.hi, a, b)
    if isinstance(x, D):
        return D(lo, hi, *imul(x.glo, x.ghi, a[:, None], b[:, None]))
    return V(lo, hi)


class Box:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi


def mv_enclosure(Lmid, Dobj, rr):
    plo, phi_ = imul(Dobj.glo, Dobj.ghi, -rr, rr)
    s_lo = dn(plo.sum(1) - np.abs(plo).sum(1) * 1e-15)
    s_hi = up(phi_.sum(1) + np.abs(phi_).sum(1) * 1e-15)
    return Box(np.maximum(dn(Lmid.lo + s_lo), Dobj.lo), np.minimum(up(Lmid.hi + s_hi), Dobj.hi))


def phis_up(d, P, rig=True):
    """upper bound of phi(P d)/P = P d^2 chit(P d)"""
    global RIG
    keep = RIG
    RIG = keep and rig
    try:
        return up(up(P * up(d * d)) * chit_pt(dn(P * d), +1))
    finally:
        RIG = keep


def phis_lo(d, P):
    return np.maximum(dn(dn(P * dn(d * d)) * chit_pt(up(P * d), -1)), 0.0)


def signed_corr(Lt, Plo, Phi):
    """lower bound of sum_k w_k phi(P delta_k)/P over the box, via a verified invariant box"""
    J_LO, J_HI = CONST['J']
    PI_PLUS = np.maximum(CONST['Pi'][1], 0.0)
    PI_MINUS = np.minimum(CONST['Pi'][0], 0.0)
    W_LO = CONST['w'][0][:, 0]
    W_HI = CONST['w'][1][:, 0]
    NEG = np.where(W_HI < 0)[0]
    POS = np.where(W_LO > 0)[0]
    n = Phi.shape[0]
    jl_lo = np.zeros((n, 12))
    jl_hi = np.zeros((n, 12))
    for k in range(12):
        slo, shi = np.zeros(n), np.zeros(n)
        for j in range(5):
            slo, shi = iadd(slo, shi, *imul(Lt[j].lo, Lt[j].hi, np.full(n, J_LO[k, j]), np.full(n, J_HI[k, j])))
        jl_lo[:, k], jl_hi[:, k] = slo, shi
    l0lo, l0hi = np.minimum(jl_lo, 0.0), np.maximum(jl_hi, 0.0)
    elo, ehi = l0lo.copy(), l0hi.copy()
    P = Phi[:, None]
    active = np.ones(n, bool)
    with np.errstate(all='ignore'):
        for _ in range(80):          # candidate search (not part of the proof)
            idx = np.where(active)[0]
            if idx.size == 0:
                break
            Pa = P[idx]
            okd = (Pa * elo[idx] > -0.9).all(1) & np.isfinite(ehi[idx]).all(1) & (Pa * ehi[idx] < 50).all(1)
            a_ = np.where(okd[:, None], elo[idx], 0.0)
            b_ = np.where(okd[:, None], ehi[idx], 0.0)
            pm = np.maximum(phis_up(a_, Pa, False), phis_up(b_, Pa, False))
            nlo = l0lo[idx] + pm @ PI_MINUS.T
            nhi = l0hi[idx] + pm @ PI_PLUS.T
            dlt = np.maximum(np.abs(nlo - elo[idx]).max(1), np.abs(nhi - ehi[idx]).max(1))
            scl = np.maximum(np.abs(nlo).max(1), np.abs(nhi).max(1))
            elo[idx] = np.where(okd[:, None], nlo, NINF)
            ehi[idx] = np.where(okd[:, None], nhi, PINF)
            done = (~okd) | (dlt <= 1e-12 * np.maximum(scl, 1e-300))
            active[idx[done]] = False
        scale = np.maximum(np.abs(elo).max(1), np.abs(ehi).max(1))[:, None]
        tlo = dn(elo * (1 + 1e-9) - 1e-9 * scale - 1e-300)
        thi = up(ehi * (1 + 1e-9) + 1e-9 * scale + 1e-300)
        dom = (dn(P * tlo) > -0.999).all(1) & np.isfinite(tlo).all(1) & np.isfinite(thi).all(1)
        tlo = np.where(dom[:, None], tlo, 0.0)
        thi = np.where(dom[:, None], thi, 0.0)
        # proof step 1: the box [tlo, thi] (contains 0) is mapped strictly into itself
        pm = np.maximum(phis_up(tlo, P), phis_up(thi, P))
        mlo = dn(pm @ PI_MINUS.T) * (1 + 1e-14)
        mhi = up(pm @ PI_PLUS.T) * (1 + 1e-14)
        ok = dom & np.all(dn(l0lo + mlo) > tlo, axis=1) & np.all(up(l0hi + mhi) < thi, axis=1)
        # proof step 2: delta-tilde(1) lies in E1; bound the remainder sum
        e1lo = np.maximum(dn(jl_lo + mlo), tlo)
        e1hi = np.minimum(up(jl_hi + mhi), thi)
        pmax1 = np.maximum(phis_up(e1lo, P), phis_up(e1hi, P))
        c0 = (e1lo <= 0) & (e1hi >= 0)
        dnear = np.where(e1lo > 0, e1lo, e1hi)
        pmin1 = np.where(c0, 0.0, phis_lo(dnear, Plo[:, None]))
        neg_hi = up(up(pmax1[:, NEG] @ (-W_LO[NEG])) * (1 + 1e-14))
        pos_lo = dn(dn(pmin1[:, POS] @ W_LO[POS]) * (1 - 1e-14))
        val = np.where(ok, dn(pos_lo - neg_hi), NINF)
    return val, ok, (tlo, thi)


REGION = {1: region1, 2: region2}


def evaluate(lo, hi, region):
    f = REGION[region]
    n, nv = lo.shape
    ETA_LO, ETA_HI = CONST['eta'][0][:, 0], CONST['eta'][1][:, 0]
    with np.errstate(all='ignore'):
        Ld, Pd = f(make_vars(lo, hi, D))
        md = None
        for j in range(5):
            t = cmul(Ld[j], ETA_LO[j], ETA_HI[j])
            md = t if md is None else md + t
        glo, ghi = md.glo, md.ghi
        inc, dec = glo > 0, ghi < 0
        mono = inc | dec
        cpt = np.where(inc, lo, np.where(dec, hi, (lo + hi) / 2))
        rad = np.maximum(up(cpt - lo), up(hi - cpt))
        Lp, _ = f(make_vars(cpt, cpt, V))
        mp = None
        for j in range(5):
            t = cmul(Lp[j], ETA_LO[j], ETA_HI[j])
            mp = t if mp is None else mp + t
        gmax = np.maximum(np.abs(glo), np.abs(ghi))
        pen = np.where(mono, 0.0, up(gmax * rad))
        main_lo = np.maximum(dn(mp.lo - up(pen.sum(1) * (1 + 1e-14))), md.lo)
        mid = (lo + hi) / 2
        rr = np.maximum(up(mid - lo), up(hi - mid))
        Lm, _ = f(make_vars(mid, mid, V))
        Lbox = [mv_enclosure(Lm[j], Ld[j], rr) for j in range(5)]
        Phi = Pd.hi
        Plo = np.maximum(Pd.lo, 0.0)
        cval, ok, ebox = signed_corr(Lbox, Plo, Phi)
        lbn = dn(main_lo + cval)
        good = ok & np.isfinite(lbn) & np.isfinite(main_lo) & (Plo >= 0)
        lbn = np.where(good, lbn, NINF)
        # split scores (heuristic, does not affect validity)
        J_HI = CONST['J'][1]
        gL = np.zeros((n, nv))
        for j in range(5):
            gj = np.maximum(np.abs(Ld[j].glo), np.abs(Ld[j].ghi))
            gL += np.where(np.isfinite(gj), gj, 1e6) * np.abs(J_HI[:, j]).max()
        bt = np.maximum(np.abs(ebox[0]), np.abs(ebox[1]))
        W_HI = CONST['w'][1][:, 0]
        NEG = np.where(W_HI < 0)[0]
        wsum = np.where(np.isfinite(bt[:, NEG]), bt[:, NEG], 0) @ (-CONST['w'][0][NEG, 0])
        Pf = np.where(np.isfinite(Phi), Phi, 1.0)
        gP = np.maximum(np.abs(Pd.glo), np.abs(Pd.ghi))
        cf = np.where(np.isfinite(cval), -cval, 0.0)
        sens = gL * (2 * Pf * wsum)[:, None] + gP * (np.maximum(cf, 0) / np.maximum(Pf, 1e-300))[:, None]
        r = (hi - lo) / 2
        score_main = r * (np.where(mono, 0.0, np.where(np.isfinite(gmax), gmax, 1e6)) + sens)
        score = np.where((~ok)[:, None], r * gL, score_main)
    return lbn, score


CAP = 0.04 * (1 + 1e-9)     # > 1/25


def initial(region):
    if region == 1:
        los, his = [], []
        for bits in itertools.product((0, 1), repeat=6):
            l = [0.1 * bits[0], 0.1 * bits[1], 0.1 * bits[2], -1.0 + bits[3], -1.0 + bits[4], -1.0 + bits[5]]
            h = [0.2 if bits[0] else 0.1, 0.2 if bits[1] else 0.1, 0.2 if bits[2] else 0.1,
                 float(bits[3]), float(bits[4]), float(bits[5])]
            los.append(l)
            his.append(h)
        return np.array(los), np.array(his)
    los, his = [], []
    edges = [k / 20 for k in range(17)]          # alpha slabs covering [0, 0.8]
    for a0, a1 in zip(edges[:-1], edges[1:]):
        capl = min(0.2, up(1 / (25 * dn(1 - a1)) * (1 + 1e-12)))
        for sb in (-1.0, 0.0):
            for sc in (-1.0, 0.0):
                los.append([a0, 1.0, 0.0, sb, 0.0, sc])
                his.append([a1, 1.5, capl, sb + 1, capl, sc + 1])
    return np.array(los), np.array(his)


def branch_and_bound(region, thr, log=None):
    qlo, qhi = initial(region)
    nproc = nleaf = ndisc = 0
    vmin = PINF
    BATCH = 20000
    scale = np.array([0.2, 0.2, 0.2, 2, 2, 2.]) if region == 1 else np.array([0.8, 0.5, 0.2, 2, 0.2, 2.])
    t0 = time.time()
    while qlo.shape[0] > 0:
        blo, bhi = qlo[-BATCH:], qhi[-BATCH:]
        qlo, qhi = qlo[:-BATCH], qhi[:-BATCH]
        if region == 2:
            lAmin = dn(1 - bhi[:, 0])
            infeas = (dn(blo[:, 2] * lAmin) > CAP) | (dn(blo[:, 4] * lAmin) > CAP)
            ndisc += int(infeas.sum())
            blo, bhi = blo[~infeas], bhi[~infeas]
            if blo.shape[0] == 0:
                continue
        lb, score = evaluate(blo, bhi, region)
        nproc += blo.shape[0]
        good = lb > thr
        nleaf += int(good.sum())
        if good.any():
            vmin = min(vmin, float(lb[good].min()))
        bad = ~good
        if bad.any():
            flo, fhi, fs = blo[bad], bhi[bad], score[bad]
            relw = (fhi - flo) / scale
            if (relw.max(1) < 1e-7).any():
                print('  FAIL a box became too small:', flo[relw.max(1) < 1e-7][0], fhi[relw.max(1) < 1e-7][0])
                return False, nproc, nleaf, ndisc, vmin
            fs = np.where(np.isfinite(fs), fs, 0.0)
            use = np.where(fs.max(1, keepdims=True) > 0, fs, relw)
            use = np.where(relw < 1e-7, -1.0, use)
            k = np.argmax(use, 1)
            ar = np.arange(len(k))
            midk = (flo[ar, k] + fhi[ar, k]) / 2
            lo1, hi1, lo2, hi2 = flo.copy(), fhi.copy(), flo.copy(), fhi.copy()
            hi1[ar, k] = midk
            lo2[ar, k] = midk
            qlo = np.concatenate([qlo, lo1, lo2])
            qhi = np.concatenate([qhi, hi1, hi2])
        if log:
            with open(log, 'a') as fh:
                fh.write('region %d t=%.0f processed=%d leaves=%d queue=%d discarded=%d min_leaf_bound=%.6g\n' % (
                    region, time.time() - t0, nproc, nleaf, qlo.shape[0], ndisc, vmin))
    return True, nproc, nleaf, ndisc, vmin


def part_B(region, thr, log=None):
    t = time.time()
    ok, nproc, nleaf, ndisc, vmin = branch_and_bound(region, thr, log)
    name = {1: 'region I (max lam <= 1/5), LBn = (q - q_tri)/(lamA lamB lamC)',
            2: 'region II (lamA >= 1/5), LBn = (q - q_tri)/((1 - lamA) lamB lamC)'}[region]
    print('  %s: %d boxes evaluated, %d leaves, %d boxes outside lam_A lam_b <= 1/25 discarded, %.0f s'
          % (name, nproc, nleaf, ndisc, time.time() - t))
    check(ok and vmin > thr, 'region %d: every leaf certifies LBn > %s (smallest leaf bound %.6g)' % (region, thr, vmin))


if __name__ == '__main__':
    part = sys.argv[1] if len(sys.argv) > 1 else 'all'
    log = sys.argv[2] if len(sys.argv) > 2 else None
    part_E()
    if part in ('all', 'C', 'B1', 'B2'):
        part_C()
    if part in ('all', 'B1'):
        print('Part B1: branch and bound, region I, threshold 1/100')
        part_B(1, 0.01, log)
    if part in ('all', 'B2'):
        print('Part B2: branch and bound, region II, threshold 1/400')
        part_B(2, 0.0025, log)
    print('total time %.0f s' % (time.time() - T_START))
    if FAILS:
        print('FAILED checks:', FAILS)
        print('RESULT: mismatch')
        sys.exit(1)
    if part != 'all':
        print('RESULT: part %s as stated (run without arguments for the full certificate)' % part)
        sys.exit(0)
    print('RESULT: as stated')
