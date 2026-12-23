"""Checks for the three identical arms of Appendix D.8.2 (twelve-ray calibration).

Setting of the text.  One hidden point is joined to the three terminals by the same arm (x, 1, z),
x >= 1 >= z >= 0, x + z >= 2; the weights are those of the relations "same ray", "different coset",
"same coset, different ray".  The three terminal edges carry the fitted weights (X, 1, Z).  For an
ordered triple of terminal rays let i and j count its same-ray pairs and its same-coset pairs with
different rays; the six classes (i, j) = (3,0), (1,2), (1,0), (0,3), (0,1), (0,0) are numbered
0..5.  Summing out the hidden ray gives a factor s_k(x, z) on class k, the class weight is
w_k = n_k s_k X^i Z^j, the fit is E i = 69/200 and E j = 27/40, and the reading is q = p_3.

The text proves: an arm with x >= 4 has no fit inside the cone, and for x <= 4 the reading
satisfies q > q_triangle unless (x, z) = (1, 1).  This program replays every computation that the
proof quotes.  Parts 1-3 are exact (integers, rationals, polynomial identities); part 4 uses ball
arithmetic with outward rounding (python-flint).  Floating point only chooses centres and
preconditioners of the Krawczyk test and never enters a conclusion.

Part 1  class counts n and the factors s_0..s_5, by enumerating 12^3 triples and 12 hidden rays.
Part 2  identities and positivity:
        (a) w_k = s_5 n_k m_k Xt^i Zt^j with m = (A, B, 1, C, 1, 1), Xt = X s_2/s_5, Zt = Z s_4/s_5,
            A = s_0 s_5^2/s_2^3, B = s_1 s_5^2/(s_2 s_4^2), C = s_3 s_5^2/s_4^3;
        (b) with R the residual of the indicator of class 3 after projection on 1, i, j, the
            products p_k R_k for k = 0, 1, 3 are N_k/(W det_3) with the numerators N_k of the text;
        (c) -N_1 - 3 N_0 and 3 N_3 + 2 N_1 have positive coefficients, N_1 has negative ones, and
            the sign factor of N_0 at the fit is B (Xt Zt + 3 Zt^2 + 3 Zt) - 4;
        (d) s_2 s_4^2 - s_1 s_5^2 = (1 - z) P_a, s_3 s_5^2 - s_4^3 = (1 - z)^2 P_b and
            s_0 s_3^2 - s_1^3 = (x - z)^3 T; P_a, P_b >= 0 on the cone with x <= 4 (all Bernstein
            coefficients on x = 1 + v + w, z = 1 - v, 0 <= v <= 1, 0 <= w <= 3 are nonnegative);
        (e) 200 * 11^3 - 23 * 22^3 > 0.
Part 3  every arm of the cone with x <= 4 and A > 1 has A <= 13/10, B >= 17/20, C <= 13/10
        (rational boxes; each s_k has nonnegative coefficients, hence is monotone in x and z).
Part 4  (i) for all multipliers with 1 <= A <= 13/10, 17/20 <= B <= 1, 1 <= C <= 13/10 the fit of
        the multiplier model satisfies B (Xt Zt + 3 Zt^2 + 3 Zt) - 4 > 0;
        (ii) for 4 <= x <= 11 and 0 <= z <= 1 the fitted edge has Z > 1 or X + Z < 2.
        The fit is the unique positive root of the two marginal equations (strict convexity), so
        a Krawczyk enclosure inside the positive quadrant encloses the fit.

Run: python3 experiments/ch39-omega-research/replay/native-symmetric-arm-certificate.py
(needs sympy, python-flint and numpy)
"""

import itertools
from fractions import Fraction as Fr
from math import comb

import numpy as np
import sympy as sp
from flint import arb, ctx, fmpq

I = [3, 1, 1, 0, 0, 0]
J = [0, 2, 0, 3, 1, 0]
NK = [12, 108, 288, 72, 864, 384]
CLASSES = list(zip(I, J))


def s_values(x, z):
    return [x**3 + 3*z**3 + 8, x**2*z + x*z**2 + 2*z**3 + 8, x**2 + x + 3*z**2 + 3*z + 4,
            3*x*z**2 + z**3 + 8, 2*x*z + x + 2*z**2 + 3*z + 4, 3*(x + 3*z)]


# ---------------------------------------------------------------- part 1
def part1():
    x, z = sp.symbols('x z')
    rays = [tuple(2 * int(a == b) for b in range(4)) for a in range(4)]
    rays += [(1, *signs) for signs in itertools.product((1, -1), repeat=3)]

    def rel(a, b):
        return {4: 0, 2: 1, 0: 2}[abs(sum(p * q for p, q in zip(rays[a], rays[b])))]

    weight = [x, 1, z]
    count = dict.fromkeys(CLASSES, 0)
    factor = {}
    for t in itertools.product(range(12), repeat=3):
        r = [rel(t[0], t[1]), rel(t[0], t[2]), rel(t[1], t[2])]
        cls = (r.count(0), r.count(2))
        count[cls] += 1
        s = sp.expand(sum(weight[rel(h, t[0])] * weight[rel(h, t[1])] * weight[rel(h, t[2])] for h in range(12)))
        assert sp.expand(factor.setdefault(cls, s) - s) == 0
    assert [count[c] for c in CLASSES] == NK
    assert all(sp.expand(factor[c] - s) == 0 for c, s in zip(CLASSES, s_values(x, z)))
    assert sp.expand(sum(n * s for n, s in zip(NK, s_values(x, z))) - 12 * (x + 3*z + 8)**3) == 0
    print('part 1: class counts', NK, 'and the factors s_0..s_5')


# ---------------------------------------------------------------- part 2
def bernstein_nonneg(poly, v, w, box, depth=0):
    (v0, v1), (w0, w1) = box
    sv, tw = sp.symbols('sv tw')
    q = sp.Poly(sp.expand(poly.subs({v: v0 + (v1 - v0) * sv, w: w0 + (w1 - w0) * tw})), sv, tw)
    n, m = q.degree(sv), q.degree(tw)
    c = {mon: Fr(int(sp.numer(co)), int(sp.denom(co))) for mon, co in zip(q.monoms(), q.coeffs())}
    if all(sum(Fr(comb(a, e), comb(n, e)) * Fr(comb(b, f), comb(m, f)) * c.get((e, f), 0)
               for e in range(a + 1) for f in range(b + 1)) >= 0
           for a in range(n + 1) for b in range(m + 1)):
        return True
    if depth > 30:
        return False
    vm, wm = (v0 + v1) / 2, (w0 + w1) / 2
    return all(bernstein_nonneg(poly, v, w, bx, depth + 1) for bx in
               (((v0, vm), (w0, wm)), ((vm, v1), (w0, wm)), ((v0, vm), (wm, w1)), ((vm, v1), (wm, w1))))


def part2():
    x, z, X, Z = sp.symbols('x z X Z', positive=True)
    s = s_values(x, z)
    A = s[0]*s[5]**2/s[2]**3
    B = s[1]*s[5]**2/(s[2]*s[4]**2)
    C = s[3]*s[5]**2/s[4]**3
    m = [A, B, 1, C, 1, 1]
    for k in range(6):                                                             # (a)
        lhs = s[k] * X**I[k] * Z**J[k]
        rhs = s[5] * m[k] * (X*s[2]/s[5])**I[k] * (Z*s[4]/s[5])**J[k]
        assert sp.simplify(lhs - rhs) == 0
    assert all(sp.simplify(e.subs({x: 1, z: 1}) - 1) == 0 for e in (A, B, C))
    assert sp.cancel(A*C**2/B**3 - s[0]*s[3]**2/s[1]**3) == 0

    w = sp.symbols('w0:6', positive=True)                                           # (b)
    phi = [[1, I[k], J[k]] for k in range(6)]
    a4 = [phi[k] + [int(k == 3)] for k in range(6)]
    det3 = sum(sp.Matrix([phi[k] for k in S]).det()**2 * sp.prod([w[k] for k in S])
               for S in itertools.combinations(range(6), 3))
    N = {}
    for g in (0, 1, 3):
        b4 = [phi[k] + [int(k == g)] for k in range(6)]
        N[g] = sp.expand(sum(sp.Matrix([a4[k] for k in S]).det() * sp.Matrix([b4[k] for k in S]).det()
                             * sp.prod([w[k] for k in S]) for S in itertools.combinations(range(6), 4)))
    stated = {0: 2*w[0]*w[3]*(4*w[1]*w[2] + 4*w[1]*w[4] + 9*w[1]*w[5] - 2*w[2]*w[4]),
              1: -2*w[1]*w[3]*(12*w[0]*w[2] + 12*w[0]*w[4] + 27*w[0]*w[5] + 2*w[2]*w[4] + 3*w[2]*w[5]),
              3: w[3]*(16*w[0]*w[1]*w[2] + 16*w[0]*w[1]*w[4] + 36*w[0]*w[1]*w[5] + 4*w[0]*w[2]*w[4]
                       + 9*w[0]*w[4]*w[5] + 4*w[1]*w[2]*w[4] + 4*w[1]*w[2]*w[5] + w[1]*w[4]*w[5] + w[2]*w[4]*w[5])}
    assert all(sp.expand(N[g] - stated[g]) == 0 for g in (0, 1, 3))
    for wv in ([3, 5, 7, 11, 13, 17], [sp.Rational(1, 2), 9, sp.Rational(4, 3), 2, sp.Rational(7, 5), 6]):
        wv = [sp.Rational(v) for v in wv]
        W = sum(wv)
        p = [v / W for v in wv]
        gram = sp.Matrix(3, 3, lambda a, b: sum(p[k] * phi[k][a] * phi[k][b] for k in range(6)))
        coef = gram.inv() * sp.Matrix([p[3] * phi[3][a] for a in range(3)])
        R = [int(k == 3) - sum(coef[a] * phi[k][a] for a in range(3)) for k in range(6)]
        d3 = det3.subs(dict(zip(w, wv)))
        assert all(sp.simplify(p[g] * R[g] - N[g].subs(dict(zip(w, wv))) / (W * d3)) == 0 for g in (0, 1, 3))

    first = sp.expand(-N[1] - 3*N[0])                                               # (c)
    second = sp.expand(3*N[3] + 2*N[1])
    assert sp.expand(first - 2*w[2]*w[3]*(6*w[0]*w[4] + 2*w[1]*w[4] + 3*w[1]*w[5])) == 0
    assert sp.expand(second - w[3]*w[4]*(12*w[0]*w[2] + 27*w[0]*w[5] + 4*w[1]*w[2] + 3*w[1]*w[5] + 3*w[2]*w[5])) == 0
    assert all(c < 0 for c in sp.Poly(N[1], *w).coeffs())
    Av, Bv, Cv = sp.symbols('A B C', positive=True)
    mult = [Av, Bv, 1, Cv, 1, 1]
    at_fit = {w[k]: NK[k] * mult[k] * X**I[k] * Z**J[k] for k in range(6)}
    sign_factor = sp.expand((4*w[1]*w[2] + 4*w[1]*w[4] + 9*w[1]*w[5] - 2*w[2]*w[4]).subs(at_fit))
    assert sp.expand(sign_factor - 124416*X*Z*(Bv*X*Z + 3*Bv*Z**2 + 3*Bv*Z - 4)) == 0

    Pa = sp.cancel((s[2]*s[4]**2 - s[1]*s[5]**2) / (1 - z))                         # (d)
    Pb = sp.cancel((s[3]*s[5]**2 - s[4]**3) / (1 - z)**2)
    assert Pa.is_polynomial(x, z) and Pb.is_polynomial(x, z)
    assert sp.expand(s[2]*s[4]**2 - s[1]*s[5]**2 - (1 - z) * Pa) == 0
    assert sp.expand(s[3]*s[5]**2 - s[4]**3 - (1 - z)**2 * Pb) == 0
    T = 64 + 40*z**3 + 24*x*z**2 + 5*z**6 + 9*x*z**5 + 3*x**2*z**4 - x**3*z**3
    assert sp.expand(s[0]*s[3]**2 - s[1]**3 - (x - z)**3 * T) == 0
    v, u = sp.symbols('v u', nonnegative=True)
    box = ((sp.Integer(0), sp.Integer(1)), (sp.Integer(0), sp.Integer(3)))
    for P in (Pa, Pb):
        assert bernstein_nonneg(sp.expand(P.subs({x: 1 + v + u, z: 1 - v})), v, u, box)

    assert 200 * 11**3 - 23 * 22**3 > 0                                             # (e)
    print('part 2: identities, numerators N_0, N_1, N_3, positivity of P_a and P_b')


# ---------------------------------------------------------------- part 3
def part3():
    stats = {'A<=1': 0, 'in box': 0, 'outside cone': 0}

    def check(x0, x1, z0, z1, depth):
        if x1 + z1 < 2:
            stats['outside cone'] += 1
            return True
        lo, hi = s_values(x0, z0), s_values(x1, z1)
        a_hi = hi[0] * hi[5]**2 / lo[2]**3
        if a_hi <= 1:
            stats['A<=1'] += 1
            return True
        b_lo = lo[1] * lo[5]**2 / (hi[2] * hi[4]**2)
        c_hi = hi[3] * hi[5]**2 / lo[4]**3
        if a_hi <= Fr(13, 10) and b_lo >= Fr(17, 20) and c_hi <= Fr(13, 10):
            stats['in box'] += 1
            return True
        if depth > 40:
            return False
        xm, zm = (x0 + x1) / 2, (z0 + z1) / 2
        return all(check(a, b, c, d, depth + 1) for a, b in ((x0, xm), (xm, x1)) for c, d in ((z0, zm), (zm, z1)))

    assert check(Fr(1), Fr(4), Fr(0), Fr(1), 0)
    print('part 3: multiplier box, leaves', stats)


# ---------------------------------------------------------------- part 4
ctx.prec = 160
CF = [200 * i - 69 for i in I]
CH = [40 * j - 27 for j in J]
SHIFT = np.stack([np.array(I, float) - 69 / 200, np.array(J, float) - 27 / 40], 1)


def hull(a, b):
    return arb.union(arb(a), arb(b))


def float_fit(c):
    """Approximate fit; only used as the centre of the Krawczyk test."""
    lb = np.log(np.array(c, float))
    th = np.zeros(2)

    def value(t):
        e = lb + SHIFT @ t
        top = e.max()
        return top + np.log(np.exp(e - top).sum())

    for _ in range(400):
        e = lb + SHIFT @ th
        p = np.exp(e - e.max())
        p /= p.sum()
        g = SHIFT.T @ p
        hess = (SHIFT * p[:, None]).T @ SHIFT - np.outer(g, g)
        step = np.linalg.solve(hess, -g)
        f0, t = value(th), 1.0
        while value(th + t * step) > f0 + 1e-4 * t * (g @ step) and t > 1e-14:
            t /= 2
        th = th + t * step
        if np.abs(t * step).max() < 1e-16:
            break
    return float(np.exp(th[0])), float(np.exp(th[1]))


def equations(c, X, Z):
    """F = sum (200 i - 69) w, H = sum (40 j - 27) w and their partial derivatives."""
    F = H = FX = FZ = HX = HZ = arb(0)
    for k in range(6):
        w = c[k] * X**I[k] * Z**J[k]
        wX = c[k] * I[k] * X**max(I[k] - 1, 0) * Z**J[k] if I[k] else arb(0)
        wZ = c[k] * J[k] * X**I[k] * Z**max(J[k] - 1, 0) if J[k] else arb(0)
        F += CF[k] * w
        H += CH[k] * w
        FX += CF[k] * wX
        FZ += CF[k] * wZ
        HX += CH[k] * wX
        HZ += CH[k] * wZ
    return F, H, FX, FZ, HX, HZ


def krawczyk(c, tries=12):
    """c: six balls (n_k times the class factor).  Returns balls (X, Z) in the positive quadrant
    that contain, for every choice of the factors in c, a root of F = H = 0; None if not proved."""
    mid = [float(ck.mid()) for ck in c]
    xf, zf = float_fit(mid)
    X0, Z0 = arb(xf), arb(zf)
    _, _, a, b, cc, d = (float(t.mid()) for t in equations([arb(t) for t in mid], X0, Z0))
    det = a * d - b * cc
    Y = [[arb(d / det), arb(-b / det)], [arb(-cc / det), arb(a / det)]]
    F0, H0, *_ = equations(c, X0, Z0)
    m0 = Y[0][0] * F0 + Y[0][1] * H0
    m1 = Y[1][0] * F0 + Y[1][1] * H0
    rX = 2 * float(abs(m0).upper()) + 1e-30 + 1e-25 * xf
    rZ = 2 * float(abs(m1).upper()) + 1e-30 + 1e-25 * zf
    for _ in range(tries):
        BX, BZ = X0 + arb(0, rX), Z0 + arb(0, rZ)
        if not (BX > 0 and BZ > 0):
            return None
        _, _, a, b, cc, d = equations(c, BX, BZ)
        dX, dZ = BX - X0, BZ - Z0
        KX = X0 - m0 + (1 - (Y[0][0] * a + Y[0][1] * cc)) * dX - (Y[0][0] * b + Y[0][1] * d) * dZ
        KZ = Z0 - m1 - (Y[1][0] * a + Y[1][1] * cc) * dX + (1 - (Y[1][0] * b + Y[1][1] * d)) * dZ
        if BX.contains_interior(KX) and BZ.contains_interior(KZ):
            return KX, KZ
        rX = 1.5 * float(abs(KX - X0).upper()) + 1e-30
        rZ = 1.5 * float(abs(KZ - Z0).upper()) + 1e-30
    return None


def q(r):
    return fmpq(r.numerator, r.denominator)


def part4():
    margin = []

    def sign_box(a0, a1, b0, b1, c0, c1, depth):
        m = [hull(q(a0), q(a1)), hull(q(b0), q(b1)), arb(1), hull(q(c0), q(c1)), arb(1), arb(1)]
        root = krawczyk([NK[k] * m[k] for k in range(6)])
        if root is not None:
            Xt, Zt = root
            value = m[1] * (Xt * Zt + 3 * Zt * Zt + 3 * Zt) - 4
            if value > 0:
                margin.append(float(value.lower()))
                return True
        if depth > 20:
            return False
        widths = (a1 - a0, b1 - b0, c1 - c0)
        if widths[0] == max(widths):
            am = (a0 + a1) / 2
            return sign_box(a0, am, b0, b1, c0, c1, depth + 1) and sign_box(am, a1, b0, b1, c0, c1, depth + 1)
        if widths[1] >= widths[2]:
            bm = (b0 + b1) / 2
            return sign_box(a0, a1, b0, bm, c0, c1, depth + 1) and sign_box(a0, a1, bm, b1, c0, c1, depth + 1)
        cm = (c0 + c1) / 2
        return sign_box(a0, a1, b0, b1, c0, cm, depth + 1) and sign_box(a0, a1, b0, b1, cm, c1, depth + 1)

    assert sign_box(Fr(1), Fr(13, 10), Fr(17, 20), Fr(1), Fr(1), Fr(13, 10), 0)
    print('part 4 (i): sign factor > %.4f on the multiplier box, %d boxes' % (min(margin), len(margin)))

    stats = {'Z>1': 0, 'X+Z<2': 0}
    slack = []

    def infeasible(x0, x1, z0, z1, depth):
        lo, hi = s_values(x0, z0), s_values(x1, z1)
        root = krawczyk([NK[k] * hull(q(lo[k]), q(hi[k])) for k in range(6)])
        if root is not None:
            X, Z = root
            if Z > 1:
                stats['Z>1'] += 1
                slack.append(float((Z - 1).lower()))
                return True
            if X + Z < 2:
                stats['X+Z<2'] += 1
                slack.append(float((2 - X - Z).lower()))
                return True
        if depth > 30:
            return False
        if x1 - x0 >= 4 * (z1 - z0):
            xm = (x0 + x1) / 2
            return infeasible(x0, xm, z0, z1, depth + 1) and infeasible(xm, x1, z0, z1, depth + 1)
        zm = (z0 + z1) / 2
        return infeasible(x0, x1, z0, zm, depth + 1) and infeasible(x0, x1, zm, z1, depth + 1)

    assert infeasible(Fr(4), Fr(11), Fr(0), Fr(1), 0)
    print('part 4 (ii): no fit in the cone for 4 <= x <= 11; leaves', stats, 'least slack %.2e' % min(slack))


if __name__ == '__main__':
    part1()
    part2()
    part3()
    part4()
    print('all checks passed')
