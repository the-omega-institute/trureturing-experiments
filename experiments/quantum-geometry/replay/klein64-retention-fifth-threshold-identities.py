#!/usr/bin/env python3
"""Identities, the scalar certificate, the side conditions and a numerical
side check for Appendix J.5.24 ("the pure-state threshold up to retention
1/5", full eight-dimensional model).

Run with Python 3, SymPy and mpmath:

    python3 klein64-retention-fifth-threshold-identities.py
    python3 klein64-retention-fifth-threshold-identities.py --compare-with ./klein64-retention-fifth-threshold-certificate

Setting.  R^8 is split into two shares of four cells; a half-step S is an
8x8 positive semidefinite matrix with blocks A (first share), B (cross block)
and D (second share), normalised so that Tr D = 1.  One beat with retention c
in an octet (an orthonormal frame of each share) is
    S' = (c S^2 + (1-c) diag S^2)/nu,   nu = Tr N,  N = D^2 + B^T B,
where diag keeps the diagonal of each share's block in the octet and removes
the cross block.  With z = Tr A, w = z/4, L = z - 4, X = A - w Pi_1,
alpha = ||X||^2, breve u = ||B||^2, breve s = 1 - ||D||^2, Q = alpha - 3 breve u,
u the top unit eigenvector of D, tau = 1 - lambda_1(D), beta = B u,
B_perp = B (Pi_2 - u u^T), breve x = |beta|/2, e = beta/|beta|,
m = e^T X e/3, tilde y = ||X - m T_e|| (T_e = 4 e e^T - Pi_1), the page uses
the potential U = L + bQ + breve s/2 - k c^2 breve x tilde y^2 and proves
U' >= g U in the window by Lemma 8, the box certificate (the companion C
program), the scalar certificate and the side conditions (S1)-(S5).

What this script checks.
  Part 1, symbolic identities (exact, SymPy; residuals must be 0).  Frames
  are rotated so that e is the first vector of the first share and u the
  first vector of the second share; this loses no generality because every
  quantity is invariant under orthogonal changes of each share.  These are
  the identities the page marks as checked by symbolic computation:
    * (D), the difference E = nu U' - g nu U written with (G1), (G3);
    * Lemma 5: B'u = 2 x_p e' - c tau beta/nu, B'u_perp = c(A B_perp +
      B_perp D_perp)u_perp/nu, and the expansion of delta;
    * Lemma 3: ||T_a - T_b||^2 = 16(|a|^4 + |b|^4 - 2(a.b)^2), i.e.
      ||T_e' - T_e+|| = 4 sqrt2 sin(theta_p) for unit vectors;
    * Lemma 6 (iv): the decomposition of n_j;
  and the other algebraic steps of Sections 4 to 6 that are equalities:
  the two writings of the Q part, 3 C_Q - C_perp = b c^2 F_perp/nu, the
  coefficient BL_- of L, the step of (S2), the substitution in (W4),
  nu_o = breve u_perp - breve s, the monotonicity of L/(4 + L - 1/(2b)),
  the perpendicular part |r|/p of e, ||X||^2 = tilde y_p^2 + 12 m_p^2,
  the combination in step 3 of Lemma 8, the Young and AM-GM squares used in
  steps 1, 3, 4, d/dc c^3(1-c)^2 for (S3), and the rescaling of the region-1
  quantities to the box variables.
  Part 2, the scalar certificate of Section 7 (exact rational interval
  arithmetic; square roots bounded outward by multiples of 2^-200; c over the
  whole segment; L_Q enclosed by its values at the two ends, Fact 2).  Every
  number of the three-row table is compared with the page in the direction
  the page states (upper bounds rounded up, lower bounds rounded down: the
  printed value is on the safe side and within one unit of its last digit),
  BS_+^(i), BS_-^(i), BN^(i) > 0 for i = 1, 2, and the side checks of the
  same paragraph.  Also the numbers of Fact 2 and Sections 7, 9 that come
  from the same formulas (L_Q(1/5), s_max(1/5), the bounds for k = 14, 16 on
  [1/5, 21/100], and the claims for k = 30 and for the coefficient 1/8 of
  breve s).
  Part 3, the side conditions (S1)-(S5) on each segment and every number the
  page prints for them (exact rationals; square roots bounded above).
  Part 4, the example table of initial-box upper ends in [3/20, 1/5]: every
  entry is at least the exact value (the header says "upper end"); the
  second column agrees with the exact value to the digits shown; the first
  box contains the second; and the first column's -nu_o is the s_max entry
  of the scalar table.
  Part 5, numerical side check (NOT part of the proof).  On 8x8 states built
  as S = (c Omega + (1-c) diag Omega)/Tr Omega_22 (so that (M1)-(M3) hold by
  Lemma 1) that satisfy (W1)-(W8) and the remaining hypotheses of Lemma 8,
  the page's one-beat lower bound E_beta + BS s + BN s' (Lemma 8, with i
  chosen as in its proof and the coefficients of Section 6 at the point c)
  is compared with E = nu U' - g nu U computed from one true beat in a second
  octet, and E_beta >= 0 is checked: random structured states and hill climbs
  that minimise the margins, for c = 0.05, 0.1, 0.15, 0.2.  The worst points
  are recomputed from the matrices with 40 significant digits.
  Part 6 (only with --compare-with PROGRAM).  At random points of each region
  and each segment (inside the initial boxes), the required quantities of
  Section 7 are evaluated with 40 digits from the formulas of Section 4 in
  the original variables, and the intervals printed by the point mode of the
  C program are checked to contain them and to be narrow (where the program
  sets a lower end to -inf by design, i.e. where C_Q < 0 or, in region 1,
  min(BL_-, S2) < 0, the width of the main interval is not tested).  Then the
  program is run once in full: exit status 0, its initial box of [3/20, 1/5]
  against the second column of the page's example table, and its box counts
  on [3/20, 1/5] against the page's 483017 + 6527 + 473 = 490017 boxes and
  maximum depth 45 (the page describes these counts as one run of its second
  implementation, not as part of the proof).

NOT checked here (paper arguments of the page): Facts 1 to 3 (cited from
J.5.22 and J.5.23; the identities of J.5.23 are replayed with that page),
the inequality steps of Lemmas 1 to 9, the monotonicity arguments in c
beyond the derivatives above, the region split, the degenerate points and
the proof in Section 8.  The box certificate itself is the C program.

Exit status 0 when every check passes, 1 otherwise.
"""
import math
import random
import subprocess
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp

T0 = time.time()
N_CHECKS = 0
N_FAILED = 0


def report(name, cond, detail=""):
    """Print one numbered check and record the outcome."""
    global N_CHECKS, N_FAILED
    N_CHECKS += 1
    if not cond:
        N_FAILED += 1
    print(("[ok]   " if cond else "[FAIL] ") + "%3d. " % N_CHECKS + name
          + (("  (" + detail + ")") if detail else ""), flush=True)


def is_zero(expr):
    """exact test: the numerator of the rational function expands to 0"""
    return sp.expand(sp.numer(sp.together(sp.expand(expr)))) == 0


def mat_zero(M):
    return all(is_zero(t) for t in M)


# Table of Section 7: three segments, one set of constants
SEGMENTS = [(Fr(0), Fr(1, 10)), (Fr(1, 10), Fr(3, 20)), (Fr(3, 20), Fr(1, 5))]
CONST = dict(b=Fr(11, 16), k=Fr(20), g=Fr(33, 32), ell=Fr(4), h1=Fr(1), h2=Fr(1, 8),
             h3=Fr(8), h4=Fr(3, 10), h12=Fr(9, 4))
SIGMA = Fr(1, 2)          # coefficient of breve s in the potential


# --------------------------------------------------------------------- part 1
def part1():
    print("Part 1: symbolic identities (SymPy, exact)")
    L, Q, QS2, G, s, s1, nu, b, g, k, c = sp.symbols("L Q QS2 G s s1 nu b g k c", real=True)
    x, y, x1, y1 = sp.symbols("x y x1 y1", real=True)
    # (D)
    Lp = (2 * L + L**2 / 4 + Q + 4 * s) / nu                      # (G1)
    Qp = (c**2 * QS2 + (1 - c**2) * G) / nu**2                    # (G3)
    U = L + b * Q + s / 2 - k * c**2 * x * y**2
    U1 = Lp + b * Qp + s1 / 2 - k * c**2 * x1 * y1**2
    D = (L * (2 - g * nu + L / 4) + (1 - g * nu * b) * Q + b * c**2 * QS2 / nu + b * (1 - c**2) * G / nu
         + (4 - g * nu / 2) * s + nu * s1 / 2 + g * nu * k * c**2 * x * y**2 - k * c**2 * nu * x1 * y1**2)
    report("(D): nu U' - g nu U with (G1), (G3) equals the displayed expansion",
           is_zero(nu * U1 - g * nu * U - D))
    # Q part, C_perp, F_perp, BL_-
    FQ, Zn, lam, tau, upp, Qb, P, Rb, Cre = sp.symbols("F_Q Zn lam tau upp Qb P Rb Cre", real=True)
    CQ = 1 - g * nu * b + b * c**2 * FQ / nu
    Cp = 3 * (1 - g * nu * b) + b * c**2 * (2 * Zn + 3 * (lam + tau)**2) / nu
    Fp = 3 * FQ - 2 * Zn - 3 * (lam + tau)**2
    report("Sec. 4: 3 C_Q - C_perp = b c^2 F_perp/nu", is_zero(3 * CQ - Cp - b * c**2 * Fp / nu))
    # Lemma 2 and the bound on calQ_beta give, with Q = Q_beta - 3 upp:
    # R_Q >= (1 - g nu b) Q + b c^2/nu (F_Q Q_beta + P + bracket - (2Zn + 3(lam+tau)^2) upp),
    # where b c^2 bracket/nu = R + Cre - g nu k c^2 x y^2 (definition of R)
    R = b * c**2 * Rb / nu + g * nu * k * c**2 * x * y**2 - Cre
    start = ((1 - g * nu * b) * (Qb - 3 * upp)
             + b * c**2 / nu * (FQ * Qb + P + Rb - (2 * Zn + 3 * (lam + tau)**2) * upp))
    w1 = CQ * Qb + b * c**2 * P / nu + R + Cre - g * nu * k * c**2 * x * y**2 - Cp * upp
    w2 = CQ * (Qb - 3 * upp) + b * c**2 * P / nu + R + Cre - g * nu * k * c**2 * x * y**2 + b * c**2 * Fp / nu * upp
    report("Sec. 4: first writing of the Q part (C_Q Q_beta + ... - C_perp u_perp)", is_zero(start - w1))
    report("Sec. 4: second writing of the Q part (C_Q Q + ... + b c^2 F_perp u_perp/nu)", is_zero(start - w2))
    w = 1 + L / 4
    BL = 1 + w - 1 / b - c**2 * FQ / nu
    report("Lemma 8 step 5: 2 - g nu + L/4 - C_Q/b = BL_- (w = 1 + L/4)",
           is_zero(2 - g * nu + L / 4 - CQ / b - BL))
    W = sp.symbols("W", real=True)
    report("(S2) step: 2 - g(1 + 4c^2 w) + L/4 = 1 - g + w(1 - 4 g c^2), L = 4(w-1)",
           is_zero(2 - g * (1 + 4 * c**2 * W) + (W - 1) - (1 - g + W * (1 - 4 * g * c**2))))
    # (W4): substitute Q = Q_beta - 3 upp, nu = nu_beta + upp - s in Q <= L_Q nu - 2L - L^2/4 - 4s
    LQ, nub = sp.symbols("L_Q nu_beta", real=True)
    lhs = LQ * (nub + upp - s) - 2 * L - L**2 / 4 - 4 * s + 3 * upp
    rhs = LQ * nub - 2 * L - L**2 / 4 + (LQ + 3) * upp - (LQ + 4) * s
    report("(W4): Q_beta <= L_Q nu_beta - 2L - L^2/4 + (L_Q+3) u_perp - (L_Q+4) s after substitution",
           is_zero(lhs - rhs))
    report("(W7): nu - nu_beta = u_perp - s when nu = 1 + u - s, u = 4x^2 + u_perp",
           is_zero((1 + (4 * x**2 + upp) - s) - (1 + 4 * x**2) - (upp - s)))
    report("Sec. 6: d/dL [L/(4 + L - 1/(2b))] = (4 - 1/(2b))/(4 + L - 1/(2b))^2",
           is_zero(sp.diff(L / (4 + L - 1 / (2 * b)), L) - (4 - 1 / (2 * b)) / (4 + L - 1 / (2 * b))**2))
    report("(S3): d/dc c^3(1-c)^2 = c^2(1-c)(3-5c)",
           is_zero(sp.diff(c**3 * (1 - c)**2, c) - c**2 * (1 - c) * (3 - 5 * c)))

    # matrices: e = first vector of the first share, u = first vector of the second share
    I4, I3 = sp.eye(4), sp.eye(3)
    m, w_ = sp.symbols("m w", real=True)
    r2, r3, r4 = sp.symbols("r2 r3 r4", real=True)
    a1, a2, a3, a4, a5 = sp.symbols("a1:6", real=True)
    e = sp.Matrix([1, 0, 0, 0])
    T = 4 * e * e.T - I4
    rv = sp.Matrix([0, r2, r3, r4])
    Rp = sp.Matrix([[0, 0, 0, 0], [0, a1, a3, a4], [0, a3, a2, a5], [0, a4, a5, -a1 - a2]])
    X = m * T + (e * rv.T + rv * e.T) + Rp
    A = w_ * I4 + X
    beta = 2 * x * e
    Bp = sp.Matrix(4, 3, sp.symbols("q0:12", real=True))
    B = sp.Matrix.hstack(beta, Bp)                       # B u = beta, B_perp = (0 | Bp)
    Bperp = sp.Matrix.hstack(sp.zeros(4, 1), Bp)
    d1, d2, d3, d4, d5, d6 = sp.symbols("d1:7", real=True)
    Dp3 = sp.Matrix([[d1, d4, d5], [d4, d2, d6], [d5, d6, d3]])
    Dm = sp.diag(1 - tau, Dp3)                           # lambda_1(D) = 1 - tau, D u = (1 - tau) u
    Dperp = sp.diag(0, Dp3)
    u = sp.Matrix([1, 0, 0, 0])
    q1, q2, q3, co, si = sp.symbols("q1 q2 q3 co si", real=True)
    uperp = sp.Matrix([0, q1, q2, q3])
    varpi = w_ + 1 + 3 * m
    pvec = varpi * e + rv
    cross = A * B + B * Dm                               # nu B' = c (A B + B D)  (G2)
    # B'u = 2 x_p e' - c tau beta/nu, with x_p e' = c x pvec/nu
    report("Lemma 5: nu B'u = c (A + lambda_1(D)) beta = 2 c x p - c tau beta, i.e. B'u = 2 x_p e' - c tau beta/nu",
           mat_zero(c * cross * u - c * (A + (1 - tau) * I4) * beta)
           and mat_zero(c * cross * u - (2 * c * x * pvec - c * tau * beta)))
    report("Lemma 5: B'u_perp = c (A B_perp + B_perp D_perp) u_perp/nu for u_perp orthogonal to u",
           mat_zero(cross * uperp - (A * Bperp + Bperp * Dperp) * uperp))
    nudelta = c * cross * (co * u + si * uperp) - 2 * c * x * pvec          # nu delta
    expect = (co - 1) * 2 * c * x * pvec - co * c * tau * beta + si * c * (A * Bperp + Bperp * Dperp) * uperp
    report("Lemma 5: delta = (cos - 1) 2 x_p e' - cos c tau beta/nu + sin B'u_perp", mat_zero(nudelta - expect))
    p2 = (pvec.T * pvec)[0]
    ep = p2 * e - (e.T * pvec)[0] * pvec                 # p^2 times the part of e orthogonal to e'
    report("Lemma 5: the part of e orthogonal to e' has length |r|/p (p^2 = varpi^2 + |r|^2)",
           is_zero((ep.T * ep)[0] - p2 * (rv.T * rv)[0]))
    # Lemma 3
    av = sp.Matrix(sp.symbols("e1:5", real=True))
    bv = sp.Matrix(sp.symbols("f1:5", real=True))
    Ta, Tb = 4 * av * av.T - I4, 4 * bv * bv.T - I4
    na, nb, ab = (av.T * av)[0], (bv.T * bv)[0], (av.T * bv)[0]
    report("Lemma 3: ||T_a - T_b||^2 = 16(|a|^4 + |b|^4 - 2 (a.b)^2) = 32 sin^2 for unit a, b",
           is_zero(sum(t**2 for t in (Ta - Tb)) - 16 * (na**2 + nb**2 - 2 * ab**2)))
    xs = sp.symbols("x11 x12 x13 x14 x22 x23 x24 x33 x34", real=True)
    Xp = sp.Matrix([[xs[0], xs[1], xs[2], xs[3]], [xs[1], xs[4], xs[5], xs[6]],
                    [xs[2], xs[5], xs[7], xs[8]], [xs[3], xs[6], xs[8], -xs[0] - xs[4] - xs[7]]])
    mp_ = (e.T * Xp * e)[0] / 3
    report("Lemma 3: ||X'||^2 = ||X' - m_p T_e'||^2 + 12 m_p^2 for traceless X', m_p = e'^T X' e'/3",
           is_zero(sum(t**2 for t in Xp) - sum(t**2 for t in (Xp - mp_ * T)) - 12 * mp_**2))
    # Lemma 6 (iv): n_j = (1 - omega) t_j^2 + 2 t_j <f_j, n>/nu + hat n_j
    ns = sp.symbols("n11 n12 n13 n14 n22 n23 n24 n33 n34 n44", real=True)
    N = sp.Matrix([[ns[0], ns[1], ns[2], ns[3]], [ns[1], ns[4], ns[5], ns[6]],
                   [ns[2], ns[5], ns[7], ns[8]], [ns[3], ns[6], ns[8], ns[9]]])
    nuN = N.trace()
    Pi = I4 - u * u.T
    omega = (Pi * N).trace() / nuN
    nvec = Pi * N * u
    Nperp = Pi * (N / nuN) * Pi
    fv = sp.Matrix(sp.symbols("g1:5", real=True))
    t = (fv.T * u)[0]
    report("Lemma 6 (iv): f^T (N/nu) f = (1 - omega) t^2 + 2 t <f, n>/nu + f^T hat N_perp f (any f)",
           is_zero((fv.T * N * fv)[0] / nuN - ((1 - omega) * t**2 + 2 * t * (fv.T * nvec)[0] / nuN
                                               + (fv.T * Nperp * fv)[0])))
    report("Lemma 6 (iv): u^T hat N u = 1 - omega, Tr hat N_perp = omega",
           is_zero((u.T * N * u)[0] / nuN - (1 - omega)) and is_zero(Nperp.trace() - omega))
    report("Lemma 6 (iv): ||u n^T + n u^T||^2 = 2 |n|^2 for n orthogonal to u",
           is_zero(sum(tt**2 for tt in (u * nvec.T + nvec * u.T)) - 2 * (nvec.T * nvec)[0]))
    # step 3 of Lemma 8
    sd, om, nn, h3, qq = sp.symbols("sd om nn h3 qq", positive=True)
    before = (sd + om + 2 / nu * (4 * nn / nu * nn + 2 * nn**2 / nu + om * nn)
              + (sd + 2 * om) / (nu * h3) + h3 * nn**2 / nu)
    after = sd * (1 + 1 / (nu * h3)) + om * (1 + 2 / (nu * h3) + 2 * nn / nu) + nn**2 * (12 / nu**2 + h3 / nu)
    report("Lemma 8 step 3: the bound on calT collects to s_d(1+1/(nu h3)) + omega(...) + |n|^2 (12/nu^2 + h3/nu)",
           is_zero(before - after))
    report("Lemma 8 step 3: (s_d+2w)/(nu h3) + h3 |n|^2/nu - 2|n| sqrt(s_d+2w)/nu = (sqrt(s_d+2w) - h3|n|)^2/(nu h3)",
           is_zero(qq**2 / (nu * h3) + h3 * nn**2 / nu - 2 * nn * qq / nu - (qq - h3 * nn)**2 / (nu * h3)))
    h, c1, c2 = sp.symbols("h c1 c2", positive=True)
    report("Lemma 3 / Lemma 8 step 1: (1+h) a^2 + (1+1/h) b^2 - (a+b)^2 = (h a - b)^2/h",
           is_zero((1 + h) * c1**2 + (1 + 1 / h) * c2**2 - (c1 + c2)**2 - (h * c1 - c2)**2 / h))
    report("Lemma 8 step 4: (u_perp/h4 + h4 sin^2)/2 - sqrt(u_perp) sin = (sqrt(u_perp) - h4 sin)^2/(2 h4)",
           is_zero((c1**2 / h + h * c2**2) / 2 - c1 * c2 - (c1 - h * c2)**2 / (2 * h)))
    h1, h2 = sp.symbols("h1 h2", positive=True)
    pp = sp.symbols("p", positive=True)
    report("Lemma 8 step 1: k c^2 nu (1+h1) x_p = k (1+h1) c^3 x p, and (1+h2) times it = a_Y with h12",
           is_zero(k * c**2 * nu * (1 + h1) * (c * x * pp / nu) - k * (1 + h1) * c**3 * x * pp)
           and is_zero((1 + h2) * k * (1 + h1) * c**3 * x * pp - (1 + h1) * (1 + h2) * k * c**3 * x * pp))
    # region-1 scaling to box variables
    xh, ps, sv = sp.symbols("xh psi varsigma", positive=True)
    xb = c * xh
    yb = ps * xb
    report("Sec. 7: c^2 x y^2 = c^5 psi^2 xh^3, Q_beta/x^2 = 12(varsigma^2 - 1) + psi^2 in region 1",
           is_zero(c**2 * xb * yb**2 - c**5 * ps**2 * xh**3)
           and is_zero((12 * ((sv * xb)**2 - xb**2) + yb**2) / xb**2 - (12 * (sv**2 - 1) + ps**2)))


# --------------------------------------------------------------------- part 2
PREC = 200


def sq_lo(q):
    q = Fr(q)
    return Fr(math.isqrt(q.numerator * (1 << (2 * PREC)) // q.denominator), 1 << PREC)


def sq_hi(q):
    q = Fr(q)
    n, d = q.numerator * (1 << (2 * PREC)), q.denominator
    r = math.isqrt(-(-n // d))
    while r * r * d < n:
        r += 1
    return Fr(r, 1 << PREC)


class V:
    """closed interval with exact rational ends"""

    def __init__(self, a, b=None):
        self.a = Fr(a)
        self.b = Fr(a if b is None else b)
        assert self.a <= self.b

    @staticmethod
    def w(x):
        return x if isinstance(x, V) else V(x)

    def __add__(self, o):
        o = V.w(o)
        return V(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return V(-self.b, -self.a)

    def __sub__(self, o):
        o = V.w(o)
        return V(self.a - o.b, self.b - o.a)

    def __rsub__(self, o):
        return V.w(o) - self

    def __mul__(self, o):
        o = V.w(o)
        p = [self.a * o.a, self.a * o.b, self.b * o.a, self.b * o.b]
        return V(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = V.w(o)
        assert o.a > 0 or o.b < 0, "division by an interval containing 0"
        return self * V(1 / o.b, 1 / o.a)

    def __rtruediv__(self, o):
        return V.w(o) / self


def vsqrt(x):
    x = V.w(x)
    assert x.a >= 0
    return V(sq_lo(x.a), sq_hi(x.b))


def vmax0(x):
    return V(max(x.a, 0), max(x.b, 0))


def LQ_point(c):
    """enclosure of L_Q(c) from the root formula"""
    c = Fr(c)
    s = c * c
    lead, mid = 12 - 21 * s, 48 - 30 * s
    return (mid + vsqrt(mid * mid + 36 * s * lead)) / (2 * lead) - 4


def scalar_certificate(clo, chi, b, k, g, h1, h2, h3, h4, sigma=SIGMA, **_):
    """Section 6 coefficients over c in [clo, chi]; returns intervals"""
    c = V(clo, chi)
    eps = 1 - c
    LQ = V(LQ_point(clo).a, LQ_point(chi).b)          # L_Q increasing (Fact 2)
    zmax = 4 + LQ
    wmax = 1 + LQ / 4
    umax = c * c * zmax
    xmax = vsqrt(umax) / 2
    smax = LQ * (1 + umax) / (zmax - sigma / b)
    amax = LQ * (1 + umax) + 3 * umax
    spmax = amax / zmax
    numin = 1 - smax
    numax = 1 + umax
    s3h = vsqrt(Fr(3, 4))
    LA = wmax + s3h * vsqrt(amax)
    LZ = 2 * wmax * vsqrt(amax) + s3h * (amax + umax)
    xpmax = c * xmax * (LA + 1) / numin
    om = (smax + c * zmax) / numin
    n2 = 4 * xmax * xmax * c * zmax
    n1 = 2 * xmax * vsqrt(c * zmax * smax)
    Us = eps * (1 + 1 / (numin * h3)) / (1 - c * c)
    Ut = c * om + eps * (om * (1 + 2 / (numin * h3) + 2 * n1 / numin) + n2 * (12 / (numin * numin) + h3 / numin))
    gam = 1 / (1 - 2 * spmax)
    Ts, Tt = Us * gam, Ut * gam
    Ms = c * (LA + smax) * h4 * Ts / (2 * numin)
    Mt = c * (LA + smax) * (c * zmax / h4 + h4 * Tt) / (2 * numin)
    Hs = 2 * xpmax * Ts + Ms
    Ht = 2 * xpmax * Tt + 2 * c * xmax / numin + Mt
    Js = Ms
    Jt = 2 * c * xmax / numin + Mt
    pre = k * c * c * numax * amax
    Wv = {1: (pre * (1 + h1) / 2 * Hs, pre * (1 + h1) / 2 * Ht),
          2: (pre * (1 + 1 / h1) * Fr(4, 3) * Js, pre * (1 + 1 / h1) * Fr(4, 3) * Jt)}
    c5 = c * c * c * c * c
    WV = k * (1 + h1) * (1 + 1 / h2) * c5 * xmax * (LA + 1) * (c * zmax * smax * c * zmax) / (numin * numin)
    CQb = 1 - g * numin * b + b * c * c * (2 * wmax + 2 * xmax) * (2 * wmax + 2 * xmax) / numin
    FQl = (2 - 2 * xmax) * (2 - 2 * xmax) - xmax * xmax
    FPl = 3 * FQl - 2 * LZ - 3 * (LA + smax) * (LA + smax)
    CPb = 3 * (1 - g * numin * b) + b * c * c * (2 * LZ + 3 * (LA + smax) * (LA + smax)) / numin
    out = dict(LQ=LQ, zmax=zmax, wmax=wmax, umax=umax, xmax=xmax, smax=smax, amax=amax, spmax=spmax,
               numin=numin, numax=numax, LA=LA, LZ=LZ, xpmax=xpmax, gam=gam)
    for i in (1, 2):
        Ws, Wt = Wv[i]
        out["BS+%d" % i] = 4 - sigma * g * numax - c * zmax * vmax0(CPb) - Wt - WV
        out["BS-%d" % i] = (4 - sigma * g * numax - sigma * CQb / b
                            - b * c * c * vmax0(-FPl) * c * zmax / numin - Wt - WV)
        out["BN%d" % i] = sigma * numin - Ws
    return out


def shown_up(value_hi, shown):
    """an upper bound printed rounded up: shown >= value > shown - one unit"""
    digits = len(shown.split(".")[1])
    return Fr(shown) >= value_hi and Fr(shown) - Fr(1, 10**digits) < value_hi


def shown_down(value_lo, shown):
    """a lower bound printed rounded down: shown <= value < shown + one unit"""
    digits = len(shown.split(".")[1])
    return Fr(shown) <= value_lo and value_lo < Fr(shown) + Fr(1, 10**digits)


SCALAR_TABLE = [   # L_Q, s_max, s'_max, 1/(1-2s'_max), nu_min, BS+, BS-, BN
    ("0.04769", "0.01517", "0.04277", "1.0936", "0.9848", "3.0620", "3.2059", "0.4893"),
    ("0.10968", "0.03609", "0.09814", "1.2442", "0.9639", "2.5324", "2.9074", "0.4416"),
    ("0.20123", "0.06949", "0.17987", "1.5619", "0.9305", "0.2398", "0.8998", "0.1333"),
]


def min_lo(out, key):
    return min(out[key + "1"].a, out[key + "2"].a)


def part2():
    print("Part 2: scalar certificate (exact rational intervals)")
    results = []
    for (clo, chi), row in zip(SEGMENTS, SCALAR_TABLE):
        o = scalar_certificate(clo, chi, **CONST)
        results.append(o)
        seg = "[%s, %s]" % (clo, chi)
        pos = all(o[key].a > 0 for key in ("BS+1", "BS+2", "BS-1", "BS-2", "BN1", "BN2"))
        report("scalar certificate on %s: BS_+^(i), BS_-^(i), BN^(i) > 0 for i = 1, 2" % seg, pos,
               "min BS+ %.6f, min BS- %.6f, min BN %.6f"
               % (float(min_lo(o, "BS+")), float(min_lo(o, "BS-")), float(min_lo(o, "BN"))))
        side = (o["smax"].b < Fr(1, 2) and o["spmax"].b < Fr(1, 2) and o["spmax"].b < Fr(1, 4)
                and (o["zmax"] - SIGMA / CONST["b"]).a > 0 and o["xmax"].b <= 1 and o["numin"].a > 0)
        report("scalar certificate on %s: s_max < 1/2, s'_max < 1/4, z_max - 1/(2b) > 0, x_max <= 1, nu_min > 0"
               % seg, side)
        cols = [("L_Q", o["LQ"].b, row[0], shown_up), ("s_max", o["smax"].b, row[1], shown_up),
                ("s'_max", o["spmax"].b, row[2], shown_up), ("1/(1-2s'_max)", o["gam"].b, row[3], shown_up),
                ("nu_min", o["numin"].a, row[4], shown_down), ("min BS+", min_lo(o, "BS+"), row[5], shown_down),
                ("min BS-", min_lo(o, "BS-"), row[6], shown_down), ("min BN", min_lo(o, "BN"), row[7], shown_down)]
        for name, val, shown, test in cols:
            report("scalar table %s, %s: page %s (%s)" % (seg, name, shown,
                                                       "upper, rounded up" if test is shown_up else
                                                       "lower, rounded down"),
                   test(val, shown), "%.8f" % float(val))
    # Fact 2 and other numbers
    lq5 = LQ_point(Fr(1, 5))
    report("Fact 2: 1/5 < sqrt(4/7), L_Q(1/5) ~ 0.20122 (within one unit of the last digit)",
           Fr(1, 25) < Fr(4, 7) and abs(lq5.a - Fr("0.20122")) < Fr(1, 10**5)
           and abs(lq5.b - Fr("0.20122")) < Fr(1, 10**5), "%.8f" % float(lq5.a))
    bnd = 225 * Fr(1, 25) / (48 - 138 * Fr(1, 25))
    report("Fact 2: 225 c^2/(48 - 138 c^2) at 1/5 is 9/42.48 <= 0.21187 and >= L_Q(1/5)",
           bnd == Fr(9) / Fr("42.48") and bnd <= Fr("0.21187") and lq5.b <= bnd, "%.8f" % float(bnd))
    pt = scalar_certificate(Fr(1, 5), Fr(1, 5), **CONST)
    report("Sec. 7: s_max(1/5) ~ 0.06766 (and ~ 0.0677 in the evidence paragraph)",
           abs(pt["smax"].a - Fr("0.06766")) < Fr(5, 10**6) and abs(pt["smax"].b - Fr("0.0677")) < Fr(5, 10**5),
           "%.8f" % float(pt["smax"].a))
    report("Sec. 7: the envelope s_max of the last segment exceeds s_max(1/5)",
           results[2]["smax"].b > pt["smax"].b)
    # Section 9 and the evidence paragraph
    seg9 = (Fr(1, 5), Fr(21, 100))
    o14 = scalar_certificate(*seg9, **dict(CONST, k=Fr(14)))
    m14 = min(min_lo(o14, "BS+"), min_lo(o14, "BS-"), min_lo(o14, "BN"))
    report("Sec. 9: k = 14 on [1/5, 21/100]: smallest scalar lower bound ~ 5e-5 (positive)",
           Fr(4, 10**5) <= m14 < Fr(6, 10**5), "%.3e" % float(m14))
    o16 = scalar_certificate(*seg9, **dict(CONST, k=Fr(16)))
    m16 = min_lo(o16, "BS+")
    report("Sec. 9: k = 16 on [1/5, 21/100]: min_i BS_+^(i) lower bound ~ -0.28",
           Fr("-0.285") <= m16 < Fr("-0.275"), "%.4f" % float(m16))
    for label, override in (("k = 30", dict(k=Fr(30))), ("coefficient 1/8 of breve s", dict(sigma=Fr(1, 8)))):
        neg = []
        for clo, chi in SEGMENTS:
            o = scalar_certificate(clo, chi, **dict(CONST, **override))
            mn = min(min_lo(o, "BS+"), min_lo(o, "BS-"), min_lo(o, "BN"))
            if mn < 0:
                neg.append("[%s, %s] %.4f" % (clo, chi, float(mn)))
        report("evidence paragraph: with %s some scalar lower bound is negative" % label, bool(neg),
               "; ".join(neg) if neg else "none negative")
    return results


# --------------------------------------------------------------------- part 3
def part3():
    print("Part 3: side conditions (S1)-(S5) (exact rationals)")
    b, k, g, ell = CONST["b"], CONST["k"], CONST["g"], CONST["ell"]
    report("(S1): b >= 1/2, g > 1, ell^2 >= 12, 1/2 <= 4b",
           b >= Fr(1, 2) and g > 1 and ell * ell >= 12 and Fr(1, 2) <= 4 * b)
    s2a = [Fr("0.9275"), Fr("0.8759375"), Fr("0.80375")]
    s2b = [Fr("0.95875"), Fr("0.9071875"), Fr("0.835")]
    s3 = ["0.6643", "0.6225", "0.5549"]
    s4 = ["0.5951", "0.3830", "0.1576"]
    for i, (clo, chi) in enumerate(SEGMENTS):
        seg = "[%s, %s]" % (clo, chi)
        report("(S1) on %s: 12 - 21 cbar^2 > 0, 48 - 138 cbar^2 > 0" % seg,
               12 - 21 * chi**2 > 0 and 48 - 138 * chi**2 > 0)
        v1, v2 = 2 - g * (1 + 4 * chi**2), 1 - 4 * g * chi**2
        report("(S2) on %s: 2 - g(1 + 4 cbar^2) = %s > 0, 1 - 4 g cbar^2 = %s > 0" % (seg, s2a[i], s2b[i]),
               v1 == s2a[i] and v2 == s2b[i] and v1 > 0 and v2 > 0)
        lqb = 225 * chi**2 / (48 - 138 * chi**2)
        lq = LQ_point(chi)
        marg3 = b * (1 - chi**2) - k * chi**3 * (1 - chi)**2 * sq_hi(4 + lqb) / 2
        report("(S3) on %s: b(1-c^2) - k c^3 (1-c)^2 sqrt(4 + L_Q)/2 >= %s (Fact 2 bound, sqrt above; truncated)"
               % (seg, s3[i]), lq.b <= lqb and Fr(s3[i]) <= marg3 < Fr(s3[i]) + Fr(1, 10**4),
               "%.6f" % float(marg3))
        marg4 = 1 - chi * (4 + lqb)
        report("(S4) on %s: 1 - cbar(4 + 225 cbar^2/(48 - 138 cbar^2)) >= %s (truncated)" % (seg, s4[i]),
               Fr(s4[i]) <= marg4 < Fr(s4[i]) + Fr(1, 10**4), "%.6f" % float(marg4))
    report("(S1): at cbar = 1/5, 12 - 21 cbar^2 = 11.16 and 48 - 138 cbar^2 = 42.48",
           12 - 21 * Fr(1, 25) == Fr("11.16") and 48 - 138 * Fr(1, 25) == Fr("42.48"))
    h12 = CONST["h12"]
    report("(S5): h1, h2, h3, h4 > 0, h12 = (1+h1)(1+h2) = 9/4 is dyadic",
           all(CONST[n] > 0 for n in ("h1", "h2", "h3", "h4"))
           and h12 == (1 + CONST["h1"]) * (1 + CONST["h2"])
           and h12.denominator & (h12.denominator - 1) == 0)


# --------------------------------------------------------------------- part 4
def part4(scalar_results):
    print("Part 4: example table of initial-box upper ends, segment [3/20, 1/5]")
    cbar = Fr(1, 5)
    LQ = LQ_point(cbar)
    wmax = 1 + LQ / 4
    lqc2 = Fr(225) / (48 - 138 * cbar**2)
    nub = 1 + 4 * cbar**2 * wmax
    exact = {
        "w-1": LQ / 4,
        "x/c": vsqrt(wmax),
        "y/c": vsqrt(lqc2 * nub + 12 * wmax),
        "m/c": vsqrt(lqc2 * nub / 12 + wmax),
        "-nu_o": scalar_certificate(cbar, cbar, **CONST)["smax"],
    }
    table = {"w-1": ("0.0503066590419898", "0.0503066590419390"), "x/c": ("1.02516", "1.02485"),
             "y/c": ("4.33573", "4.33479"), "m/c": ("1.25162", "1.25135"), "-nu_o": ("0.06949", "0.06766")}
    for key, (first, second) in table.items():
        ex = exact[key]
        digits = len(second.split(".")[1])
        tol = max(Fr(1, 10**digits), Fr(1, 10**14))
        report("initial box, %s: second column %s >= exact %.16f and within %s of it"
               % (key, second, float(ex.b), "1e-%d" % min(digits, 14)),
               Fr(second) >= ex.b and Fr(second) - ex.a < tol, "difference %.1e" % float(Fr(second) - ex.a))
        report("initial box, %s: first column %s >= exact, and contains the second" % (key, first),
               Fr(first) >= ex.b and Fr(first) >= Fr(second))
    report("initial box: the first column's -nu_o is the s_max upper bound of the scalar table (0.06949)",
           shown_up(scalar_results[2]["smax"].b, "0.06949"))


# --------------------------------------------------------------------- part 5
class Num:
    """number type for the matrix code: float or mpmath"""

    def __init__(self, use_mp):
        self.mp = use_mp
        self.sqrt = mp.sqrt if use_mp else math.sqrt
        self.num = (lambda v: mp.mpf(v)) if use_mp else float
        self.tol = mp.mpf(10)**(-75) if use_mp else 1e-28

    def frac(self, q):
        return mp.mpf(q.numerator) / q.denominator if self.mp else float(q)


def mm(P, Q):
    n, k, l = len(P), len(Q), len(Q[0])
    return [[sum(P[i][t] * Q[t][j] for t in range(k)) for j in range(l)] for i in range(n)]


def fro2(P):
    return sum(v * v for row in P for v in row)


def matvec(P, v):
    return [sum(P[i][j] * v[j] for j in range(len(v))) for i in range(len(P))]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def jacobi(M, nm):
    """eigen-decomposition of a symmetric matrix: (values, vectors as columns)"""
    n = len(M)
    A = [row[:] for row in M]
    Vv = [[nm.num(1) if i == j else nm.num(0) for j in range(n)] for i in range(n)]
    scale = fro2(A) + nm.num(1)
    for _ in range(60):
        off = sum(A[i][j]**2 for i in range(n) for j in range(i + 1, n))
        if off <= nm.tol * scale:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if A[p][q] == 0:
                    continue
                th = (A[q][q] - A[p][p]) / (2 * A[p][q])
                t = (1 if th >= 0 else -1) / (abs(th) + nm.sqrt(th * th + 1))
                cs = 1 / nm.sqrt(t * t + 1)
                sn = t * cs
                for kk in range(n):
                    akp, akq = A[kk][p], A[kk][q]
                    A[kk][p], A[kk][q] = cs * akp - sn * akq, sn * akp + cs * akq
                for kk in range(n):
                    apk, aqk = A[p][kk], A[q][kk]
                    A[p][kk], A[q][kk] = cs * apk - sn * aqk, sn * apk + cs * aqk
                for kk in range(n):
                    vkp, vkq = Vv[kk][p], Vv[kk][q]
                    Vv[kk][p], Vv[kk][q] = cs * vkp - sn * vkq, sn * vkp + cs * vkq
    return [A[i][i] for i in range(n)], Vv


def top_eig(M, nm):
    vals, vecs = jacobi(M, nm)
    i = max(range(len(vals)), key=lambda j: vals[j])
    return vals[i], [vecs[r][i] for r in range(len(vals))]


def frame(G, nm):
    """orthonormal 4x4 frame: Gram-Schmidt on the columns of I + G"""
    cols = []
    for j in range(4):
        v = [(nm.num(1) if i == j else nm.num(0)) + G[i][j] for i in range(4)]
        for uu in cols:
            d = dot(v, uu)
            v = [v[i] - d * uu[i] for i in range(4)]
        nv = nm.sqrt(dot(v, v))
        cols.append([t / nv for t in v])
    return [[cols[j][i] for j in range(4)] for i in range(4)]


def diag_octet(M, F1, F2, nm):
    """keep the diagonal of each share's block in the octet, remove the cross block"""
    out = [[nm.num(0)] * 8 for _ in range(8)]
    for off, F in ((0, F1), (4, F2)):
        for j in range(4):
            f = [F[i][j] for i in range(4)]
            blk = [[M[off + i][off + l] for l in range(4)] for i in range(4)]
            d = dot(f, matvec(blk, f))
            for i in range(4):
                for l in range(4):
                    out[off + i][off + l] += d * f[i] * f[l]
    return out


def coords8(S, nm):
    A = [S[i][:4] for i in range(4)]
    B = [S[i][4:] for i in range(4)]
    D = [S[i][4:] for i in range(4, 8)]
    z = sum(A[i][i] for i in range(4))
    w = z / 4
    X = [[A[i][j] - (w if i == j else 0) for j in range(4)] for i in range(4)]
    al = fro2(X)
    ub = fro2(B)
    sb = 1 - fro2(D)
    lamD, u = top_eig(D, nm)
    beta = matvec(B, u)
    bn = nm.sqrt(dot(beta, beta))
    x = bn / 2
    e = [t / bn for t in beta]
    Xe = matvec(X, e)
    m = dot(e, Xe) / 3
    yt2 = al - 12 * m * m
    rvec = [Xe[i] - 3 * m * e[i] for i in range(4)]
    r2 = dot(rvec, rvec)
    Rn2 = yt2 - 2 * r2
    yt = nm.sqrt(yt2) if yt2 > 0 else nm.num(0)
    th = nm.sqrt(Rn2 if Rn2 > 0 else nm.num(0)) / yt if yt > 0 else nm.num(0)
    return dict(A=A, B=B, D=D, z=z, w=w, L=z - 4, X=X, al=al, ub=ub, sb=sb, Q=al - 3 * ub, u=u,
                tau=1 - lamD, beta=beta, x=x, e=e, m=m, yt=yt, yt2=yt2, r=rvec, r2=r2, th=th,
                upp=ub - dot(beta, beta))


def page_scalars(c, w, x, m, y, th, nu, nm, b, k, g, h12):
    """the quantities of Section 4 (J.5.23 Section 5 with nu and a_Y of this page)"""
    sq = nm.sqrt
    s23, s6 = sq(nm.num(2) / 3), sq(nm.num(6))
    eps = 1 - c
    r2 = y * y * (1 - th * th) / 2
    rn = sq(r2) if r2 > 0 else nm.num(0)
    Rn = th * y
    varpi = w + 1 + 3 * m
    p2 = varpi**2 + r2
    p = sq(p2)
    zeta = 2 * w * m + 2 * m * m + x * x
    d = r2 / 2 - Rn**2 / 4
    zh = zeta + d / 3
    Bq = 2 * w + 2 * m
    FQ = Bq * Bq - x * x
    j0 = (3 * zh * varpi**2 + 2 * Bq * varpi * r2 - zh * r2) / p2
    j1 = rn * (Bq * (varpi**2 - r2) - 4 * zh * varpi) / p2
    j2 = r2 * (4 * zh - 2 * varpi * Bq) / p2
    y1sq = (2 * j1**2 + nm.num(2) / 3 * j2**2 + (2 * w - 2 * m)**2 * Rn**2
            + nm.num(8) / 3 * (2 * w - 2 * m) * s23 * Rn * r2 * abs(j0) / p2)
    y1 = sq(y1sq) if y1sq > 0 else nm.num(0)
    y2 = sq(nm.num(4) / 3 * Rn**2 * r2 + (s23 * r2 + Rn**2 / s6)**2)
    yp = y1 + y2
    aG = b * (1 - c * c) * nu
    aY = h12 * k * c**3 * x * p
    den = aG - aY * eps**2
    CQ = 1 - g * nu * b + b * c * c * FQ / nu
    Cre = aY * aG * c * c * yp**2 / (den * nu * nu)
    br = (-(20 * w * m + 4 * m * m + x * x) * Rn**2 + (8 * w * m + 8 * m * m - 6 * x * x) * r2
          - (12 * w + 4 * m) * s23 * Rn * r2 - (4 * w - 4 * m) * Rn**3 / s6 + nm.num(4) / 3 * d * d)
    R = b * c * c / nu * br + g * nu * k * c * c * x * y * y - Cre
    BL = 1 + w - 1 / b - c * c * FQ / nu
    Pm = 12 * (w - 1) * x * x * (3 * w + 1 + 6 * m)
    Qb = 12 * (m * m - x * x) + y * y
    S2 = 2 - g * nu + (w - 1)
    return dict(p=p, varpi=varpi, FQ=FQ, den=den, CQ=CQ, Cre=Cre, R=R, BL=BL, Pm=Pm, Qb=Qb, S2=S2, yp=yp)


def window(c, nm, sigma):
    """Section 6 window quantities at the point c"""
    sq = nm.sqrt
    lead, mid = 12 - 21 * c * c, 48 - 30 * c * c
    LQ = (mid + sq(mid * mid + 36 * c * c * lead)) / (2 * lead) - 4
    b = nm.frac(CONST["b"])
    zmax = 4 + LQ
    wmax = 1 + LQ / 4
    umax = c * c * zmax
    xmax = sq(umax) / 2
    smax = LQ * (1 + umax) / (zmax - sigma / b)
    amax = LQ * (1 + umax) + 3 * umax
    numin = 1 - smax
    LA = wmax + sq(nm.num(3)) / 2 * sq(amax)
    return dict(LQ=LQ, zmax=zmax, wmax=wmax, umax=umax, xmax=xmax, smax=smax, amax=amax,
                spmax=amax / zmax, numin=numin, numax=1 + umax, LA=LA,
                LZ=2 * wmax * sq(amax) + sq(nm.num(3)) / 2 * (amax + umax),
                xpmax=c * xmax * (LA + 1) / numin)


def build_state(par, c, Wn, nm):
    """S from Omega = sum v v^T with the first-share parts rescaled so that L = t_ell L_Q"""
    vecs = [par["v"]] + par["P"]
    tA = sum(v[i]**2 for v in vecs for i in range(4))
    tD = sum(v[i]**2 for v in vecs for i in range(4, 8))
    lo_t = nm.num(1) / 10**6
    tl = min(max(par["t_ell"], lo_t), 1 - lo_t)          # 0 < L < L_Q, away from the ends
    sc = nm.sqrt((4 + tl * Wn["LQ"]) * tD / tA)
    vecs = [[sc * v[i] for i in range(4)] + v[4:] for v in vecs]
    Om = [[sum(v[i] * v[j] for v in vecs) for j in range(8)] for i in range(8)]
    F1, F2 = frame(par["G1"], nm), frame(par["G2"], nm)
    dg = diag_octet(Om, F1, F2, nm)
    eps = 1 - c
    S = [[(c * Om[i][j] + eps * dg[i][j]) / tD for j in range(8)] for i in range(8)]
    return S


def evaluate(par, c, nm, consts, Wn, BSN, sigma):
    """margins (E - bound)/(nu U), E_beta/(nu U) and U'/U, or None if infeasible"""
    b, k, g, h1, h12 = consts
    S = build_state(par, c, Wn, nm)
    C = coords8(S, nm)
    if not (C["x"] > 0 and C["yt"] > 0):
        return None
    w, L, x, m, yt = C["w"], C["L"], C["x"], C["m"], C["yt"]
    S2m = mm(S, S)
    N = [S2m[i][4:] for i in range(4, 8)]
    nu = sum(N[i][i] for i in range(4))
    eps = 1 - c
    F1, F2 = frame(par["H1"], nm), frame(par["H2"], nm)
    dg = diag_octet(S2m, F1, F2, nm)
    Sp = [[(c * S2m[i][j] + eps * dg[i][j]) / nu for j in range(8)] for i in range(8)]
    Cp = coords8(Sp, nm)
    A = C["A"]
    lamA = max(jacobi(A, nm)[0])
    nub = 1 + 4 * x * x
    nuo = nu - nub
    beta = C["beta"]
    X = C["X"]
    XX = mm(X, X)
    Zb = [[2 * w * X[i][j] + XX[i][j] + beta[i] * beta[j] for j in range(4)] for i in range(4)]
    trz = sum(Zb[i][i] for i in range(4)) / 4
    for i in range(4):
        Zb[i][i] -= trz
    Zn = nm.sqrt(fro2(Zb))
    ps = page_scalars(c, w, x, m, yt, C["th"], nu, nm, b, k, g, h12)
    xp = c * x * ps["p"] / nu
    LQ = Wn["LQ"]
    feas = (0 <= L <= LQ and x * x <= c * c * w and x <= Wn["xmax"] and w + 3 * m >= 4 * x * x / c
            and ps["Qb"] <= LQ * nub - 2 * L - L * L / 4
            and C["sb"] <= Wn["smax"] and Cp["sb"] <= Wn["spmax"] and C["al"] <= Wn["amax"]
            and Cp["al"] <= Wn["amax"]
            and C["upp"] <= c * C["z"] * C["tau"] <= c * Wn["zmax"] * C["tau"] <= C["tau"] <= C["sb"]
            and -Wn["smax"] <= nuo <= 0 and Wn["numin"] <= nu <= nub <= min(1 + 4 * c * c * w, Wn["numax"])
            and lamA <= Wn["LA"] and Zn <= Wn["LZ"] and ps["p"] <= lamA + 1 <= Wn["LA"] + 1
            and xp <= Wn["xpmax"]
            and 0 <= Cp["L"] <= LQ and C["sb"] < nm.num(1) / 2)
    if not feas:
        return None
    U = L + b * C["Q"] + sigma * C["sb"] - k * c * c * x * yt * yt
    if not (U > 0 and w - m >= 0 and ps["den"] > 0 and (ps["Qb"] >= 0 or ps["CQ"] >= 0)):
        return None
    Up = Cp["L"] + b * Cp["Q"] + sigma * Cp["sb"] - k * c * c * Cp["x"] * Cp["yt"]**2
    E = nu * Up - g * nu * U
    # i as in the proof of Lemma 8: delta = beta' - 2 x_p e', u' with <u, u'> >= 0
    up = Cp["u"]
    if dot(up, C["u"]) < 0:
        up = [-t for t in up]
    Bp = Cp["B"]
    betap = matvec(Bp, up)
    pv = [ps["varpi"] * C["e"][i] + C["r"][i] for i in range(4)]
    ep = [t / ps["p"] for t in pv]
    delta = [betap[i] - 2 * xp * ep[i] for i in range(4)]
    dd = dot(delta, ep)
    dperp = [delta[i] - dd * ep[i] for i in range(4)]
    t1 = (1 + h1) * nm.sqrt(dot(delta, delta)) / 2
    t2 = (1 + 1 / h1) * nm.num(4) / 3 * nm.sqrt(dot(dperp, dperp))
    i = 1 if t1 >= t2 else 2
    if ps["Qb"] >= 0:
        Eb = L * (2 - g * nu + L / 4) + ps["CQ"] * ps["Qb"] + b * c * c * ps["Pm"] / nu + ps["R"]
        bound = Eb + BSN["BS+%d" % i] * C["sb"] + BSN["BN%d" % i] * Cp["sb"]
    else:
        Eb = L * ps["BL"] + b * c * c * ps["Pm"] / nu + ps["R"] + ps["CQ"] / b * k * c * c * x * yt * yt
        bound = Eb + BSN["BS-%d" % i] * C["sb"] + BSN["BN%d" % i] * Cp["sb"]
    return ((E - bound) / (nu * U), Eb / (nu * U), Up / U, ps["Qb"] < 0)


def random_par(rng, kind):
    g = rng.gauss
    z = 4.0
    if kind == 0:      # unbiased first-share part, second share along one cell, small noise
        a = [math.sqrt(z) / 2 * rng.choice((-1, 1)) for _ in range(4)]
        d = [1.0] + [g(0, 0.02) for _ in range(3)]
        sP, sG, sH = rng.choice((1e-3, 1e-2, 0.05)), rng.choice((0.0, 0.02, 0.1)), rng.choice((0.0, 0.05, 0.3))
    elif kind == 1:    # B_perp pushed: second-share noise orthogonal to d
        a = [math.sqrt(z) / 2 * rng.choice((-1, 1)) + g(0, 0.05) for _ in range(4)]
        d = [1.0] + [g(0, 0.1) for _ in range(3)]
        sP, sG, sH = rng.choice((0.02, 0.05, 0.1)), rng.choice((0.0, 0.05)), rng.choice((0.0, 0.1, 0.5))
    else:              # general
        a = [g(0, 1) for _ in range(4)]
        d = [g(0, 1) for _ in range(4)]
        sP, sG, sH = rng.choice((1e-3, 1e-2, 0.1)), rng.choice((0.0, 0.1, 0.5)), rng.choice((0.0, 0.3, 1.0))
    P = []
    for _ in range(2):
        q = [g(0, sP) for _ in range(8)]
        if kind == 1:
            q[4] = 0.0
        P.append(q)
    return dict(v=a + d, P=P, t_ell=rng.uniform(0.0, 1.0),
                G1=[[g(0, sG) for _ in range(4)] for _ in range(4)],
                G2=[[g(0, sG) for _ in range(4)] for _ in range(4)],
                H1=[[g(0, sH) for _ in range(4)] for _ in range(4)],
                H2=[[g(0, sH) for _ in range(4)] for _ in range(4)])


def flatten(par):
    out = list(par["v"]) + [t for q in par["P"] for t in q] + [par["t_ell"]]
    for key in ("G1", "G2", "H1", "H2"):
        out += [t for row in par[key] for t in row]
    return out


def unflatten(vec, conv):
    it = iter(conv(t) for t in vec)
    v = [next(it) for _ in range(8)]
    P = [[next(it) for _ in range(8)] for _ in range(2)]
    par = dict(v=v, P=P, t_ell=next(it))
    for key in ("G1", "G2", "H1", "H2"):
        par[key] = [[next(it) for _ in range(4)] for _ in range(4)]
    return par


def part5():
    print("Part 5: NUMERICAL side check of Lemma 8 on true 8x8 beats (not part of the proof)")
    rng = random.Random(20261207)
    fl = Num(False)
    b, k, g = (float(CONST[n]) for n in ("b", "k", "g"))
    consts_f = (b, k, g, float(CONST["h1"]), float(CONST["h12"]))
    for c in (0.05, 0.1, 0.15, 0.2):
        cF = Fr(c)
        sc = scalar_certificate(cF, cF, **CONST)
        BSN_exact = {key: sc[key].a for key in ("BS+1", "BS+2", "BS-1", "BS-2", "BN1", "BN2")}
        BSN = {key: float(v) for key, v in BSN_exact.items()}
        Wn = window(c, fl, float(SIGMA))
        best = {0: [], 1: [], 2: []}   # five worst states for 0: E - bound, 1: E_beta,
        #                                  2: E - bound among states with Q_beta < 0

        def keep(j, val, vec):
            best[j].append((val, vec))
            best[j].sort(key=lambda t: t[0])
            del best[j][5:]

        n_ok = n_try = n_neg_q = 0
        min_ratio = math.inf
        starts = []
        for it in range(3000):
            par = random_par(rng, it % 3)
            n_try += 1
            r = evaluate(par, c, fl, consts_f, Wn, BSN, float(SIGMA))
            if r is None:
                continue
            n_ok += 1
            n_neg_q += r[3]
            min_ratio = min(min_ratio, r[2])
            starts.append((r[0], par))
            for j in (0, 1):
                keep(j, r[j], flatten(par))
            if r[3]:
                keep(2, r[0], flatten(par))
        # hill climbs from the worst states for each margin
        starts.sort(key=lambda t: t[0])
        seeds = [flatten(p) for _, p in starts[:4]]
        if best[1]:
            seeds.append(best[1][0][1])
        for si, seed in enumerate(seeds):
            j = 1 if si == len(seeds) - 1 and best[1] else 0
            cur = list(seed)
            rc = evaluate(unflatten(cur, float), c, fl, consts_f, Wn, BSN, float(SIGMA))
            if rc is None:
                continue
            cur_val = rc[j]
            step = 0.02
            for _ in range(1500):
                cand = list(cur)
                for idx in rng.sample(range(len(cand)), 6):
                    cand[idx] += rng.gauss(0, step) * (1 + abs(cand[idx]))
                rr = evaluate(unflatten(cand, float), c, fl, consts_f, Wn, BSN, float(SIGMA))
                if rr is None:
                    step = max(step * 0.97, 1e-5)
                    continue
                n_ok += 1
                n_neg_q += rr[3]
                min_ratio = min(min_ratio, rr[2])
                for jj in (0, 1):
                    keep(jj, rr[jj], cand)
                if rr[3]:
                    keep(2, rr[0], cand)
                if rr[j] < cur_val:
                    cur, cur_val = cand, rr[j]
                    step = min(step * 1.1, 0.2)
                else:
                    step = max(step * 0.97, 1e-5)
        mp.mp.dps = 40
        nmp = Num(True)
        cm = mp.mpf(cF.numerator) / cF.denominator
        Wm = window(cm, nmp, nmp.frac(SIGMA))
        consts_m = tuple(nmp.frac(CONST[n]) for n in ("b", "k", "g", "h1", "h12"))
        BSNm = {key: nmp.frac(v) for key, v in BSN_exact.items()}
        names = {0: "(E - bound)/(nu U) >= 0", 1: "E_beta/(nu U) >= 0",
                 2: "(E - bound)/(nu U) >= 0 among states with Q_beta < 0"}
        for j in (0, 1, 2):
            if j == 2 and not best[j]:
                print("       c = %.2f: no feasible state with Q_beta < 0 found" % c)
                continue
            if not best[j]:
                report("NUMERICAL: c = %.2f: feasible states found" % c, False, "%d tried" % n_try)
                continue
            # recompute the worst states with 40 digits; a state that is feasible in floating
            # point but not with 40 digits (it sits on a constraint) is skipped and counted
            skipped, rm, val = 0, None, None
            for val, vec in best[j]:
                rm = evaluate(unflatten(vec, mp.mpf), cm, nmp, consts_m, Wm, BSNm, nmp.frac(SIGMA))
                if rm is not None and (j < 2 or rm[3]):
                    break
                rm = None
                skipped += 1
            detail = ("float %.3e, 40-digit %s, %d worse states infeasible at 40 digits"
                      % (val, mp.nstr(rm[j if j < 2 else 0], 6) if rm is not None else "none", skipped))
            if j == 2:      # information only: how often the branch Q_beta < 0 is met
                print("       c = %.2f: min %s over %d states: %s" % (c, names[j], n_neg_q, detail))
                continue
            report("NUMERICAL: c = %.2f: min %s over %d feasible states (random and hill climbs)"
                   % (c, names[j], n_ok), rm is not None and rm[j] >= 0, detail)
        print("       c = %.2f: %d random starts tried, %d feasible evaluations in all, %d with Q_beta < 0,"
              " smallest U'/U seen %.4f" % (c, n_try, n_ok, n_neg_q, min_ratio), flush=True)


# --------------------------------------------------------------------- part 6
def page_requirements(region, c, w, x, m, y, th, nuo, consts):
    """the required quantities of Section 7 from the formulas of Section 4 (40 digits)"""
    b, k, g, h12 = consts
    nm = Num(True)
    nu = 1 + 4 * x * x + nuo
    ps = page_scalars(c, w, x, m, y, th, nu, nm, b, k, g, h12)
    CQ, R, BL, S2, Qb = ps["CQ"], ps["R"], ps["BL"], ps["S2"], ps["Qb"]
    L = 4 * (w - 1)
    if region == 1:
        phi = k * c * c / b if Qb < 0 else min(k * c * c / b, Qb / (x * y * y))
        main = (R / (x * y * y) + CQ * phi + L * max(min(BL, S2), 0) / (x * y * y)) / (c * c)
    elif region == 2:
        main = CQ * (1 - 12 * (x / y)**2 + 12 * m * m / (y * y)) + R / (y * y)
    else:
        main = CQ + R / (y * y)
    return [main, CQ, BL if region == 1 else None, 2 * (w - m), ps["den"], S2]


def part6(program):
    print("Part 6: comparison with the point mode of %s" % program)
    rng = random.Random(4243)
    mp.mp.dps = 40
    nmp = Num(True)
    consts = tuple(nmp.frac(CONST[n]) for n in ("b", "k", "g", "h12"))
    ell = float(CONST["ell"])
    for seg, (clo, chi) in enumerate(SEGMENTS, start=1):
        sc = scalar_certificate(chi, chi, **CONST)
        smax = float(sc["smax"].a)
        lq = float(LQ_point(chi).a)
        wm1max = lq / 4
        for region in (1, 2, 3):
            pts = []
            while len(pts) < 300:
                c = rng.uniform(max(float(clo), 0.005), float(chi))
                wm1 = rng.uniform(0, wm1max)
                th = rng.uniform(0, 1)
                nuo = -rng.uniform(0, smax)
                if region == 1:
                    v = [c, wm1, rng.uniform(0.05, 1.02), rng.uniform(-1, 1), rng.uniform(0.05, ell), th, nuo]
                elif region == 2:
                    v = [c, wm1, rng.uniform(0.05, 4.3), rng.uniform(0, 1 / ell), rng.uniform(-1.25, 1.25), th, nuo]
                    if v[2] * v[3] > math.sqrt(1 + wm1):
                        continue
                else:
                    v = [c, wm1, rng.uniform(0.05, 1.02), rng.uniform(-1.25, 1.25), rng.uniform(0.05, ell), th, nuo]
                pts.append(v)
            inp = "\n".join(" ".join(float.hex(z) for z in v) for v in pts) + "\n"
            out = subprocess.run([program, "--point", str(seg), str(region)], input=inp,
                                 capture_output=True, text=True, timeout=300)
            lines = [ln for ln in out.stdout.split("\n") if ln.strip()]
            ok = out.returncode == 0 and len(lines) == len(pts)
            worst_width = 0.0
            n_in = n_inf = 0
            for v, ln in zip(pts, lines):
                ivs = [float.fromhex(t) for t in ln.split()]
                cM, wm1, a2, a3, a4, th, nuo = [mp.mpf(z) for z in v]
                w = 1 + wm1
                if region == 1:
                    x = cM * a2
                    m = a3 * x
                    y = a4 * x
                elif region == 2:
                    y = cM * a2
                    x = a3 * y
                    m = cM * a4
                else:
                    x = cM * a2
                    m = cM * a3
                    y = a4 * x
                vals = page_requirements(region, cM, w, x, m, y, th, nuo, consts)
                inside = True
                for j, val in enumerate(vals):
                    if val is None:
                        continue
                    lo, hi = mp.mpf(ivs[2 * j]), mp.mpf(ivs[2 * j + 1])
                    if not (lo <= val <= hi):
                        inside = False
                    if j == 0 and (lo == -mp.inf or hi == mp.inf):
                        by_design = vals[1] < 0 or (region == 1 and min(vals[2], vals[5]) < 0)
                        n_inf += 1
                        if not by_design:
                            inside = False
                        continue
                    worst_width = max(worst_width, float((hi - lo) / (1 + abs(val))))
                n_in += inside
            report("point mode, segment %d, region %d: 40-digit page values inside the intervals at %d points,"
                   " relative width < 1e-12" % (seg, region, len(pts)),
                   ok and n_in == len(pts) and worst_width < 1e-12,
                   "%d inside, max width %.1e, %d infinite main intervals (allowed only where C_Q < 0"
                   " or, in region 1, min(BL_-, S2) < 0)" % (n_in, worst_width, n_inf))
    # one full run: exit status, initial box of the last segment, box counts of the page
    out = subprocess.run([program], capture_output=True, text=True, timeout=590)
    text = out.stdout
    report("full run of the certificate: exit status 0 and 'CERTIFICATE HOLDS'",
           out.returncode == 0 and "CERTIFICATE HOLDS" in text, "exit %d" % out.returncode)
    lines = text.split("\n")
    seg3 = [i for i, ln in enumerate(lines) if ln.startswith("segment [3/20, 1/5]")]
    ok_box = ok_cnt = False
    detail = "segment [3/20, 1/5] not found"
    if seg3:
        i0 = seg3[0]
        ub = [float(t) for t in lines[i0 + 1].split()[5::2]]
        page2 = ["0.0503066590419390", "1.02485", "4.33479", "1.25135", "0.06766"]
        ok_box = len(ub) == 5 and all(
            abs(Fr(p) - Fr(u)) < Fr(1, 10**len(p.split(".")[1])) for p, u in zip(page2, ub))
        boxes, depth = 0, 0
        for ln in lines[i0 + 2:i0 + 5]:
            tok = ln.replace(",", "").split()
            boxes += int(tok[tok.index("boxes") + 1])
            depth = max(depth, int(tok[tok.index("depth") + 1]))
        ok_cnt = boxes == 490017 and depth == 45
        detail = "upper ends %s; boxes %d, max depth %d" % (" ".join("%.16g" % u for u in ub), boxes, depth)
    report("full run: the initial box of [3/20, 1/5] matches the page's second column to the digits shown",
           ok_box, detail)
    report("full run: [3/20, 1/5] takes 483017 + 6527 + 473 = 490017 boxes, max depth 45, as the page"
           " reports for its second implementation (a description of one run, not part of the proof)",
           ok_cnt, detail)


def main():
    program = None
    args = sys.argv[1:]
    if args:
        if len(args) == 2 and args[0] == "--compare-with":
            program = args[1]
        else:
            print("usage: %s [--compare-with PROGRAM]" % sys.argv[0])
            return 2
    print("Python %s, SymPy %s, mpmath %s" % (sys.version.split()[0], sp.__version__, mp.__version__))
    part1()
    print("  elapsed %.1f s" % (time.time() - T0))
    res = part2()
    print("  elapsed %.1f s" % (time.time() - T0))
    part3()
    part4(res)
    print("  elapsed %.1f s" % (time.time() - T0))
    part5()
    print("  elapsed %.1f s" % (time.time() - T0))
    if program:
        part6(program)
        print("  elapsed %.1f s" % (time.time() - T0))
    print("%d of %d checks pass, %.1f s" % (N_CHECKS - N_FAILED, N_CHECKS, time.time() - T0))
    return 0 if N_FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
