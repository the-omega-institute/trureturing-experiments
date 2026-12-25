#!/usr/bin/env python3
"""Identities, exact side conditions and a numerical side check for
Appendix J.5.23 ("one cell in the second share: the pure-state threshold up
to retention 7/20").

Run with Python 3, SymPy and mpmath:

    python3 klein64-one-cell-threshold-identities.py
    python3 klein64-one-cell-threshold-identities.py --compare-with ./klein64-one-cell-threshold-certificate

Setting.  R^8 is split into two shares of four cells.  In the model of the
page the state lives on the first share and one fixed unit vector f_5 of the
second share, so a half-step S is a 5x5 positive semidefinite matrix
    S = [[A, beta], [beta^T, 1]]
(normalised so that the block of f_5 is 1).  One beat with retention c in a
frame of the first share is S' = (c S^2 + (1-c) diag S^2)/nu, nu = 1+|beta|^2,
where diag keeps the diagonal of the first-share block in that frame, keeps
the f_5 entry and removes the cross block.  With w = Tr A/4, L = 4w - 4,
X = A - w Pi_1, x = |beta|/2, e = beta/|beta|, m = e^T X e/3, the page
defines tilde y, r, R_perp, Q, varpi, p, zeta, d, zeta_hat, Z, Z_1, Z_2,
G_perp, F_Q, P_m, j_0, j_1, j_2, y_1, y_2 and the potential
V = L + bQ - k c^2 x tilde y^2.  The certificate (the companion C program)
checks scalar inequalities; this script checks the algebra and the exact
numbers around it.

What this script checks.
  Part 1, symbolic identities (exact, SymPy; residuals must be 0).  The
  frame is rotated so that e is the first coordinate vector; this loses no
  generality because every quantity is invariant under orthogonal changes of
  the first share.  r is a general vector orthogonal to e and R_perp a general
  traceless symmetric matrix on the complement of e.  In Lemma 3 the vector r
  is taken along the second coordinate vector, which is again no loss of
  generality (rotations fixing e), with R_perp still general.
    * Fact 3: f_Q(4,s) = -225 s, d f_Q/ds = -3(7r-3)(r-1), the expansion of
      f_Q in powers of r - 4, and d/dc c^3(1-c)^2 = c^2(1-c)(3-5c) used in (A3).
    * Section 3: the decomposition X = m T_e + (e r^T + r e^T) + R_perp, the
      orthogonality relations, ||T_e||^2 = 12, tilde y^2 = 2|r|^2 +
      ||R_perp||^2 = ||X||^2 - 12 m^2, (A + Pi_1) beta = 2 x p.
    * Fact 1: (F1) as an identity in A and beta, and Z = (A_{S^2})_0.
    * Lemma 1, Lemma 2 (with the intermediate formula for ||Z||^2), Lemma 3.
    * Fact 4: the identities behind its four bullets, in the eigenvalues
      mu_1, mu_2, mu_3 = -mu_1 - mu_2 and in a general traceless symmetric 3x3
      matrix, and G_perp = [r r^T]_perp + [R_perp^2]_perp.
  Part 2, exact rational arithmetic (fractions; square roots bounded on the
  safe side by rationals).
    * (A1), (A2), (A3) on each of the five segments of the table, and the
      displayed numbers 9.4275, 31.095, the three values of (A2), the three
      values of 1 - 4 g cbar^2, and the three margins of (A3) (the page
      truncates them; the script checks value >= displayed > value - 10^-4).
    * Fact 3 numbers: 7/20 < sqrt(4/7), L_Q(7/20) ~ 0.72641, the bound
      225*0.1225/31.095 <= 0.88640.
    * The sentence after (A3): k must be below about 34.9 with the rational
      bound and about 35.5 with L_Q(7/20) itself; k = 34 is below both.
    * The example table of initial-box upper ends in the segment
      [33/100, 7/20]: the "second" column agrees with the exact values to the
      digits shown, and every entry of the "first" column is at least the
      exact value.
  Part 3, numerical side check (NOT part of the proof).  On states satisfying
    (W1)-(W4) and the hypotheses of Lemma 4, the scalar lower bound E_- of
    Lemma 4 is compared with E = nu V' - g nu V computed from one true beat of
    the 5x5 matrices in a random frame of the first share: random samples and
    six constrained hill climbs (one from the worst random state) that
    maximise (E_- - E)/(1 + |E|), for c = 0.1,
    0.2, 0.3, 0.33, 0.35 with the constants of the segment.  The worst point
    of each c is recomputed from the matrices with 40 significant digits.
  Part 4 (only with --compare-with PROGRAM).  At random points of each region
    and each group of constants, the required quantities of Section 7 are
    evaluated with 40 digits from the formulas of Sections 5 and 6 in the
    original variables, and the intervals printed by the point mode of the C
    program are checked to contain them and to be narrow (where C_Q < 0 the
    program reports the lower end of the main quantity as -inf by design, so
    the width of that one interval is not tested at such points).

NOT checked here (paper arguments of the page): Fact 1 (F2), (F3) as
statements about diag, Fact 2, the inequalities of Fact 4 beyond the
identities above, the inequality steps of Lemmas 3, 4, 5, 6, the monotonicity
arguments in c, the region split, and the proof in Section 8.  The interval
certificate itself is the companion C program.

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


# Table of Section 7: segment -> (b, k, g, ell)
SEGMENTS = [
    (Fr(0), Fr(1, 10), Fr(11, 16), Fr(40), Fr(33, 32), Fr(4)),
    (Fr(1, 10), Fr(1, 4), Fr(11, 16), Fr(40), Fr(33, 32), Fr(4)),
    (Fr(1, 4), Fr(3, 10), Fr(11, 16), Fr(40), Fr(33, 32), Fr(4)),
    (Fr(3, 10), Fr(33, 100), Fr(25, 32), Fr(36), Fr(65, 64), Fr(4)),
    (Fr(33, 100), Fr(7, 20), Fr(51, 64), Fr(34), Fr(129, 128), Fr(7, 2)),
]
# the three groups of constants and the right ends of their last segments
GROUPS = [(2, Fr(3, 10)), (3, Fr(33, 100)), (4, Fr(7, 20))]


# --------------------------------------------------------------------- part 1
def part1():
    print("Part 1: symbolic identities (SymPy, exact)")
    # Fact 3
    r, s, c = sp.symbols("r s c", real=True)
    fQ = (12 - 21 * s) * r**2 - (48 - 30 * s) * r - 9 * s
    report("Fact 3: f_Q(4,s) = -225 s", is_zero(fQ.subs(r, 4) + 225 * s))
    report("Fact 3: d f_Q/ds = -3(7r-3)(r-1)", is_zero(sp.diff(fQ, s) + 3 * (7 * r - 3) * (r - 1)))
    report("Fact 3: f_Q = (12-21s)(r-4)^2 + (48-138s)(r-4) - 225s",
           is_zero(fQ - ((12 - 21 * s) * (r - 4)**2 + (48 - 138 * s) * (r - 4) - 225 * s)))
    report("(A3): d/dc c^3(1-c)^2 = c^2(1-c)(3-5c)",
           is_zero(sp.diff(c**3 * (1 - c)**2, c) - c**2 * (1 - c) * (3 - 5 * c)))

    w, m, x = sp.symbols("w m x", real=True)                  # w, m, breve x
    r2, r3, r4 = sp.symbols("r2 r3 r4", real=True)            # r
    a, bb, cc, dd, ff = sp.symbols("a b c d f", real=True)    # entries of R_perp
    I4 = sp.eye(4)
    e = sp.Matrix([1, 0, 0, 0])
    T = 4 * e * e.T - I4
    Pp = I4 - e * e.T
    rv = sp.Matrix([0, r2, r3, r4])
    Rp = sp.Matrix([[0, 0, 0, 0], [0, a, cc, dd], [0, cc, bb, ff], [0, dd, ff, -a - bb]])

    def tr0(M):
        return M - M.trace() / 4 * I4

    def ip(P, Q):
        return (P.T * Q).trace()

    def brk(M):            # [M]_perp
        PM = Pp * M * Pp
        return PM - PM.trace() / 3 * Pp

    X = m * T + (e * rv.T + rv * e.T) + Rp
    beta = 2 * x * e
    A = w * I4 + X
    # Section 3
    report("Sec. 3: Tr X = 0 and Tr R_perp = 0", is_zero(X.trace()) and is_zero(Rp.trace()))
    report("Sec. 3: m = e^T X e / 3", is_zero((e.T * X * e)[0] / 3 - m))
    report("Sec. 3: r = Pi_e^perp X e", mat_zero(Pp * X * e - rv))
    report("Sec. 3: R_perp = Pi_e^perp X Pi_e^perp + m Pi_e^perp", mat_zero(Pp * X * Pp + m * Pp - Rp))
    report("Sec. 3: <T_e, e r^T> = <T_e, R_perp> = <e r^T, R_perp> = 0, ||T_e||^2 = 12",
           is_zero(ip(T, e * rv.T)) and is_zero(ip(T, Rp)) and is_zero(ip(e * rv.T, Rp))
           and is_zero(ip(T, T) - 12))
    Xt = X - m * T
    yt2 = sp.expand(ip(Xt, Xt))
    rn2 = sp.expand((rv.T * rv)[0])
    Rn2 = sp.expand(ip(Rp, Rp))
    report("Sec. 3: tilde y^2 = 2|r|^2 + ||R_perp||^2 = ||X||^2 - 12 m^2",
           is_zero(yt2 - 2 * rn2 - Rn2) and is_zero(yt2 - ip(X, X) + 12 * m**2))
    varpi = w + 1 + 3 * m
    pvec = varpi * e + rv
    report("Sec. 3: (A + Pi_1) beta = 2 x p", mat_zero((A + I4) * beta - 2 * x * pvec))
    # Fact 1
    L = 4 * w - 4
    Q = ip(X, X) - 3 * (beta.T * beta)[0]
    nu = 1 + (beta.T * beta)[0]
    report("Fact 1 (F1): Tr(A^2 + beta beta^T) - 4 nu = 2L + L^2/4 + Q",
           is_zero((A * A + beta * beta.T).trace() - 4 * nu - (2 * L + L**2 / 4 + Q)))
    Z = 2 * w * X + tr0(X * X + beta * beta.T)
    report("Fact 1: (A^2 + beta beta^T)_0 = 2wX + (X^2 + beta beta^T)_0 = Z",
           mat_zero(tr0(A * A + beta * beta.T) - Z))
    # Lemma 1
    d = rn2 / 2 - Rn2 / 4
    zeta = 2 * w * m + 2 * m**2 + x**2
    zh = zeta + d / 3
    Z1 = zh * T + (2 * w + 2 * m) * (e * rv.T + rv * e.T)
    Z2 = tr0(Xt * Xt) - d / 3 * T
    Gp = brk(rv * rv.T + Rp * Rp)
    report("Lemma 1: T_e^2 = 2 T_e + 3 Pi_1", mat_zero(T * T - 2 * T - 3 * I4))
    report("Lemma 1: Z = Z_1 + (2w - 2m) R_perp + Z_2", mat_zero(Z - (Z1 + (2 * w - 2 * m) * Rp + Z2)))
    report("Lemma 1: <Z_2, T_e> = 0", is_zero(ip(Z2, T)))
    Rr = Rp * rv
    report("Lemma 1: ||Z_2||^2 = 2|R_perp r|^2 + ||G_perp||^2",
           is_zero(ip(Z2, Z2) - 2 * (Rr.T * Rr)[0] - ip(Gp, Gp)))
    # Lemma 2
    FQ = (2 * w + 2 * m)**2 - x**2
    Pm = 12 * (w - 1) * x**2 * (3 * w + 1 + 6 * m)
    report("Lemma 2: Q = 12(m^2 - x^2) + tilde y^2", is_zero(Q - (12 * (m**2 - x**2) + yt2)))
    Ab = (A + I4) * beta
    QS2 = ip(Z, Z) - 3 * (Ab.T * Ab)[0]
    rRr = (rv.T * Rp * rv)[0]
    trR3 = (Rp**3).trace()
    Zn2 = (12 * zh**2 + 2 * (2 * w + 2 * m)**2 * rn2 + (2 * w - 2 * m)**2 * Rn2 + ip(Z2, Z2)
           + (12 * w + 4 * m) * rRr + (4 * w - 4 * m) * trR3)
    report("Lemma 2: intermediate formula for ||Z||^2", is_zero(ip(Z, Z) - Zn2))
    report("Lemma 2: 3|(A + Pi_1) beta|^2 = 12 x^2 (varpi^2 + |r|^2)",
           is_zero(3 * (Ab.T * Ab)[0] - 12 * x**2 * (varpi**2 + rn2)))
    rhs = (FQ * Q + Pm - (20 * w * m + 4 * m**2 + x**2) * Rn2 + (8 * w * m + 8 * m**2 - 6 * x**2) * rn2
           + (12 * w + 4 * m) * rRr + (4 * w - 4 * m) * trR3 + sp.Rational(4, 3) * d**2
           + 2 * (Rr.T * Rr)[0] + ip(Gp, Gp))
    report("Lemma 2: formula for Q(S^2)", is_zero(QS2 - rhs))
    # Lemma 3: r along the second coordinate vector
    rho = sp.symbols("rho", positive=True)
    sub = {r2: rho, r3: 0, r4: 0}
    Z1s = Z1.subs(sub)
    ps = pvec.subs(sub)
    p2 = sp.expand((ps.T * ps)[0])
    zhs = zh.subs(sub)
    B2 = 2 * w + 2 * m
    j0 = (3 * zhs * varpi**2 + 2 * B2 * varpi * rho**2 - zhs * rho**2) / p2
    j1 = rho * (B2 * (varpi**2 - rho**2) - 4 * zhs * varpi) / p2
    j2 = rho**2 * (4 * zhs - 2 * varpi * B2) / p2
    Tp = 4 * ps * ps.T / p2 - I4

    def pr(N):
        return N - ip(N, Tp) / 12 * Tp

    sq = sp.sqrt(p2)
    ep = ps / sq
    epp = (-rho * e + varpi * sp.Matrix([0, 1, 0, 0])) / sq
    rs = sp.Matrix([0, rho, 0, 0])
    report("Lemma 3: j_0 = e'^T Z_1 e'", is_zero(sp.cancel((ps.T * Z1s * ps)[0] / p2 - j0)))
    report("Lemma 3: e'_perp^T Z_1 e' = j_1", is_zero(sp.cancel((epp.T * Z1s * ep)[0] - j1)))
    report("Lemma 3: e'_perp^T Z_1 e'_perp = 2 zeta_hat - j_0",
           is_zero(sp.cancel((epp.T * Z1s * epp)[0] - (2 * zhs - j0))))
    report("Lemma 3: 3 zeta_hat - j_0 = j_2", is_zero(sp.cancel(3 * zhs - j0 - j2)))
    prZ1 = pr(Z1s)
    # with denominators cleared: U = 12 p^4 pr'Z_1 = 12 p^4 Z_1 - <Z_1, Tn> Tn,
    # Tn = p^2 T_{e'}; then ||U||^2 = 144 p^4 (2 n_1^2 + 2/3 n_2^2), n_i = p^2 j_i
    Tn = 4 * ps * ps.T - p2 * I4
    U = 12 * p2**2 * Z1s - ip(Z1s, Tn) * Tn
    n1 = rho * (B2 * (varpi**2 - rho**2) - 4 * zhs * varpi)
    n2 = rho**2 * (4 * zhs - 2 * varpi * B2)
    report("Lemma 3: ||pr' Z_1||^2 = 2 j_1^2 + 2/3 j_2^2",
           is_zero(ip(U, U) - 144 * p2**2 * (2 * n1**2 + sp.Rational(2, 3) * n2**2)))
    report("Lemma 3: <Z_1, R_perp> = 0", is_zero(ip(Z1s, Rp)))
    report("Lemma 3: <pr' Z_1, pr' R_perp> = -4/3 j_0 e'^T R_perp e'",
           is_zero(sp.cancel(ip(prZ1, pr(Rp)) + sp.Rational(4, 3) * j0 * (ps.T * Rp * ps)[0] / p2)))
    report("Lemma 3: e'^T R_perp e' = r^T R_perp r / p^2",
           is_zero(sp.cancel((ps.T * Rp * ps)[0] / p2 - (rs.T * Rp * rs)[0] / p2)))
    # Fact 4
    m1, m2 = sp.symbols("mu1 mu2", real=True)
    m3 = -m1 - m2
    S2 = m1**2 + m2**2 + m3**2
    t = sp.symbols("t")
    report("Fact 4: 2(mu_2^2 + mu_3^2) - mu_1^2 = (mu_2 - mu_3)^2 (trace zero)",
           is_zero(2 * (m2**2 + m3**2) - m1**2 - (m2 - m3)**2))
    report("Fact 4: characteristic polynomial t^3 - ||N||^2 t/2 - det N",
           is_zero((t - m1) * (t - m2) * (t - m3) - (t**3 - S2 / 2 * t - m1 * m2 * m3)))
    report("Fact 4: 4(||N||^2/2)^3 - 27 det^2 = product of squared eigenvalue gaps",
           is_zero(4 * (S2 / 2)**3 - 27 * (m1 * m2 * m3)**2
                   - ((m1 - m2) * (m2 - m3) * (m1 - m3))**2))
    report("Fact 4: Tr N^3 = 3 det N", is_zero(m1**3 + m2**3 + m3**3 - 3 * m1 * m2 * m3))
    report("Fact 4: sum mu_i^4 = (sum mu_i^2)^2 / 2", is_zero(m1**4 + m2**4 + m3**4 - S2**2 / 2))
    N = Rp
    Nn2 = ip(N, N)
    BN2 = brk(N * N)
    report("Fact 4: ||[N^2]_perp||^2 = ||N||^4/2 - ||N||^4/3 (general N)",
           is_zero(ip(BN2, BN2) - (Nn2**2 / 2 - Nn2**2 / 3)))
    Brr = brk(rv * rv.T)
    report("Fact 4: ||[r r^T]_perp||^2 = |r|^4 - |r|^4/3", is_zero(ip(Brr, Brr) - (rn2**2 - rn2**2 / 3)))
    report("Fact 4: G_perp = [r r^T]_perp + [R_perp^2]_perp", mat_zero(Gp - Brr - BN2))


# --------------------------------------------------------------------- part 2
def sqrt_up(q, den=10**15):
    """rational s >= sqrt(q), q >= 0 a Fraction"""
    s = Fr(math.isqrt(q.numerator * den * den // q.denominator) + 1, den)
    while s * s < q:
        s += Fr(1, den)
    return s


def sqrt_down(q, den=10**15):
    """rational s <= sqrt(q)"""
    s = Fr(math.isqrt(q.numerator * den * den // q.denominator), den)
    while s * s > q:
        s -= Fr(1, den)
    return s


def LQ_bounds(c):
    """rational bounds lo <= L_Q(c) <= hi from the root formula"""
    c2 = c * c
    lead = 12 - 21 * c2
    mid = 48 - 30 * c2
    disc = mid * mid + 36 * c2 * lead
    lo = (mid + sqrt_down(disc)) / (2 * lead) - 4
    hi = (mid + sqrt_up(disc)) / (2 * lead) - 4
    return lo, hi


def LQ_bound_ii(c):
    """Fact 3 (ii): L_Q(c) <= 225 c^2/(48 - 138 c^2)"""
    return 225 * c * c / (48 - 138 * c * c)


def part2():
    print("Part 2: exact rational arithmetic")
    for i, (clo, chi, b, k, g, ell) in enumerate(SEGMENTS):
        ok = (b >= Fr(1, 2) and g > 1 and ell * ell >= 12 and 12 - 21 * chi**2 > 0
              and 48 - 138 * chi**2 > 0)
        report("(A1) on segment [%s, %s]" % (clo, chi), ok)
    report("(A1) at cbar = 7/20: 12 - 21 cbar^2 = 9.4275, 48 - 138 cbar^2 = 31.095",
           12 - 21 * Fr(7, 20)**2 == Fr(94275, 10000) and 48 - 138 * Fr(7, 20)**2 == Fr(31095, 1000))
    for i, (clo, chi, b, k, g, ell) in enumerate(SEGMENTS):
        v1 = 1 - 4 * g * chi**2
        v2 = 2 - g * (1 + 4 * chi**2)
        report("(A2) on segment [%s, %s]: 1 - 4 g cbar^2 > 0, 2 - g(1 + 4 cbar^2) >= 0" % (clo, chi),
               v1 > 0 and v2 >= 0, "%.9f, %.9f" % (float(v1), float(v2)))
    shown_a2 = [Fr("0.5975"), Fr("0.54196875"), Fr("0.498359375")]
    shown_a2b = [Fr("0.62875"), Fr("0.55759375"), Fr("0.506171875")]
    for (idx, cbar), s1, s2 in zip(GROUPS, shown_a2, shown_a2b):
        g = SEGMENTS[idx][4]
        report("(A2) displayed values at cbar = %s: %s and %s" % (cbar, s1, s2),
               2 - g * (1 + 4 * cbar**2) == s1 and 1 - 4 * g * cbar**2 == s2)
    # (A3)
    margins = []
    for i, (clo, chi, b, k, g, ell) in enumerate(SEGMENTS):
        sq = sqrt_up(4 + LQ_bound_ii(chi))
        margin = b * (1 - chi**2) - k * chi**3 * (1 - chi)**2 * sq / 2
        margins.append(margin)
        report("(A3) on segment [%s, %s] (L_Q by Fact 3 (ii), sqrt bounded above)" % (clo, chi),
               margin > 0, "margin >= %.6f" % float(margin))
    for (idx, cbar), shown in zip(GROUPS, [Fr("0.0600"), Fr("0.0637"), Fr("0.0185")]):
        mval = margins[idx]
        report("(A3) displayed margin at cbar = %s: %s (truncated)" % (cbar, shown),
               mval >= shown and mval - shown < Fr(1, 10**4), "%.6f" % float(mval))
    # Fact 3 numbers
    report("Fact 3: 7/20 < sqrt(4/7), i.e. 49/400 < 4/7", Fr(49, 400) < Fr(4, 7))
    lo, hi = LQ_bounds(Fr(7, 20))
    report("Fact 3: L_Q(7/20) ~ 0.72641", Fr("0.726405") <= lo and hi < Fr("0.726415"),
           "%.10f <= L_Q <= %.10f" % (float(lo), float(hi)))
    bnd = LQ_bound_ii(Fr(7, 20))
    report("Fact 3 (ii): 225 * 0.1225 / 31.095 <= 0.88640 and L_Q(7/20) <= it",
           bnd == Fr(225) * Fr("0.1225") / Fr("31.095") and bnd <= Fr("0.88640") and hi <= bnd,
           "%.8f" % float(bnd))
    # the bound on k in the last segment
    clo, chi, b, k, g, ell = SEGMENTS[4]
    base = b * (1 - chi**2) * 2 / (chi**3 * (1 - chi)**2)
    k_rat_lo = base / sqrt_up(4 + LQ_bound_ii(chi))
    k_rat_hi = base / sqrt_down(4 + LQ_bound_ii(chi))
    k_true_lo = base / sqrt_up(4 + hi)
    k_true_hi = base / sqrt_down(4 + lo)
    report("k limit with the rational bound of L_Q is about 34.9",
           round(float(k_rat_lo), 1) == 34.9 and round(float(k_rat_hi), 1) == 34.9,
           "%.4f" % float(k_rat_lo))
    report("k limit with L_Q(7/20) itself is about 35.5",
           round(float(k_true_lo), 1) == 35.5 and round(float(k_true_hi), 1) == 35.5,
           "%.4f" % float(k_true_lo))
    report("k = %s of the last segment is below both limits" % k, k < k_rat_lo and k < k_true_lo)
    # initial-box example table, segment [33/100, 7/20]
    cbar = Fr(7, 20)
    w_max_lo, w_max_hi = 1 + lo / 4, 1 + hi / 4
    lqc2 = Fr(225) / (48 - 138 * cbar**2)
    exact = {
        "w-1": (lo / 4, hi / 4),
        "x/c": (sqrt_down(w_max_lo), sqrt_up(w_max_hi)),
        "y/c": (sqrt_down(lqc2 * (1 + 4 * cbar**2 * w_max_lo) + 12 * w_max_lo),
                sqrt_up(lqc2 * (1 + 4 * cbar**2 * w_max_hi) + 12 * w_max_hi)),
        "m/c": (sqrt_down(lqc2 * (1 + 4 * cbar**2 * w_max_lo) / 12 + w_max_lo),
                sqrt_up(lqc2 * (1 + 4 * cbar**2 * w_max_hi) / 12 + w_max_hi)),
    }
    table = {"w-1": ("0.1816033823995", "0.1816033823993"), "x/c": ("1.09080", "1.08702"),
             "y/c": ("5.07275", "5.06010"), "m/c": ("1.46438", "1.46072")}
    for key, (first, second) in table.items():
        elo, ehi = exact[key]
        digits = len(second.split(".")[1])
        half = Fr(1, 2 * 10**digits)
        report("initial box, %s: 'second' column %s agrees with %.13f to the digits shown"
               % (key, second, float(elo)),
               abs(Fr(second) - elo) <= half and abs(Fr(second) - ehi) <= half)
        report("initial box, %s: 'first' column %s is at least the exact value" % (key, first),
               Fr(first) >= ehi)


# --------------------------------------------------------------------- part 3
class Arith:
    """number type for the matrix code: float or mpmath"""

    def __init__(self, use_mp):
        self.mp = use_mp
        self.sqrt = mp.sqrt if use_mp else math.sqrt
        self.num = (lambda v: mp.mpf(v)) if use_mp else float


def mm(P, Q):
    n, k, l = len(P), len(Q), len(Q[0])
    return [[sum(P[i][t] * Q[t][j] for t in range(k)) for j in range(l)] for i in range(n)]


def tr(P):
    return P[0][0] + P[1][1] + P[2][2] + P[3][3]


def fro2(P):
    return sum(v * v for row in P for v in row)


def orthonormal(G, ar):
    """Gram-Schmidt on the columns of a 4x4 matrix"""
    cols = []
    for j in range(4):
        v = [G[i][j] for i in range(4)]
        for u in cols:
            dot = sum(v[i] * u[i] for i in range(4))
            v = [v[i] - dot * u[i] for i in range(4)]
        nv = ar.sqrt(sum(t * t for t in v))
        cols.append([t / nv for t in v])
    return [[cols[j][i] for j in range(4)] for i in range(4)]


def coords(S, ar):
    """page quantities of a 5x5 half-step S with S[4][4] = 1"""
    A = [row[:4] for row in S[:4]]
    beta = [S[i][4] for i in range(4)]
    w = tr(A) / 4
    L = 4 * w - 4
    X = [[A[i][j] - (w if i == j else 0) for j in range(4)] for i in range(4)]
    bn = ar.sqrt(sum(t * t for t in beta))
    x = bn / 2
    e = [t / bn for t in beta]
    Xe = [sum(X[i][j] * e[j] for j in range(4)) for i in range(4)]
    m = sum(e[i] * Xe[i] for i in range(4)) / 3
    X2 = fro2(X)
    yt2 = X2 - 12 * m * m
    Q = X2 - 12 * x * x
    eXe = 3 * m
    rvec = [Xe[i] - eXe * e[i] for i in range(4)]
    r2 = sum(t * t for t in rvec)
    Rn2 = yt2 - 2 * r2          # ||R_perp||^2
    return dict(w=w, L=L, x=x, m=m, yt2=yt2, Q=Q, r2=r2, Rn2=Rn2 if Rn2 > 0 else 0 * Rn2)


def potential(q, c, b, k):
    return q["L"] + b * q["Q"] - k * c * c * q["x"] * q["yt2"]


def beat(S, O, c):
    """one beat: (c S^2 + (1-c) diag S^2)/nu, diag in frame O of the first share"""
    S2 = mm(S, S)
    nu = S2[4][4]
    A2 = [row[:4] for row in S2[:4]]
    OtAO = mm(mm([list(col) for col in zip(*O)], A2), O)
    D = [[OtAO[i][i] if i == j else 0 * OtAO[i][j] for j in range(4)] for i in range(4)]
    diagA = mm(mm(O, D), [list(col) for col in zip(*O)])
    eps = 1 - c
    Sn = [[0 * nu] * 5 for _ in range(5)]
    for i in range(5):
        for j in range(5):
            v = c * S2[i][j]
            if i < 4 and j < 4:
                v += eps * diagA[i][j]
            elif i == 4 and j == 4:
                v += eps * S2[4][4]
            Sn[i][j] = v / nu
    return Sn, nu


def E_minus(q, c, b, k, g, ar):
    """Lemma 4: E_- from the page formulas, and the hypotheses of Lemma 4"""
    w, m, x, L, Q = q["w"], q["m"], q["x"], q["L"], q["Q"]
    r2, Rn2, yt2 = q["r2"], q["Rn2"], q["yt2"]
    Rn = ar.sqrt(Rn2)
    rn = ar.sqrt(r2)
    s23, s6 = ar.sqrt(ar.num(2) / 3), ar.sqrt(ar.num(6))
    eps = 1 - c
    nu = 1 + 4 * x * x
    varpi = w + 1 + 3 * m
    p2 = varpi**2 + r2
    p = ar.sqrt(p2)
    zeta = 2 * w * m + 2 * m * m + x * x
    d = r2 / 2 - Rn2 / 4
    zh = zeta + d / 3
    B = 2 * w + 2 * m
    FQ = B * B - x * x
    Pm = 12 * (w - 1) * x * x * (3 * w + 1 + 6 * m)
    j0 = (3 * zh * varpi**2 + 2 * B * varpi * r2 - zh * r2) / p2
    j1 = rn * (B * (varpi**2 - r2) - 4 * zh * varpi) / p2
    j2 = r2 * (4 * zh - 2 * varpi * B) / p2
    y1sq = (2 * j1**2 + ar.num(2) / 3 * j2**2 + (2 * w - 2 * m)**2 * Rn2
            + ar.num(8) / 3 * (2 * w - 2 * m) * s23 * Rn * r2 * abs(j0) / p2)
    y2sq = ar.num(4) / 3 * Rn2 * r2 + (s23 * r2 + Rn2 / s6)**2
    yplus = ar.sqrt(y1sq if y1sq > 0 else 0 * y1sq) + ar.sqrt(y2sq)
    aG = b * (1 - c * c) * nu
    aY = k * c**3 * x * p
    den = aG - aY * eps * eps
    CQ = 1 - g * nu * b + b * c * c * FQ / nu
    Cre = aY * aG * c * c * yplus**2 / (den * nu * nu)
    Rcal = (b * c * c / nu * (-(20 * w * m + 4 * m * m + x * x) * Rn2 + (8 * w * m + 8 * m * m - 6 * x * x) * r2
                              - (12 * w + 4 * m) * s23 * Rn * r2 - (4 * w - 4 * m) * Rn**3 / s6
                              + ar.num(4) / 3 * d * d)
            + g * nu * k * c * c * x * yt2 - Cre)
    Em = L * (2 - g * nu + L / 4) + CQ * Q + b * c * c * Pm / nu + Rcal
    hyp = L >= 0 and w - m >= 0 and w + 3 * m >= 0 and den > 0
    return Em, hyp


def LQ_float(c):
    lead, mid = 12 - 21 * c * c, 48 - 30 * c * c
    return (mid + math.sqrt(mid * mid + 36 * c * c * lead)) / (2 * lead) - 4


def build_state(par, c, LQc, ar):
    """5x5 half-step satisfying (W1)-(W3) from a parameter vector of length 39.
    A = beta beta^T/c + P with P = (Tr P/4) Pi_1 + t H, H traceless symmetric
    and 0 <= t <= (Tr P/4)/||H||, so P >= 0 and A >= beta beta^T/c."""
    sig = lambda t: 1 / (1 + (mp.exp(-t) if ar.mp else math.exp(-t)))
    w = 1 + LQc / 4 * sig(par[0])
    x = c * ar.sqrt(w) * sig(par[1])                        # (W2)
    u = par[2:6]
    un = ar.sqrt(sum(t * t for t in u))
    beta = [2 * x * t / un for t in u]
    M = [par[7 + 4 * i: 11 + 4 * i] for i in range(4)]
    H = [[(M[i][j] + M[j][i]) / 2 for j in range(4)] for i in range(4)]
    h = tr(H) / 4
    H = [[H[i][j] - (h if i == j else 0) for j in range(4)] for i in range(4)]
    rest = 4 * w - 4 * x * x / c                            # Tr P >= 0 by (W2)
    t = sig(par[6]) * (rest / 4) / ar.sqrt(fro2(H))
    A = [[beta[i] * beta[j] / c + (rest / 4 if i == j else 0) + t * H[i][j] for j in range(4)]
         for i in range(4)]
    S = [A[i] + [beta[i]] for i in range(4)] + [beta + [ar.num(1)]]
    O = orthonormal([par[23 + 4 * i: 27 + 4 * i] for i in range(4)], ar)
    return S, O


def evaluate_state(par, c, consts, LQc, ar):
    """(E_- - E)/(1 + |E|), or None when (W4) or a hypothesis of Lemma 4 fails"""
    b, k, g = consts
    S, O = build_state(par, c, LQc, ar)
    q = coords(S, ar)
    nu = 1 + 4 * q["x"]**2
    if q["Q"] > LQc * nu - 2 * q["L"] - q["L"]**2 / 4:      # (W4)
        return None
    Em, hyp = E_minus(q, c, b, k, g, ar)
    if not hyp:
        return None
    Sn, nu2 = beat(S, O, c)
    qn = coords(Sn, ar)
    E = nu2 * potential(qn, c, b, k) - g * nu2 * potential(q, c, b, k)
    return (Em - E) / (1 + abs(E))


def part3():
    print("Part 3: numerical side check of Lemma 4 (NOT part of the proof)")
    rng = random.Random(20261207)
    for c, seg in [(0.1, 0), (0.2, 1), (0.3, 2), (0.33, 3), (0.35, 4)]:
        b, k, g = (float(SEGMENTS[seg][2]), float(SEGMENTS[seg][3]), float(SEGMENTS[seg][4]))
        LQc = LQ_float(c)
        far = Arith(False)
        best, best_par, n_ok = -math.inf, None, 0
        for _ in range(4000):
            par = [rng.gauss(0, 1.5) for _ in range(39)]
            v = evaluate_state(par, c, (b, k, g), LQc, far)
            if v is None:
                continue
            n_ok += 1
            if v > best:
                best, best_par = v, par
        starts = [best_par] + [None] * 5
        for st in starts:
            par = list(st) if st else [rng.gauss(0, 1.5) for _ in range(39)]
            cur = evaluate_state(par, c, (b, k, g), LQc, far)
            if cur is None:
                continue
            step = 0.5
            for it in range(2000):
                cand = [t + rng.gauss(0, step) if rng.random() < 0.3 else t for t in par]
                v = evaluate_state(cand, c, (b, k, g), LQc, far)
                if v is not None and v > cur:
                    par, cur = cand, v
                elif it % 50 == 49:
                    step = max(step * 0.6, 1e-4)
            if cur > best:
                best, best_par = cur, par
        mp.mp.dps = 40
        mar = Arith(True)
        bm, km, gm = (mp.mpf(SEGMENTS[seg][2].numerator) / SEGMENTS[seg][2].denominator,
                      mp.mpf(SEGMENTS[seg][3].numerator) / SEGMENTS[seg][3].denominator,
                      mp.mpf(SEGMENTS[seg][4].numerator) / SEGMENTS[seg][4].denominator)
        cm = mp.mpf(c)
        mid, lead = 48 - 30 * cm * cm, 12 - 21 * cm * cm
        LQm = (mid + mp.sqrt(mid * mid + 36 * cm * cm * lead)) / (2 * lead) - 4
        if best_par is None:
            report("NUMERICAL: c = %.2f: feasible states found" % c, False)
            continue
        vm = evaluate_state([mp.mpf(t) for t in best_par], cm, (bm, km, gm), LQm, mar)
        report("NUMERICAL: c = %.2f: max (E_- - E)/(1 + |E|) < 0 over %d random states and 6 hill climbs"
               % (c, n_ok), vm is not None and vm < 0,
               "float %.3e, 40-digit %s" % (best, mp.nstr(vm, 6) if vm is not None else "infeasible"))


# --------------------------------------------------------------------- part 4
def page_requirements(region, c, w, x, m, y, th, b, k, g):
    """the required quantities of Section 7 from the formulas of Sections 5, 6"""
    s23, s6 = mp.sqrt(mp.mpf(2) / 3), mp.sqrt(6)
    eps = 1 - c
    r2 = y * y * (1 - th * th) / 2
    rn = mp.sqrt(r2)
    Rn = th * y
    nu = 1 + 4 * x * x
    varpi = w + 1 + 3 * m
    p2 = varpi**2 + r2
    p = mp.sqrt(p2)
    zeta = 2 * w * m + 2 * m * m + x * x
    d = r2 / 2 - Rn**2 / 4
    zh = zeta + d / 3
    B = 2 * w + 2 * m
    FQ = B * B - x * x
    j0 = (3 * zh * varpi**2 + 2 * B * varpi * r2 - zh * r2) / p2
    j1 = rn * (B * (varpi**2 - r2) - 4 * zh * varpi) / p2
    j2 = r2 * (4 * zh - 2 * varpi * B) / p2
    y1 = mp.sqrt(2 * j1**2 + mp.mpf(2) / 3 * j2**2 + (2 * w - 2 * m)**2 * Rn**2
                 + mp.mpf(8) / 3 * (2 * w - 2 * m) * s23 * Rn * r2 * abs(j0) / p2)
    y2 = mp.sqrt(mp.mpf(4) / 3 * Rn**2 * r2 + (s23 * r2 + Rn**2 / s6)**2)
    yp = y1 + y2
    aG = b * (1 - c * c) * nu
    aY = k * c**3 * x * p
    den = aG - aY * eps**2
    CQ = 1 - g * nu * b + b * c * c * FQ / nu
    Cre = aY * aG * c * c * yp**2 / (den * nu * nu)
    R = (b * c * c / nu * (-(20 * w * m + 4 * m * m + x * x) * Rn**2 + (8 * w * m + 8 * m * m - 6 * x * x) * r2
                           - (12 * w + 4 * m) * s23 * Rn * r2 - (4 * w - 4 * m) * Rn**3 / s6
                           + mp.mpf(4) / 3 * d * d)
         + g * nu * k * c * c * x * y * y - Cre)
    BL = 1 + w - 1 / b - c * c * FQ / nu
    Q = 12 * (m * m - x * x) + y * y
    if region == 1:
        phi = k * c * c / b if Q < 0 else min(k * c * c / b, Q / (x * y * y))
        main = (R / (x * y * y) + CQ * phi) / (c * c)
    elif region == 2:
        main = CQ * (1 - 12 * (x / y)**2 + 12 * m * m / (y * y)) + R / (y * y)
    else:
        main = CQ + R / (y * y)
    return [main, CQ, BL if region == 1 else None, 2 * (w - m), den]


def part4(program):
    print("Part 4: comparison with the point mode of %s" % program)
    rng = random.Random(4242)
    mp.mp.dps = 40
    groups = [(1, 0.1, 0.25), (4, 0.30, 0.33), (5, 0.33, 0.35)]   # (segment number, c range)
    for seg, clo, chi in groups:
        _, _, bF, kF, gF, ellF = SEGMENTS[seg - 1]
        b, k, g = (mp.mpf(bF.numerator) / bF.denominator, mp.mpf(kF.numerator) / kF.denominator,
                   mp.mpf(gF.numerator) / gF.denominator)
        ell = float(ellF)
        for region in (1, 2, 3):
            pts = []
            while len(pts) < 400:
                c = rng.uniform(clo, chi)
                wm1 = rng.uniform(0, 0.18)
                th = rng.uniform(0, 1)
                if region == 1:
                    v = [c, wm1, rng.uniform(0.05, 1.08), rng.uniform(-1, 1), rng.uniform(0.05, ell), th]
                elif region == 2:
                    v = [c, wm1, rng.uniform(0.05, 5.0), rng.uniform(0, 1 / ell), rng.uniform(-1.4, 1.4), th]
                    if v[2] * v[3] > math.sqrt(1 + wm1):
                        continue
                else:
                    v = [c, wm1, rng.uniform(0.05, 1.08), rng.uniform(-1.4, 1.4), rng.uniform(0.05, ell), th]
                pts.append(v)
            inp = "\n".join(" ".join(float.hex(z) for z in v) for v in pts) + "\n"
            out = subprocess.run([program, "--point", str(seg), str(region)], input=inp,
                                 capture_output=True, text=True, timeout=120)
            lines = [ln for ln in out.stdout.split("\n") if ln.strip()]
            ok = out.returncode == 0 and len(lines) == len(pts)
            worst_width = 0.0
            n_in = n_neg = 0
            for v, ln in zip(pts, lines):
                ivs = [float.fromhex(t) for t in ln.split()]
                cM, wm1, a2, a3, a4, th = [mp.mpf(z) for z in v]
                w = 1 + wm1
                if region == 1:
                    x = cM * a2; m = a3 * x; y = a4 * x
                elif region == 2:
                    y = cM * a2; x = a3 * y; m = cM * a4
                else:
                    x = cM * a2; m = cM * a3; y = a4 * x
                vals = page_requirements(region, cM, w, x, m, y, th, b, k, g)
                inside = True
                for j, val in enumerate(vals):
                    if val is None:
                        continue
                    lo, hi = mp.mpf(ivs[2 * j]), mp.mpf(ivs[2 * j + 1])
                    if not (lo <= val <= hi):
                        inside = False
                    if j == 0 and vals[1] < 0:
                        n_neg += 1      # lower end set to -inf by design where C_Q < 0
                        continue
                    worst_width = max(worst_width, float((hi - lo) / (1 + abs(val))))
                n_in += inside
            report("point mode, segment %d, region %d: 40-digit page values inside the intervals at %d points,"
                   " relative width < 1e-12" % (seg, region, len(pts)),
                   ok and n_in == len(pts) and worst_width < 1e-12,
                   "%d inside, max width %.1e, %d points with C_Q < 0" % (n_in, worst_width, n_neg))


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
    part2()
    print("  elapsed %.1f s" % (time.time() - T0))
    part3()
    print("  elapsed %.1f s" % (time.time() - T0))
    if program:
        part4(program)
        print("  elapsed %.1f s" % (time.time() - T0))
    print("%d of %d checks pass, %.1f s" % (N_CHECKS - N_FAILED, N_CHECKS, time.time() - T0))
    return 0 if N_FAILED == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
