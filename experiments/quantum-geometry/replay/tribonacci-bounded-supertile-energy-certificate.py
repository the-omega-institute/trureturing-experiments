#!/usr/bin/env python3
"""Replay for the note "An energy in the bulk spectrum of the Tribonacci chain
with bounded supertile transfer matrices".

Default run
  exact:    the trace map of the zero-diagonal hopping chain with its formal
            initial values and the two matrix recursions (rational arithmetic),
            the invariant I, its value -4 on the energy curve, its restriction
            to the period-4 set, the characteristic polynomial of the normal
            map and the zero-energy planes (sympy); at zero energy the
            monomial transfer matrices and the bound on the alternating sums.
  interval: the computer-assisted proof at rho = 1/2: the energy curve
            crosses the block at level 32, the cone and drift conditions hold
            on the block, and all supertile transfer matrices are bounded
            (ball arithmetic of Arb through python-flint, outward rounding),
            and the same four conditions once more in exact integer interval
            arithmetic without Arb.
  float:    Newton refinement of the crossing and its orbit up to level 64.
--ids
  also the level counts below the centre energy on the chains sigma^n(A) for
  n <= 38 (multiprecision angle lifts, checked against direct Sturm counts for
  n <= 14) and the integrated density of states they give (float).

Every check prints one line starting with [ok] or [FAIL] and ending with its
evidence class.  Exit status 0 if all checks pass.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse
import math
import sys
import time
from fractions import Fraction as Fr

import mpmath as mp
import sympy as sp
from flint import arb, arb_mat, ctx, fmpz

RESULTS = []


def check(name, ok, evidence, detail=""):
    RESULTS.append(bool(ok))
    tail = (": " + detail) if detail else ""
    print("[%s] %s%s (%s)" % ("ok" if ok else "FAIL", name, tail, evidence), flush=True)


def info(text):
    print("    " + text, flush=True)


# ------------------------------------------------------------------ parameters
# Decimal digits of the crossing energy from a Newton refinement (float).  The
# proof uses only the dyadic rounding MU_C of these digits and checks
# everything it needs about MU_C; the digits are not assumed correct.
MU_DIGITS = ("-0.49940980272503951670708684852948992478404056654193175118083974"
             "202479730283459538833284977883222493776783662797852116672355494")
CENTRE_BITS = 420          # MU_C is a multiple of 2^-420
LOG2_DELTA = -259          # J = [MU_C - 2^-259, MU_C + 2^-259]
N0 = 32                    # level at which the curve enters the block
LOG2_RU = -53              # half-width of the block in the unstable coordinate
LOG2_RS = -40              # half-width in the three stable coordinates
LOG2_WA = -50              # extra room for the drift of a = y_n
LOG2_WB = -60              # extra room for the drift of b = y_{n-1}
THETA = Fr(1, 2)           # shrinking factor of the block per four levels
G_CLAIM = Fr(33029, 10) * 10 ** 6   # stated bound 3.3029e9 for the supertile norms
G_CLAIM_TEXT = "3.3029e9"
PREC = 2400                # working precision of the ball arithmetic in bits
SIG = {'A': 'AB', 'B': 'AC', 'C': 'A'}
BETA = 1.8392867552141612


# ------------------------------------------------------------- exact algebra
def m2mul(P, Q):
    return ((P[0][0] * Q[0][0] + P[0][1] * Q[1][0], P[0][0] * Q[0][1] + P[0][1] * Q[1][1]),
            (P[1][0] * Q[0][0] + P[1][1] * Q[1][0], P[1][0] * Q[0][1] + P[1][1] * Q[1][1]))


def m2inv(P):  # determinant one
    return ((P[1][1], -P[0][1]), (-P[1][0], P[0][0]))


def m2tr(P):
    return P[0][0] + P[1][1]


def m2lin(c, P, Q):  # c*P - Q
    return tuple(tuple(c * P[i][j] - Q[i][j] for j in range(2)) for i in range(2))


def exact_trace_map(mu, rho, nmax):
    """Supertile matrices from the words, the matrix recursions and the trace
    map with formal initial values, all in rational arithmetic."""
    t = {'A': rho * rho, 'B': rho, 'C': Fr(1)}
    T = {a: ((mu / t[a], -t[a]), (1 / t[a], Fr(0))) for a in 'ABC'}

    def word_matrix(w):
        R = ((Fr(1), Fr(0)), (Fr(0), Fr(1)))
        for c in w:
            R = m2mul(T[c], R)
        return R
    words = {'A': 'A', 'B': 'B', 'C': 'C'}
    X, Y, Z = [], [], []
    for _ in range(nmax + 1):
        X.append(word_matrix(words['A']))
        Y.append(word_matrix(words['B']))
        Z.append(word_matrix(words['C']))
        words = {a: ''.join(SIG[c] for c in w) for a, w in words.items()}
    ok = all(X[n] == m2mul(Y[n - 1], X[n - 1]) and Y[n] == m2mul(Z[n - 1], X[n - 1])
             and Z[n] == X[n - 1] for n in range(1, nmax + 1))
    Xm = {-1: Z[0]}
    Xm.update(enumerate(X))
    ok &= all(Xm[n + 1] == m2lin(m2tr(Xm[n]), Y[n], m2inv(Xm[n - 3])) for n in range(2, nmax))
    ok &= all(Y[n + 1] == m2lin(m2tr(Xm[n]), Xm[n - 1], m2inv(Y[n - 1])) for n in range(1, nmax))
    x = {0: mu / t['A'], -1: mu, -2: rho + 1 / rho, -3: rho + 1 / rho}
    y = {0: mu / t['B'], -1: rho * rho + 1 / (rho * rho)}
    for n in range(nmax):
        x[n + 1] = x[n] * y[n] - x[n - 3]
        y[n + 1] = x[n] * x[n - 1] - y[n - 1]
    ok &= all(x[n] == m2tr(X[n]) and y[n] == m2tr(Y[n]) for n in range(nmax + 1))
    return ok


def run_exact():
    cases = [(Fr(0), Fr(1, 2)), (Fr(-1, 2), Fr(1, 2)), (Fr(1, 3), Fr(1, 2)), (Fr(-7, 5), Fr(2, 3)),
             (Fr(13, 11), Fr(1, 5)), (Fr(-3, 17), Fr(9, 10)), (Fr(2), Fr(3, 7)), (Fr(-19, 9), Fr(1, 3))]
    ok = all(exact_trace_map(mu, rho, 11) for mu, rho in cases)
    check("E1 supertile relations, X_{n+1}=x_n Y_n-X_{n-3}^{-1} (n>=2), Y_{n+1}=x_n X_{n-1}-Y_{n-1}^{-1} "
          "(n>=1) and the trace map from level 0", ok, "exact",
          "%d energies and hopping ratios, levels <= 11" % len(cases))

    x0, x1, x2, x3, y0, y1, mu, rho, a, b, lam = sp.symbols('x0 x1 x2 x3 y0 y1 mu rho a b lam')
    P, Q, R = x0 * x2, x1 * x3, y0 * y1
    I4 = (P ** 2 + Q ** 2 + R ** 2 - 2 * (P * Q + Q * R + R * P)
          + 4 * (x0 * x1 * y1 + x0 * x3 * y0 + x1 * x2 * y0 + x2 * x3 * y1)
          - 4 * (x0 ** 2 + x1 ** 2 + x2 ** 2 + x3 ** 2 + y0 ** 2 + y1 ** 2))   # = 4 I
    Fmap = {x0: x0 * y0 - x3, x1: x0, x2: x1, x3: x2, y0: x0 * x1 - y1, y1: y0}
    inv_ok = sp.expand(I4.subs(Fmap, simultaneous=True) - I4) == 0
    curve = {x0: mu / rho ** 2, x1: mu, x2: rho + 1 / rho, x3: rho + 1 / rho, y0: mu / rho,
             y1: rho ** 2 + 1 / rho ** 2}
    val = sp.simplify(I4.subs(curve, simultaneous=True))
    onX0 = sp.expand(I4.subs({x0: 0, x1: 0, x2: 0, x3: 0}) - ((y0 ** 2 - 4) * (y1 ** 2 - 4) - 16)) == 0
    check("E2 4I is invariant under the trace map F, equals -16 on the energy curve for all mu, rho, and "
          "equals (y_n^2-4)(y_{n-1}^2-4)-16 on X0", inv_ok and val == -16 and onX0, "exact",
          "4I(v_0) = %s" % val)

    # F^4 on X0: apply F four times to (0,0,0,0,a,b)
    st = (sp.Integer(0),) * 4 + (a, b)
    for _ in range(4):
        st = (st[0] * st[4] - st[3], st[0], st[1], st[2], st[0] * st[1] - st[5], st[4])
    per_ok = tuple(sp.expand(c) for c in st) == (0, 0, 0, 0, a, b)

    def Ssym(yv):
        return sp.Matrix([[yv, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
    A0 = Ssym(b) * Ssym(-a) * Ssym(-b) * Ssym(a)
    cp = sp.expand((lam * sp.eye(4) - A0).det())
    cp_ok = sp.expand(cp - ((lam + 1) ** 4 - a ** 2 * b ** 2 * lam ** 3)) == 0
    # mu = 0: the plane family V = {x_n = x_{n-1} = y_n = 0}
    c = sp.symbols('c')
    st = (sp.Integer(0), sp.Integer(0), a, b, sp.Integer(0), c)
    for _ in range(4):
        st = (st[0] * st[4] - st[3], st[0], st[1], st[2], st[0] * st[1] - st[5], st[4])
    st = tuple(sp.expand(v) for v in st)
    V_ok = st == (0, 0, sp.expand(b * c - a), -b, 0, sp.expand(c - b * (b * c - a)))
    Mb = sp.Matrix([[-1, b], [b, 1 - b ** 2]])
    M8 = Mb.subs(b, -b) * Mb
    tr8 = sp.simplify(M8.trace().subs(b, rho + 1 / rho) - (rho ** 4 + rho ** -4)) == 0
    check("E3 F^4 is the identity on X0 and the normal map at (y_n, y_{n-1}) = (a, b) has characteristic "
          "polynomial (lam+1)^4 - a^2 b^2 lam^3; at mu = 0 the orbit stays on V, where F^8 is linear in "
          "(x_{n-2}, y_{n-1}) with eigenvalues rho^{+-4}", per_ok and cp_ok and V_ok and tr8
          and M8.det() == 1, "exact")


def run_zero_energy():
    """mu = 0: monomial transfer matrices, the alternating sums q and their
    period map (exact)."""
    E = {'A': 2, 'B': 1, 'C': 0}

    def q_direct(w):
        return sum(((-1) ** (i + 1)) * E[c] for i, c in enumerate(w))
    ok = True
    for rho in (Fr(1, 2), Fr(2, 3)):
        tt = {'A': rho * rho, 'B': rho, 'C': Fr(1)}
        T = {k: ((Fr(0), -tt[k]), (1 / tt[k], Fr(0))) for k in 'ABC'}
        w = {'A': 'A', 'B': 'B', 'C': 'C'}
        for n in range(14):
            for k in 'ABC':
                M = ((Fr(1), Fr(0)), (Fr(0), Fr(1)))
                for c in w[k]:
                    M = m2mul(T[c], M)
                q = q_direct(w[k])
                ents = sorted(abs(M[i][j]) for i in range(2) for j in range(2))
                ok &= ents[0] == 0 and ents[1] == 0 and ents[2] == rho ** abs(q) and ents[3] == rho ** (-abs(q))
            w = {k: ''.join(SIG[ch] for ch in v) for k, v in w.items()}
    # recursion (a,b,c) -> (a + s b, a + s c, a), s = (-1)^{|sigma^n(A)|}, against direct sums
    q = (-2, -1, 0)
    L = (1, 1, 1)
    w = {'A': 'A', 'B': 'B', 'C': 'C'}
    qs = []
    for n in range(401):
        if n <= 16:
            ok &= (q_direct(w['A']), q_direct(w['B']), q_direct(w['C'])) == q
            w = {k: ''.join(SIG[ch] for ch in v) for k, v in w.items()}
        qs.append(q)
        s = -1 if L[0] % 2 else 1
        q = (q[0] + s * q[1], q[0] + s * q[2], q[0])
        L = (L[0] + L[1], L[0] + L[2], L[0])
    worst = max(Fr(abs(qs[n][j])) - Fr(n, 2) for n in range(401) for j in range(3))
    # closed forms per residue: q_{4m+r} = P_r^m q_r, P_r = step(s_{r+3}) ... step(s_r)
    m, k = sp.symbols('m k', integer=True, nonnegative=True)
    sgn = [-1, 1, 1, -1]

    def step(sv):
        return sp.Matrix([[1, sv, 0], [1, 0, sv], [1, 0, 0]])
    bound_ok = True
    for r in range(4):
        Pr = step(sgn[(r + 3) % 4]) * step(sgn[(r + 2) % 4]) * step(sgn[(r + 1) % 4]) * step(sgn[r])
        I3 = sp.eye(3)
        jordan = ((Pr - I3) * (Pr + I3) ** 2 == sp.zeros(3)) and ((Pr - I3) * (Pr + I3) != sp.zeros(3))
        bound_ok &= jordan
        Pm = (Pr ** m).applyfunc(sp.simplify)
        for par in (0, 1):
            vec = (Pm.subs(m, 2 * k + par) * sp.Matrix(qs[r])).applyfunc(sp.expand)
            for j in range(3):
                e = sp.expand(sp.powsimp(vec[j].subs((-1) ** (2 * k + par), (-1) ** par)))
                e = sp.expand(e.subs((-1) ** (2 * k), 1))
                poly = sp.Poly(e, k)
                if poly.degree() > 1:
                    bound_ok = False
                    continue
                alpha = poly.coeff_monomial(1)
                beta = poly.coeff_monomial(k)
                bound_ok &= abs(alpha) <= 2 * par + sp.Rational(r + 9, 2) and abs(beta) <= 4
                bound_ok &= all(e.subs(k, kk) == qs[4 * (2 * kk + par) + r][j] for kk in range(6))
    check("E4 mu = 0: every transfer matrix is monomial with norm rho^{-|q|}; the alternating sums of the "
          "supertiles satisfy a period-4 linear recursion whose period maps have a Jordan block at -1, and "
          "|q(sigma^n(a))| <= n/2 + 9/2 for all n", ok and bound_ok and worst == Fr(9, 2), "exact",
          "max_{n<=400} (|q| - n/2) = %s" % worst)


# ------------------------------------------------------------ ball arithmetic
def dyad(fr, bits):
    m = round(fr * 2 ** bits)
    v = arb(fmpz(m)) * arb(2) ** (-bits)
    assert v.is_exact()
    return Fr(m, 2 ** bits), v


def pow2(e):
    v = arb(2) ** e
    assert v.is_exact()
    return v


def ball_orbit(mu, nmax, deriv=False):
    """Trace map at rho = 1/2 from the formal initial values; with deriv also
    the mu-derivatives.  mu may be a ball."""
    s = arb(5) / 2
    x = {-3: s, -2: s, -1: mu, 0: 4 * mu}
    y = {-1: arb(17) / 4, 0: 2 * mu}
    dx = {-3: arb(0), -2: arb(0), -1: arb(1), 0: arb(4)}
    dy = {-1: arb(0), 0: arb(2)}
    for n in range(nmax):
        x[n + 1] = x[n] * y[n] - x[n - 3]
        y[n + 1] = x[n] * x[n - 1] - y[n - 1]
        if deriv:
            dx[n + 1] = dx[n] * y[n] + x[n] * dy[n] - dx[n - 3]
            dy[n + 1] = dx[n] * x[n - 1] + x[n] * dx[n - 1] - dy[n - 1]
    return x, y, dx, dy


def Sball(yv):
    z, o = arb(0), arb(1)
    return arb_mat([[yv, z, z, -o], [o, z, z, z], [z, o, z, z], [z, z, o, z]])


def col(vals):
    return arb_mat([[v] for v in vals])


def adapted_basis(a_ref):
    """Real eigenbasis (u, s1, Re c, Im c) of S(2)S(-a)S(-2)S(a), each column
    scaled to max-norm 1 and rounded to a multiple of 2^-240 (exact)."""
    mp.mp.dps = 120
    a = mp.mpf(a_ref.numerator) / a_ref.denominator

    def S(yv):
        return mp.matrix([[yv, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
    A0 = S(mp.mpf(2)) * S(-a) * S(mp.mpf(-2)) * S(a)
    ev, V = mp.eig(A0)
    order = sorted(range(4), key=lambda i: -abs(ev[i]))
    iu = order[0]
    ir = [i for i in order[1:] if abs(mp.im(ev[i])) < mp.mpf(10) ** -60][0]
    ic = [i for i in order[1:] if mp.im(ev[i]) > mp.mpf(10) ** -60][0]

    def normed(i):
        v = [V[k, i] for k in range(4)]
        m = max(v, key=abs)
        return [c / m for c in v]
    cu, cr, cc = normed(iu), normed(ir), normed(ic)
    cols = [[mp.re(c) for c in cu], [mp.re(c) for c in cr], [mp.re(c) for c in cc], [mp.im(c) for c in cc]]
    Wf = [[None] * 4 for _ in range(4)]
    Wb = [[None] * 4 for _ in range(4)]
    for j in range(4):
        m = max(abs(c) for c in cols[j])
        for i in range(4):
            q = Fr(int(mp.nint(cols[j][i] / m * mp.mpf(2) ** 240)), 2 ** 240)
            Wf[i][j], Wb[i][j] = dyad(q, 240)
    return arb_mat(Wb), Wf, [ev[i] for i in (iu, ir, ic)]


def frob_upper(M):
    """Upper bound (exact ball) for the Frobenius norm of every matrix in M."""
    return sum(M[i, j].abs_upper() ** 2 for i in range(M.nrows()) for j in range(M.ncols())).sqrt().upper()


def run_interval():
    t0 = time.time()
    ctx.prec = PREC
    r_u, r_s = pow2(LOG2_RU), pow2(LOG2_RS)
    w_a, w_b = pow2(LOG2_WA), pow2(LOG2_WB)
    theta = arb(THETA.numerator) / THETA.denominator
    mu_c_fr, mu_c = dyad(Fr(MU_DIGITS), CENTRE_BITS)
    delta = pow2(LOG2_DELTA)
    mu_lo, mu_hi = mu_c - delta, mu_c + delta
    assert mu_lo.is_exact() and mu_hi.is_exact()

    # reference point of the 4-cycle and adapted basis
    xc, yc, _, _ = ball_orbit(mu_c, N0)
    a_mid = Fr(yc[N0].mid().str(150, radius=False))
    a_ref = Fr(round(a_mid * 2 ** 200), 2 ** 200)
    W, Wf, ev = adapted_basis(a_ref)
    Winv = W.inv()
    info("reference a = %s, eigenvalues of the normal map %s, %s, %s (complex pair)"
         % (mp.nstr(mp.mpf(a_ref.numerator) / a_ref.denominator, 20),
            mp.nstr(ev[0], 6), mp.nstr(ev[1], 6), mp.nstr(ev[2], 6)))

    def zc(x, n):
        return Winv * col([x[n], x[n - 1], x[n - 2], x[n - 3]])

    # C1: entry of the energy curve
    xl, _, _, _ = ball_orbit(mu_lo, N0)
    xh, _, _, _ = ball_orbit(mu_hi, N0)
    u_lo, u_hi = zc(xl, N0)[0, 0], zc(xh, N0)[0, 0]
    sign = 1 if (u_hi > r_u) else -1
    cross = (u_hi > r_u and u_lo < -r_u) or (u_hi < -r_u and u_lo > r_u)
    J = arb(mu_c, delta)
    xJ, yJ, dxJ, dyJ = ball_orbit(J, N0, deriv=True)
    dz = Winv * col([dxJ[N0], dxJ[N0 - 1], dxJ[N0 - 2], dxJ[N0 - 3]])
    zmid = zc(xc, N0)
    D = arb(0, delta)
    s_enc = [zmid[i, 0] + dz[i, 0] * D for i in (1, 2, 3)]
    s_ok = all(sv.abs_upper() < r_s for sv in s_enc)
    a0 = yc[N0] + dyJ[N0] * D
    b0 = yc[N0 - 1] + dyJ[N0 - 1] * D
    check("C1 the curve mu -> F^32(v_0(mu)) on J crosses the block: u changes sign beyond +-r_u at the "
          "ends of J and |s_i| < r_s on all of J", cross and s_ok, "interval",
          "u(mu-) = %s, u(mu+) = %s, max |s_i| <= %s, r_u = 2^%d, r_s = 2^%d"
          % (u_lo.str(4, radius=False), u_hi.str(4, radius=False),
             max(sv.abs_upper() for sv in s_enc).str(4, radius=False), LOG2_RU, LOG2_RS))
    info("J = [mu_c - 2^%d, mu_c + 2^%d], mu_c = %s..." % (LOG2_DELTA, LOG2_DELTA, mu_c.str(40, radius=False)))
    info("H_0: a = %s, b = %s" % (a0.str(25), b0.str(25)))

    # C2: block conditions on N_big = {|u| <= r_u, |s_i| <= r_s, eta in H_inf}
    a_inf = arb(a0.mid(), a0.rad() + w_a)
    b_inf = arb(b0.mid(), b0.rad() + w_b)
    zbox = col([arb(0, r_u), arb(0, r_s), arb(0, r_s), arb(0, r_s)])
    XI = W * zbox
    xn, xn1, xn2, xn3 = XI[0, 0], XI[1, 0], XI[2, 0], XI[3, 0]
    x_p1 = a_inf * xn - xn3
    y_p1 = xn * xn1 - b_inf
    x_p2 = y_p1 * x_p1 - xn2
    y_p2 = x_p1 * xn - a_inf
    y_p3 = x_p2 * x_p1 - y_p1
    M1 = Sball(a_inf) * W
    M2 = Sball(y_p1) * M1
    M3 = Sball(y_p2) * M2
    M4 = Sball(y_p3) * M3
    B = Winv * M4
    rr = [r_u, r_s, r_s, r_s]

    def lin_bound(M, i):  # sup of |row_i(M) . z| over the box
        return sum(M[i, j].abs_upper() * rr[j] for j in range(4))
    L0, Lm1 = lin_bound(W, 0), lin_bound(W, 1)
    L1, L2, L3 = lin_bound(M1, 0), lin_bound(M2, 0), lin_bound(M3, 0)
    ratio_su = r_u / r_s
    ratio_us = r_s / r_u
    u_face = B[0, 0] - ratio_us * sum(B[0, j].abs_upper() for j in (1, 2, 3))
    b1 = (B[0, 0] > 0) and (u_face > theta)
    rows = [ratio_su * B[i, 0].abs_upper() + sum(B[i, j].abs_upper() for j in (1, 2, 3)) for i in (1, 2, 3)]
    b2 = all(rw < theta for rw in rows)
    check("C2 cone conditions on the block: B_uu - (r_s/r_u) sum|B_us| > theta and "
          "(r_u/r_s)|B_su| + sum|B_ss| < theta for theta = %s" % THETA, b1 and b2, "interval",
          "B_uu >= %s, unstable face factor >= %s, stable row sums <= %s"
          % (B[0, 0].lower().str(6, radius=False), u_face.lower().str(6, radius=False),
             max(rw.upper() for rw in rows).str(4, radius=False)))
    Da = L1 * L0 + L3 * L2
    Db = L0 * Lm1 + L2 * L1
    one_m = 1 - theta * theta
    drift_ok = (Da / one_m < w_a) and (Db / one_m < w_b)
    check("C3 drift of (y_n, y_{n-1}) per four levels at most theta^{2k}(D_a, D_b) on N_k, and "
          "H_0 + D/(1-theta^2) lies in the a- and b-ranges of the block", drift_ok, "interval",
          "D_a <= %s, D_b <= %s, room 2^%d and 2^%d"
          % (Da.upper().str(4, radius=False), Db.upper().str(4, radius=False), LOG2_WA, LOG2_WB))

    # C4: bound on all supertile transfer matrices at every energy of J.  Products
    # of ball matrices over J lose all accuracy after about 25 levels, so the
    # matrices are enclosed through the linear recursions with trace
    # coefficients, X_{n+1} = x_n Y_n - x_{n-3} I + X_{n-3} and
    # Y_{n+1} = x_n X_{n-1} - y_{n-1} I + Y_{n-1} (n >= 2).
    xsum = (L0 + L1 + L2 + L3) / (1 - theta)
    quarter, half, one = arb(1) / 4, arb(1) / 2, arb(1)

    def T2(t):
        return arb_mat([[J / t, -t], [1 / t, arb(0)]])
    I2 = arb_mat([[1, 0], [0, 1]])
    XJ = {-1: T2(one), 0: T2(quarter)}
    YJ = {0: T2(half)}
    XJ[1], YJ[1] = YJ[0] * XJ[0], XJ[-1] * XJ[0]
    XJ[2], YJ[2] = YJ[1] * XJ[1], XJ[0] * XJ[1]
    for n in range(2, N0):
        XJ[n + 1] = xJ[n] * YJ[n] - xJ[n - 3] * I2 + XJ[n - 3]
        YJ[n + 1] = xJ[n] * XJ[n - 1] - yJ[n - 1] * I2 + YJ[n - 1]
    fro = [frob_upper(XJ[n]) for n in range(-1, N0 + 1)] + [frob_upper(YJ[n]) for n in range(0, N0 + 1)]
    finite = all(v.is_finite() for v in fro) and xsum.is_finite()
    m_n0 = fro[0]
    for v in fro:
        if v > m_n0:
            m_n0 = v
    tr_ok = all((XJ[n][0, 0] + XJ[n][1, 1]).overlaps(xJ[n]) for n in range(0, N0 + 1))
    G = (m_n0 * xsum.exp()).upper()
    G_ok = finite and tr_ok and G < arb(G_CLAIM.numerator) / G_CLAIM.denominator
    log2G = float(G.upper().log() / arb(2).log())
    # constants of Theorem T with Corollary H, rounded up: beta > beta_lo since
    # beta_lo^3 - beta_lo^2 - beta_lo - 1 < 0 and the cubic increases for x > 1
    beta_lo = Fr(1839286755, 10 ** 9)
    assert beta_lo ** 3 - beta_lo ** 2 - beta_lo - 1 < 0
    lg2 = arb(2).log()
    l2G = (arb(G_CLAIM.numerator) / G_CLAIM.denominator).log() / lg2
    l2b = (arb(beta_lo.numerator) / beta_lo.denominator).log() / lg2
    c1 = math.ceil(float((24 * (1 + 6 * l2G / l2b)).upper()))
    c0 = math.ceil(float((24 * ((arb(1664)).log() / lg2 + 18 * l2G + 1) + lg2).upper()))
    check("C4 every supertile transfer matrix at mu* has Frobenius norm at most G <= %s" % G_CLAIM_TEXT, G_ok,
          "interval",
          "max over levels <= 32 is %s, sum_{n>=32}|x_n| <= %s, G <= %s = 2^%.2f"
          % (m_n0.str(5, radius=False), xsum.upper().str(4, radius=False), G.upper().str(5, radius=False),
             log2G))
    info("Theorem T with Corollary H and G <= %s: S(I) <= %d log2(l) + %d for every interval of l >= 2 "
         "sites (constants rounded up)" % (G_CLAIM_TEXT, c1, c0))
    info("interval part: %.1f s" % (time.time() - t0))
    return mu_c_fr, Wf


# ------------------------------------------- second interval implementation
IP = 2600                  # intervals [lo, hi] * 2^-IP with integer endpoints


class IV:
    """Closed interval with endpoints in 2^-IP Z; every operation rounds
    outward, so the result contains every value the inputs allow."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def of(q, q2=None):
        q = Fr(q)
        q2 = q if q2 is None else Fr(q2)
        return IV((q.numerator << IP) // q.denominator, -((-q2.numerator << IP) // q2.denominator))

    def __add__(s, o):
        o = o if isinstance(o, IV) else IV.of(o)
        return IV(s.lo + o.lo, s.hi + o.hi)

    def __sub__(s, o):
        o = o if isinstance(o, IV) else IV.of(o)
        return IV(s.lo - o.hi, s.hi - o.lo)

    def __mul__(s, o):
        o = o if isinstance(o, IV) else IV.of(o)
        ps = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return IV(min(ps) >> IP, -((-max(ps)) >> IP))

    def up(s):  # upper bound of the absolute value, as an exact fraction
        return Fr(max(abs(s.lo), abs(s.hi)), 1 << IP)

    def low(s):
        return Fr(s.lo, 1 << IP)

    def high(s):
        return Fr(s.hi, 1 << IP)


def iv_orbit(mu, nmax, deriv=False):
    s = IV.of(Fr(5, 2))
    x = {-3: s, -2: s, -1: mu, 0: mu * 4}
    y = {-1: IV.of(Fr(17, 4)), 0: mu * 2}
    z0 = IV.of(0)
    dx = {-3: z0, -2: z0, -1: IV.of(1), 0: IV.of(4)}
    dy = {-1: z0, 0: IV.of(2)}
    for n in range(nmax):
        x[n + 1] = x[n] * y[n] - x[n - 3]
        y[n + 1] = x[n] * x[n - 1] - y[n - 1]
        if deriv:
            dx[n + 1] = dx[n] * y[n] + x[n] * dy[n] - dx[n - 3]
            dy[n + 1] = dx[n] * x[n - 1] + x[n] * dx[n - 1] - dy[n - 1]
    return x, y, dx, dy


def iv_matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(1, len(B))), A[i][0] * B[0][j])
             for j in range(len(B[0]))] for i in range(len(A))]


def fr_inverse(M):
    n = len(M)
    A = [list(M[i]) + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        A[c] = [v / piv for v in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return [row[n:] for row in A]


def run_integer_intervals(mu_c_fr, Wf):
    """C1 to C4 once more, with the same block and basis, in exact integer
    interval arithmetic instead of Arb."""
    t0 = time.time()
    delta = Fr(1, 2 ** (-LOG2_DELTA))
    r_u, r_s = Fr(1, 2 ** (-LOG2_RU)), Fr(1, 2 ** (-LOG2_RS))
    w_a, w_b = Fr(1, 2 ** (-LOG2_WA)), Fr(1, 2 ** (-LOG2_WB))
    theta = THETA
    Winv_fr = fr_inverse(Wf)
    ok_inv = all(sum(Wf[i][k] * Winv_fr[k][j] for k in range(4)) == int(i == j) for i in range(4) for j in range(4))
    W = [[IV.of(v) for v in row] for row in Wf]
    Winv = [[IV.of(v) for v in row] for row in Winv_fr]

    def zc(x, n):
        return iv_matmul(Winv, [[x[n]], [x[n - 1]], [x[n - 2]], [x[n - 3]]])

    # C1
    xl, _, _, _ = iv_orbit(IV.of(mu_c_fr - delta), N0)
    xh, _, _, _ = iv_orbit(IV.of(mu_c_fr + delta), N0)
    u_lo, u_hi = zc(xl, N0)[0][0], zc(xh, N0)[0][0]
    cross = u_lo.high() < -r_u and u_hi.low() > r_u
    xc, yc, _, _ = iv_orbit(IV.of(mu_c_fr), N0)
    xJ, yJ, dxJ, dyJ = iv_orbit(IV.of(mu_c_fr - delta, mu_c_fr + delta), N0, deriv=True)
    zmid = zc(xc, N0)
    dz = iv_matmul(Winv, [[dxJ[N0]], [dxJ[N0 - 1]], [dxJ[N0 - 2]], [dxJ[N0 - 3]]])
    D = IV.of(-delta, delta)
    s_up = max((zmid[i][0] + dz[i][0] * D).up() for i in (1, 2, 3))
    a0 = yc[N0] + dyJ[N0] * D
    b0 = yc[N0 - 1] + dyJ[N0 - 1] * D
    c1 = cross and s_up < r_s
    # C2 and C3
    a_inf = IV.of(a0.low() - w_a, a0.high() + w_a)
    b_inf = IV.of(b0.low() - w_b, b0.high() + w_b)
    zbox = [[IV.of(-r_u, r_u)], [IV.of(-r_s, r_s)], [IV.of(-r_s, r_s)], [IV.of(-r_s, r_s)]]
    XI = iv_matmul(W, zbox)
    xn, xn1, xn2, xn3 = XI[0][0], XI[1][0], XI[2][0], XI[3][0]
    x_p1 = a_inf * xn - xn3
    y_p1 = xn * xn1 - b_inf
    x_p2 = y_p1 * x_p1 - xn2
    y_p2 = x_p1 * xn - a_inf
    y_p3 = x_p2 * x_p1 - y_p1
    o, z = IV.of(1), IV.of(0)

    def S(yv):
        return [[yv, z, z, IV.of(-1)], [o, z, z, z], [z, o, z, z], [z, z, o, z]]
    M1 = iv_matmul(S(a_inf), W)
    M2 = iv_matmul(S(y_p1), M1)
    M3 = iv_matmul(S(y_p2), M2)
    M4 = iv_matmul(S(y_p3), M3)
    B = iv_matmul(Winv, M4)
    rr = [r_u, r_s, r_s, r_s]

    def lin_bound(M, i):
        return sum(M[i][j].up() * rr[j] for j in range(4))
    L0, Lm1 = lin_bound(W, 0), lin_bound(W, 1)
    L1, L2, L3 = lin_bound(M1, 0), lin_bound(M2, 0), lin_bound(M3, 0)
    u_face = B[0][0].low() - (r_s / r_u) * sum(B[0][j].up() for j in (1, 2, 3))
    rows = [(r_u / r_s) * B[i][0].up() + sum(B[i][j].up() for j in (1, 2, 3)) for i in (1, 2, 3)]
    c2 = B[0][0].low() > 0 and u_face > theta and all(rw < theta for rw in rows)
    Da = L1 * L0 + L3 * L2
    Db = L0 * Lm1 + L2 * L1
    c3 = Da / (1 - theta ** 2) < w_a and Db / (1 - theta ** 2) < w_b
    # C4, with exp(x) <= 1/(1 - x) for 0 <= x < 1
    xsum = (L0 + L1 + L2 + L3) / (1 - theta)
    Jiv = IV.of(mu_c_fr - delta, mu_c_fr + delta)

    def T2(tinv, t):
        return [[Jiv * tinv, IV.of(-t)], [IV.of(tinv), z]]

    def lin(c, P, d, Q):  # c P - d I + Q
        return [[c * P[i][j] - (d if i == j else z) + Q[i][j] for j in range(2)] for i in range(2)]
    XJ = {-1: T2(1, 1), 0: T2(4, Fr(1, 4))}
    YJ = {0: T2(2, Fr(1, 2))}
    XJ[1], YJ[1] = iv_matmul(YJ[0], XJ[0]), iv_matmul(XJ[-1], XJ[0])
    XJ[2], YJ[2] = iv_matmul(YJ[1], XJ[1]), iv_matmul(XJ[0], XJ[1])
    for n in range(2, N0):
        XJ[n + 1] = lin(xJ[n], YJ[n], xJ[n - 3], XJ[n - 3])
        YJ[n + 1] = lin(xJ[n], XJ[n - 1], yJ[n - 1], YJ[n - 1])

    def frob2(M):
        return sum(M[i][j].up() ** 2 for i in range(2) for j in range(2))
    m2 = max([frob2(XJ[n]) for n in range(-1, N0 + 1)] + [frob2(YJ[n]) for n in range(0, N0 + 1)])
    c4 = xsum < 1 and m2 / (1 - xsum) ** 2 < G_CLAIM ** 2
    check("C5 C1 to C4 recomputed for the same block and basis with outward-rounded dyadic intervals in exact "
          "integer arithmetic, without Arb, and G <= %s" % G_CLAIM_TEXT, ok_inv and c1 and c2 and c3 and c4,
          "interval",
          "u(mu-) <= %.4g, u(mu+) >= %.4g, max |s_i| <= %.4g, B_uu >= %.6g, stable row sums <= %.4g, "
          "D_a <= %.4g, D_b <= %.4g, sum |x_n| <= %.4g, max norm over levels <= 32 is %.5g"
          % (float(u_lo.high()), float(u_hi.low()), float(s_up), float(B[0][0].low()), float(max(rows)),
             float(Da), float(Db), float(xsum), math.sqrt(float(int(m2)))))
    info("second interval implementation: %.1f s" % (time.time() - t0))


# --------------------------------------------------------------------- floats
def run_float(mu_c_fr):
    """Newton refinement of the crossing inside J and the orbit of the refined
    energy up to level 60 (float)."""
    mp.mp.dps = 800
    mu_c = mp.mpf(mu_c_fr.numerator) / mu_c_fr.denominator
    s = mp.mpf(5) / 2

    def orbit(mu, nmax):
        x = {0: (4 * mu, mp.mpf(4)), -1: (mu, mp.mpf(1)), -2: (s, mp.mpf(0)), -3: (s, mp.mpf(0))}
        y = {0: (2 * mu, mp.mpf(2)), -1: (mp.mpf(17) / 4, mp.mpf(0))}
        for n in range(nmax):
            (xn, dxn), (yn, dyn) = x[n], y[n]
            x[n + 1] = (xn * yn - x[n - 3][0], dxn * yn + xn * dyn - x[n - 3][1])
            y[n + 1] = (xn * x[n - 1][0] - y[n - 1][0], dxn * x[n - 1][0] + xn * x[n - 1][1] - y[n - 1][1])
        return x, y
    x, y = orbit(mu_c, N0)

    def S(yv):
        return mp.matrix([[yv, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]])
    a = y[N0][0]
    A0 = S(mp.mpf(2)) * S(-a) * S(mp.mpf(-2)) * S(a)
    ev, VL = mp.eig(A0.T)
    iu = max(range(4), key=lambda i: abs(ev[i]))
    lu = [mp.re(VL[k, iu] / max([VL[j, iu] for j in range(4)], key=abs)) for k in range(4)]
    mu = mu_c
    for n in (40, 48, 56, 64):
        for _ in range(2):
            x, y = orbit(mu, n)
            u = sum(lu[k] * x[n - k][0] for k in range(4))
            du = sum(lu[k] * x[n - k][1] for k in range(4))
            mu = mu - u / du
    x, y = orbit(mu, 64)
    T = {t: mp.matrix([[mu / t, -t], [1 / t, 0]]) for t in (mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(1))}
    X = {-1: T[mp.mpf(1)], 0: T[mp.mpf(1) / 4]}
    Y = {0: T[mp.mpf(1) / 2]}
    for n in range(60):
        X[n + 1] = Y[n] * X[n]
        Y[n + 1] = X[n - 1] * X[n]
    lognorm = max(mp.log10(mp.mnorm(X[n], 'f')) for n in range(61))
    lognormY = max(mp.log10(mp.mnorm(Y[n], 'f')) for n in range(61))
    yodd = max(abs(abs(y[n][0]) - 2) for n in range(33, 64, 2))
    xs = [abs(x[n][0]) for n in (32, 40, 48, 56, 64)]
    shift = abs(mu - mu_c)
    ok = (shift < mp.mpf(2) ** LOG2_DELTA and xs[-1] < mp.mpf(10) ** -40 and yodd < mp.mpf(10) ** -30
          and lognorm < 8 and lognormY < 10)
    check("F1 Newton refinement of the crossing at levels 40 to 64 stays inside J; its orbit has x_n -> 0, "
          "|y_odd| -> 2 and bounded supertile norms up to level 60", ok, "float",
          "|mu' - mu_c| = %s; |x_n| at n = 32, 40, 48, 56, 64: %s; max ||y_n|-2| for odd 33<=n<=63: %s; "
          "max log10 ||X_n||_F = %s, max log10 ||Y_n||_F = %s"
          % (mp.nstr(shift, 3), ", ".join(mp.nstr(v, 3) for v in xs), mp.nstr(yodd, 3),
             mp.nstr(lognorm, 4), mp.nstr(lognormY, 4)))
    info("y_n at n = 60, 61: %s, %s" % (mp.nstr(y[60][0], 25), mp.nstr(y[61][0], 25)))


# ---------------------------------------------------------- level counts (IDS)
def tmat(mu, t):
    return mp.matrix([[mu / t, -t], [1 / t, 0]])


def ang(v0, v1):
    a = mp.atan2(v1, v0)
    if a < 0:
        a += mp.pi
    if a >= mp.pi:
        a -= mp.pi
    return a


def lift_eval(L, theta):
    # L(theta) for a lift L = (M, k, phi) of the projective action of M, L(0) = k pi + phi
    M, k, phi = L
    p = mp.floor(theta / mp.pi)
    psi = theta - p * mp.pi
    c, s = mp.cos(psi), mp.sin(psi)
    if psi == 0:
        d = mp.mpf(0)
    else:
        e0, e1 = M[0, 0], M[1, 0]
        w0, w1 = M[0, 0] * c + M[0, 1] * s, M[1, 0] * c + M[1, 1] * s
        d = mp.atan2(s, e0 * w0 + e1 * w1)   # det M = 1 gives the sine exactly
    tot_k = k + int(p)
    val = phi + d
    if val >= mp.pi:
        val -= mp.pi
        tot_k += 1
    return tot_k, val


def compose(Lv, Lu):
    Mu, ku, phiu = Lu
    kk, val = lift_eval(Lv, ku * mp.pi + phiu)
    return (Lv[0] * Mu, kk, val)


def count_below_lifts(mu, nmax):
    t = {'A': mp.mpf(1) / 4, 'B': mp.mpf(1) / 2, 'C': mp.mpf(1)}
    L = {a: (tmat(mu, t[a]), 0, ang(mu / t[a], 1 / t[a])) for a in 'ABC'}
    th0 = ang(mu, mp.mpf(1))
    out = []
    n_sites = 2
    lens = (1, 1, 1)
    for n in range(nmax + 1):
        k, v = lift_eval(L['A'], th0)
        above = int(mp.floor(k + v / mp.pi + mp.mpf(1) / 2))
        out.append(lens[0] + 1 - above)
        L = {'A': compose(L['B'], L['A']), 'B': compose(L['C'], L['A']), 'C': L['A']}
        lens = (lens[0] + lens[1], lens[0] + lens[2], lens[0])
    return out


def sturm_below(mu, w):
    t = {'A': mp.mpf(1) / 4, 'B': mp.mpf(1) / 2, 'C': mp.mpf(1)}
    d = -mu
    neg = 1 if d < 0 else 0
    for j in range(1, len(w) + 1):
        tt = t[w[j - 1]]
        d = -mu - tt * tt / d
        if d < 0:
            neg += 1
    return neg


def run_ids(mu_c_fr):
    t0 = time.time()
    counts = []
    for dps in (250, 320):
        mp.mp.dps = dps
        mu = mp.mpf(mu_c_fr.numerator) / mu_c_fr.denominator
        counts.append(count_below_lifts(mu, 38))
    b = counts[0]
    stable = counts[0] == counts[1]
    w = 'A'
    agree = True
    for n in range(15):
        agree &= sturm_below(mu, w) == b[n]
        w = ''.join(SIG[c] for c in w)
    T = [1, 2, 4]
    while len(T) < 39:
        T.append(T[-1] + T[-2] + T[-3])
    rec = all(b[n + 1] == b[n] + b[n - 1] + b[n - 2] - 1 for n in range(32, 38))
    beta = mp.findroot(lambda z: z ** 3 - z ** 2 - z - 1, 1.8)
    wt = [1, beta - 1, 1 / beta]

    def comp(h, n):
        return wt[0] * h(n) + wt[1] * h(n - 1) + wt[2] * h(n - 2)
    nu = comp(lambda m: b[m] - mp.mpf(1) / 2, 38) / comp(lambda m: T[m], 38)
    rel = mp.pslq([nu, 1, beta, beta ** 2], maxcoeff=10 ** 3, maxsteps=10 ** 5)
    # where the count ratio on sigma^38(A) passes 1/3 below mu_c
    mp.mp.dps = 250
    mu = mp.mpf(mu_c_fr.numerator) / mu_c_fr.denominator
    r_near = mp.mpf(count_below_lifts(mu - mp.mpf("1.3e-21"), 38)[38]) / (T[38] + 1)
    r_far = mp.mpf(count_below_lifts(mu - mp.mpf("2e-21"), 38)[38]) / (T[38] + 1)
    third = mp.mpf(1) / 3
    passes = r_near > third > r_far
    check("F2 level counts below mu_c on sigma^n(A): the same at 250 and 320 digits, lifts agree with "
          "Sturm counts for n <= 14, b_{n+1} = b_n + b_{n-1} + b_{n-2} - 1 for 33 <= n <= 38, and the "
          "count ratio on sigma^38(A) passes 1/3 between mu_c - 2e-21 and mu_c - 1.3e-21",
          stable and agree and rec and rel is not None and passes, "float",
          "b_38 = %d of %d sites, N(mu_c) = %s, integer relation [nu, 1, beta, beta^2] . %s = 0; "
          "ratio - 1/3 = %s at mu_c - 1.3e-21 and %s at mu_c - 2e-21"
          % (b[38], T[38] + 1, mp.nstr(nu, 20), rel, mp.nstr(r_near - third, 4), mp.nstr(r_far - third, 4)))
    info("level counts: %.1f s" % (time.time() - t0))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ids", action="store_true", help="also the level counts and the density of states")
    args = ap.parse_args()
    t0 = time.time()
    run_exact()
    run_zero_energy()
    mu_c_fr, Wf = run_interval()
    run_integer_intervals(mu_c_fr, Wf)
    run_float(mu_c_fr)
    if args.ids:
        run_ids(mu_c_fr)
    nok = sum(RESULTS)
    nfail = len(RESULTS) - nok
    print("checks: %d ok, %d failed" % (nok, nfail))
    print("time: %.1f s" % (time.time() - t0))
    if nfail:
        print("RESULT: FAILED")
        sys.exit(1)
    print("RESULT: as stated")


if __name__ == "__main__":
    main()
