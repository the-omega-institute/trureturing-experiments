#!/usr/bin/env python3
"""Replay the exact identities and constants behind Appendix J.5.22 (the
pure-state threshold is exactly 1/5 for small retention).

Run with Python 3 and SymPy.  All arithmetic is exact: symbolic polynomial
algebra over the rationals, and Python fractions for the constants.  Square
roots in the constants are replaced by rational bounds in the direction that
makes the checked inequality harder (upper bounds in negative parts).

Setting.  R^8 is split into two shares of four cells (projections Pi_1, Pi_2).
A state S >= 0 has diagonal blocks A, D and off-diagonal block B; it is
normalised by Tr D = 1, so z = Tr A, w = z/4, L = z - 4.  A beat in a split frame
(an orthonormal basis of R^8 whose first four vectors span share 1) gives
S' = (c S^2 + (1-c) diag S^2)/nu, nu = Tr D_{S^2}.  Further notation of the page:
X = A - w Pi_1, alpha = |X|^2, u = |B|^2, s = 1 - |D|^2, Q = alpha - 3u,
N = D^2 + B^T B, Z = (A_{S^2})_0, G = |diag Z|^2; with the principal unit
eigenvector u of D, lambda_1(D) = 1 - tau, D_perp, beta = B u, B_perp = B - beta u^T,
x = |beta|/2, e = beta/|beta|, T_e = 4 e e^T - Pi_1, R = X - x T_e, q = e^T R e,
r = (Pi_1 - e e^T) R e, y = |R|.

Theorem (J.5.22).  Let 0 < c <= c_0 = 1/10 and let the pure initial state
rho_0 = v v^T satisfy 0 < gamma_2 < 1/5 (z_0 > 4).  Then share 1 wins for every
sequence of split frames, and if z_0, ..., z_{n+1} all stay below r_Q(c),
z_{n+1} - 4 >= 1.87 * 1.9135^n * (z_0 - 4).  Corollary: for 0 < c <= 1/10 the
pure-state threshold is exactly gamma_2 = 1/5.

The proof is a potential argument: inside the window L < 5c^2 the potential
Psi = L + sigma Q + s/2 - kappa (x y^2 + y^3) grows at least by the factor
Theta >= 1.9135 per beat (Lemma 7) and controls L.

What this script checks:
  Part I, identities (exact symbolic algebra; no sampling):
   - nu = 1 + u - s, (G1), (G2), (G3), (G4) for a general symmetric S with
     Tr D = 1; the frame is taken to be the coordinate frame, which is no loss
     because every quantity is invariant under the block-orthogonal change of
     frame.
   - Fact 4 (a), (b), (c), (e); Lemma 3 (rearrangement of Proposition 1 of
     J.5.21); Lemma 4 (derivative of Phi and its norm); Lemma 5 (i), (ii); the
     three formulas before Lemma 6 (omega, n, beta'_0) and the decomposition of
     N/nu - u u^T in the proof of Lemma 6 (ii); the Z decomposition and the
     varpi_0 - varpi identity of step 2 of Lemma 7; the exact difference (1) of
     step 0 and the identity for nu*mu of step 1; the starting-point formulas of
     section 7.  In these the share-1 frame is rotated so that e is the first
     cell and the share-2 frame so that u is the first cell of share 2 (again no
     loss by invariance); R, B_perp, D_perp and the scalars are general symbols.
   - Fact 2 (the window polynomial) as a polynomial identity in c.
  Part II, constants (exact rationals, page values hard-coded):
   - every constant of the table recomputed from its formula with the
     displayed inputs, with the displayed value on the safe side;
   - small numerical facts used in the text;
   - every condition at c = c_0 from the displayed constants: (B1), the side
     conditions, [B_perp], b_1..b_7 and the three starting brackets, each >= its
     displayed lower bound > 0;
   - the numbers in the theorem (sigma nu_max <= 0.53332, 0.99993/0.53332 >= 1.87,
     Theta >= 1.9135) and the relative margins quoted in the table section;
   - side evidence for evaluating only at c_0: at c = k/200, k = 1..20, every
     negative part is <= its value at c_0, every positive part >= the bound
     used, and every condition holds;
   - range remark: all conditions hold at c_0 = 51/500 with K = 35/2,
     sigma_s = 1/4, h_1 = h_2 = 1/40, h_3 = 1/200; at c_0 = 103/1000 each of the
     918 grid parameter sets fails some condition, and only b_3..b_7 fail.

NOT checked by the script (paper arguments on the page): Lemma 1 (memory
lemma), Lemma 2 and every inequality step of Facts 3-4, Corollary 1, Lemma 5
(iii), Lemma 6, Lemma 7 (the bounds that turn the identities into the
conditions b_1..b_7), the monotonicity argument of section 6 (the 20-point
evaluation is side evidence, not a proof), the induction and the contradiction
of section 7, and the corollary.  The conclusion of J.5 Conclusion 8 item 3
(the window) and the results quoted from J.5.16 and J.5.21 are used as given.
The numerical searches marked NUM on the page are not replayed.
"""
import sys
import time
import platform
from fractions import Fraction as Fr
from math import isqrt

import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

T0 = time.time()
N_CHECKS = 0
N_FAILED = 0


def report(name, cond):
    """Print one numbered check and record the outcome."""
    global N_CHECKS, N_FAILED
    N_CHECKS += 1
    if not cond:
        N_FAILED += 1
    print(("[ok]   " if cond else "[FAIL] ") + "%2d. " % N_CHECKS + name, flush=True)


def elapsed():
    print("  elapsed %.1f s" % (time.time() - T0), flush=True)


print("python %s, sympy %s" % (platform.python_version(), sp.__version__))

# ---------------------------------------------------------------------------
# small matrix algebra over a polynomial ring (lists of lists)
# ---------------------------------------------------------------------------


def mm(X, Y):
    return [[sum(X[i][k]*Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]


def tp(X):
    return [list(r) for r in zip(*X)]


def add(*Ms):
    return [[sum(M[i][j] for M in Ms) for j in range(len(Ms[0][0]))] for i in range(len(Ms[0]))]


def sc(a, X):
    return [[a*x for x in r] for r in X]


def trc(X):
    return sum(X[i][i] for i in range(len(X)))


def fro2(X):
    return sum(x*x for r in X for x in r)


def inner(X, Y):
    return sum(X[i][j]*Y[i][j] for i in range(len(X)) for j in range(len(X[0])))


def dg(X):
    return [[X[i][j] if i == j else 0*X[i][j] for j in range(len(X))] for i in range(len(X))]


def eq(X, Y):
    return all(X[i][j] == Y[i][j] for i in range(len(X)) for j in range(len(X[0])))


# ===========================================================================
# PART I: identities
# ===========================================================================
print("Part I: identities")

# ---------------------------------------------------------------------------
# Setting G: general symmetric S, Tr D = 1, coordinate frame
# ---------------------------------------------------------------------------
names = (["c"] + ["a%d%d" % (i, j) for i in range(4) for j in range(i, 4)]
         + ["b%d%d" % (i, j) for i in range(4) for j in range(4)]
         + ["d%d%d" % (i, j) for i in range(4) for j in range(i, 4) if (i, j) != (3, 3)])
RG, *GG = ring(",".join(names), QQ)
gmap = dict(zip(names, GG))
cG = gmap["c"]
one, zero = RG.one, RG.zero
A = [[gmap["a%d%d" % (min(i, j), max(i, j))] for j in range(4)] for i in range(4)]
B = [[gmap["b%d%d" % (i, j)] for j in range(4)] for i in range(4)]
D = [[gmap["d%d%d" % (min(i, j), max(i, j))] if (i, j) != (3, 3) else None for j in range(4)] for i in range(4)]
D[3][3] = 1 - D[0][0] - D[1][1] - D[2][2]
I4 = [[one if i == j else zero for j in range(4)] for i in range(4)]
eG = 1 - cG

w = QQ(1, 4)*trc(A)
L = trc(A) - 4
X = add(A, sc(-w, I4))
alpha, u_, s_ = fro2(X), fro2(B), 1 - fro2(D)
Q = alpha - 3*u_


def tl(M):
    t = QQ(1, 4)*trc(M)
    return add(M, sc(-t, I4))


# blocks of S^2
A2 = add(mm(A, A), mm(B, tp(B)))
B2 = add(mm(A, B), mm(B, D))
N = add(mm(D, D), mm(tp(B), B))
nu = trc(N)
Z = tl(A2)
Gd = fro2(dg(Z))
report("nu = Tr D^2 + |B|^2 = 1 + u - s", nu == 1 + u_ - s_)
report("(G1): L' nu = 2L + L^2/4 + Q + 4s (L' nu = Tr A_{S^2} - 4 nu)",
       trc(A2) - 4*nu == 2*L + QQ(1, 4)*L**2 + Q + 4*s_)
report("Z = (A_{S^2})_0 = 2wX + (X^2 + B B^T)_0", eq(Z, add(sc(2*w, X), tl(add(mm(X, X), mm(B, tp(B)))))))
# S' times nu: c S^2 + (1-c) diag S^2 (coordinate frame)
Ap = add(sc(cG, A2), sc(eG, dg(A2)))
Bp = sc(cG, B2)
Dp = add(sc(cG, N), sc(eG, dg(N)))
report("(G2): diag keeps each share's trace, so z(S') = z(S^2)", trc(Ap) == trc(A2) and trc(Dp) == trc(N))
report("(G2): nu X' = cZ + (1-c) diag Z, nu B' = c(AB + BD), nu D' = cN + (1-c) diag N",
       eq(tl(Ap), add(sc(cG, Z), sc(eG, dg(Z)))) and eq(Bp, sc(cG, B2))
       and eq(Dp, add(sc(cG, N), sc(eG, dg(N)))))
QS2 = fro2(Z) - 3*fro2(B2)
report("(G3): Q(S^2) = |Z|^2 - 3|AB + BD|^2 (definition of Q on the blocks of S^2)",
       QS2 == fro2(tl(A2)) - 3*fro2(B2))
report("(G3): Q' nu^2 = c^2 Q(S^2) + (1-c^2) G (Q' nu^2 = Q(c S^2 + (1-c) diag S^2))",
       fro2(tl(Ap)) - 3*fro2(Bp) == cG**2*QS2 + (1 - cG**2)*Gd)
report("(G4): nu^2 |D'|^2 = c^2 |N|^2 + (1-c^2) |diag N|^2 and Tr D' = 1 (Tr(cN + (1-c) diag N) = nu)",
       fro2(Dp) == cG**2*fro2(N) + (1 - cG**2)*fro2(dg(N)) and trc(Dp) == nu)
elapsed()

# ---------------------------------------------------------------------------
# Fact 2: the window polynomial
# ---------------------------------------------------------------------------
c = sp.symbols("c")
rr = sp.symbols("r")
quad = (12 - 21*c**2)*rr**2 - (48 - 30*c**2)*rr - 9*c**2
report("Fact 2: the quadratic at r = 4 + 5c^2 equals c^2 (15 - 390 c^2 - 525 c^4); its value at r = 0 is -9c^2",
       sp.expand(quad.subs(rr, 4 + 5*c**2) - c**2*(15 - 390*c**2 - 525*c**4)) == 0
       and sp.expand(quad.subs(rr, 0) + 9*c**2) == 0)

# ---------------------------------------------------------------------------
# Setting U: share-1 frame with e = first cell, share-2 frame with u = first cell
# ---------------------------------------------------------------------------
namesU = (["c", "w", "x", "tau", "lam"] + ["R%d%d" % (i, j) for i in range(4) for j in range(i, 4) if (i, j) != (3, 3)]
          + ["P%d%d" % (i, j) for i in range(4) for j in range(3)]
          + ["E%d%d" % (i, j) for i in range(3) for j in range(i, 3)])
RU, *UU = ring(",".join(namesU), QQ)
um = dict(zip(namesU, UU))
cU, wU, xU, tauU, lamU = um["c"], um["w"], um["x"], um["tau"], um["lam"]
oneU, zeroU = RU.one, RU.zero
I4U = [[oneU if i == j else zeroU for j in range(4)] for i in range(4)]
Rm = [[um["R%d%d" % (min(i, j), max(i, j))] if (i, j) != (3, 3) else None for j in range(4)] for i in range(4)]
Rm[3][3] = -(Rm[0][0] + Rm[1][1] + Rm[2][2])
e1 = [[oneU], [zeroU], [zeroU], [zeroU]]
Te = add(sc(4, mm(e1, tp(e1))), sc(-1, I4U))
Pe = add(I4U, sc(-1, mm(e1, tp(e1))))
AU = add(sc(wU, I4U), sc(xU, Te), Rm)
XU = add(sc(xU, Te), Rm)
beta = sc(2*xU, e1)
Bperp = [[um["P%d%d" % (i, j)] for j in range(3)] for i in range(4)]        # columns: cells 6, 7, 8
Dperp = [[um["E%d%d" % (min(i, j), max(i, j))] for j in range(3)] for i in range(3)]
# general symbols lam = lambda_1(D), tau; the identities do not need lam = 1 - tau except where stated
Bfull = [[beta[i][0]] + Bperp[i] for i in range(4)]
Dfull = [[lamU, zeroU, zeroU, zeroU]] + [[zeroU] + Dperp[i] for i in range(3)]
uvec = [[oneU], [zeroU], [zeroU], [zeroU]]
Pu = add(I4U, sc(-1, mm(uvec, tp(uvec))))


def tlU(M):
    t = QQ(1, 4)*trc(M)
    return add(M, sc(-t, I4U))


qv = Rm[0][0]
rvec = mm(Pe, mm(Rm, e1))
y2 = fro2(Rm)
Re = mm(Rm, e1)

# Fact 4 (a): with B_perp u = 0
report("Fact 4 (a): B = beta u^T + B_perp with B u = beta, B_perp u = 0; |B|^2 = 4x^2 + |B_perp|^2; "
       "B B^T = beta beta^T + B_perp B_perp^T",
       eq(mm(Bfull, uvec), beta) and eq(mm(Bfull, Pu), [[zeroU] + Bperp[i] for i in range(4)])
       and fro2(Bfull) == 4*xU**2 + fro2(Bperp)
       and eq(mm(Bfull, tp(Bfull)), add(mm(beta, tp(beta)), mm(Bperp, tp(Bperp)))))
report("Fact 4 (b): T_e e = 3e, T_e^2 = 2T_e + 3Pi_1, |T_e|^2 = 12, (T_e^2 + 4ee^T)_0 = 3T_e",
       eq(mm(Te, e1), sc(3, e1)) and eq(mm(Te, Te), add(sc(2, Te), sc(3, I4U))) and fro2(Te) == 12
       and eq(tlU(add(mm(Te, Te), sc(4, mm(e1, tp(e1))))), sc(3, Te)))
QSb = fro2(XU) - 3*fro2(beta)
report("Fact 4 (c): Q(S_beta) = alpha - 3|beta|^2 = Q + 3|B_perp|^2 = 8 x q + y^2",
       QSb == (fro2(XU) - 3*fro2(Bfull)) + 3*fro2(Bperp) and QSb == 8*xU*qv + y2)
varpi = wU + lamU + 3*xU + qv
pvec = add(sc(varpi, e1), rvec)
report("Fact 4 (e): (A + lambda_1(D)) beta = 2x p, p = varpi e + r, varpi = w + lambda_1 + 3x + q",
       eq(mm(add(AU, sc(lamU, I4U)), beta), sc(2*xU, pvec)))
report("Fact 4 (d) (decomposition used): y^2 = 4q^2/3 + 2|r|^2 + |R_perp|^2",
       y2 == QQ(4, 3)*qv**2 + 2*fro2(rvec) + fro2(add(mm(Pe, mm(Rm, Pe)), sc(QQ(1, 3)*qv, Pe))))
elapsed()

# Lemma 3: S_beta is the 5x5 matrix with blocks A, beta, 1 (u-cell); Q(S_beta^2) = |Z_beta|^2 - 3|(A+Pi_1) beta|^2
Zb = tlU(add(mm(AU, AU), mm(beta, tp(beta))))
Qbeta = fro2(Zb) - 3*fro2(mm(add(AU, I4U), beta))
report("Lemma 3: Z_beta = (A_{S_beta^2})_0 = 2wX + (X^2 + beta beta^T)_0",
       eq(Zb, add(sc(2*wU, XU), tlU(add(mm(XU, XU), mm(beta, tp(beta)))))))
Lw = 4*wU - 4
mQ = (2 + 3*xU)*(2 + xU) + QQ(1, 4)*Lw*(8 + Lw + 11*xU)
Pplus = 3*xU**2*Lw*(4 + QQ(3, 4)*Lw + 6*xU)
Ecal = -(20 + 5*xU + QQ(23, 4)*Lw)*y2 + (48 + 12*xU + 12*Lw)*fro2(Re) + 16*xU*qv**2
R2 = mm(Rm, Rm)
R3 = mm(R2, Rm)
C3cal = ((4*wU - 4*xU)*trc(R3) + 16*xU*mm(tp(e1), mm(R3, e1))[0][0] - 4*xU*qv*y2
         + (trc(mm(R3, Rm)) - QQ(1, 4)*y2**2))
report("Lemma 3: Q_beta = m_Q Q(S_beta) + P_+ + x E + C_3 (L = 4w - 4; R general traceless symmetric)",
       Qbeta == mQ*QSb + Pplus + xU*Ecal + C3cal)
report("Lemma 3 (proof lines): 12x^2(w-1)(3w+1+6x) = P_+; 8x m_Q = 32w^2x + (88w-24)x^2 + 24x^3; "
       "m_Q - x(20+5x+23L/4) = 4w^2 - 12wx - 2x^2; x(48+12x+12L) = 48wx + 12x^2",
       12*xU**2*(wU - 1)*(3*wU + 1 + 6*xU) == Pplus
       and 8*xU*mQ == 32*wU**2*xU + (88*wU - 24)*xU**2 + 24*xU**3
       and mQ - xU*(20 + 5*xU + QQ(23, 4)*Lw) == 4*wU**2 - 12*wU*xU - 2*xU**2
       and xU*(48 + 12*xU + 12*Lw) == 48*wU*xU + 12*xU**2)
elapsed()

# Lemma 5 (i), (ii)
AB = add(mm(AU, Bfull), mm(Bfull, Dfull))
ABp = add(mm(AU, Bperp), mm(Bperp, Dperp))
first = mm(mm(add(AU, sc(lamU, I4U)), beta), tp(uvec))
second = [[zeroU] + ABp[i] for i in range(4)]
report("Lemma 5 (i): AB + BD = (A + lambda_1) beta u^T + (A B_perp + B_perp D_perp), the two terms orthogonal",
       eq(AB, add(first, second)) and inner(first, second) == 0)
ZU = tlU(add(mm(AU, AU), mm(Bfull, tp(Bfull))))
Vp = tlU(mm(Bperp, tp(Bperp)))
QS2U = fro2(ZU) - 3*fro2(AB)
rhs5 = (Qbeta + 3*(1 - lamU)*mm(tp(beta), mm(add(sc(2, AU), sc(1 + lamU, I4U)), beta))[0][0]
        + 2*inner(Zb, Vp) + fro2(Vp) - 3*fro2(ABp))
report("Lemma 5 (ii): Z = Z_beta + V_perp and Q(S^2) = Q_beta + 3 tau beta^T(2A + (1+lambda_1)Pi_1) beta "
       "+ 2<Z_beta, V_perp> + |V_perp|^2 - 3|A B_perp + B_perp D_perp|^2 (tau = 1 - lambda_1)",
       eq(ZU, add(Zb, Vp)) and QS2U == rhs5)
elapsed()

# formulas before Lemma 6, with N = D^2 + B^T B in the share-2 frame (u first)
NU = add(mm(Dfull, Dfull), mm(tp(Bfull), Bfull))
nuU = trc(NU)
uNu = mm(tp(uvec), mm(NU, uvec))[0][0]
nvec = mm(Pu, mm(NU, uvec))
report("before Lemma 6: Tr(Pi_u^perp N) = Tr D_perp^2 + |B_perp|^2, n = Pi_u^perp N u = B_perp^T beta "
       "(as a vector of share 2)",
       trc(mm(Pu, NU)) == trc(mm(Dperp, Dperp)) + fro2(Bperp)
       and eq(nvec, [[zeroU]] + mm(tp(Bperp), beta)))
report("before Lemma 6: (AB + BD) u = (A + lambda_1) beta, so nu B' u = c (A + lambda_1) beta = 2 c x p",
       eq(mm(AB, uvec), mm(add(AU, sc(lamU, I4U)), beta))
       and eq(sc(cU, mm(AB, uvec)), sc(2*cU*xU, pvec)))
uuT = mm(uvec, tp(uvec))
lhs6 = add(NU, sc(-nuU, uuT))       # nu (N/nu - u u^T)
omega_nu = nuU - uNu                # nu * omega, since u^T N u / nu = 1 - omega
rhs6 = add(sc(-omega_nu, uuT), mm(uvec, tp(nvec)), mm(nvec, tp(uvec)), mm(Pu, mm(NU, Pu)))
report("Lemma 6 (ii): nu (N/nu - u u^T) = -nu omega u u^T + (u n^T + n u^T) + Pi_u^perp N Pi_u^perp",
       eq(lhs6, rhs6))
report("Lemma 6 (iii): for unit u_perp orthogonal to u, (AB + BD) u_perp = (A B_perp + B_perp D_perp) u_perp",
       all(mm(AB, [[zeroU]] + [[oneU if k == j else zeroU] for k in range(3)])[i][0] == ABp[i][j]
           for i in range(4) for j in range(3)))
elapsed()

# Lemma 7 step 2: Z decomposition; varpi_0 - varpi; step 0 and step 1 scalar identities
ZR = add(sc(2*wU, Rm), tlU(add(sc(xU, add(mm(Te, Rm), mm(Rm, Te))), R2)))
report("Lemma 7 step 2: Z = x(2w + 3x) T_e + Z_R + V_perp, Z_R = 2wR + (x(T_e R + R T_e) + R^2)_0",
       eq(ZU, add(sc(xU*(2*wU + 3*xU), Te), ZR, Vp)))
varpi0 = 2*wU + 3*xU
report("Lemma 7 step 2: varpi_0 - varpi = L/4 + tau - q when lambda_1 = 1 - tau",
       (varpi0 - varpi).compose(lamU, 1 - tauU) == QQ(1, 4)*Lw + tauU - qv)
report("Lemma 7 step 2: (6|q| + (6+4 sqrt2)|r|)^2 bound: 6^2 * 3/4 + (6+4 sqrt2)^2/2 = 61 + 24 sqrt2, "
       "and 24 sqrt2 <= 39 (1152 <= 1521)",
       sp.expand(36*sp.Rational(3, 4) + (6 + 4*sp.sqrt(2))**2/2 - (61 + 24*sp.sqrt(2))) == 0
       and 24**2*2 == 1152 and 1152 <= 1521)

Ls, Qs, ss, sps, QS2s, Gs_, Ws, Wps, nus, cs, ds, sgs, kps, sgss = sp.symbols(
    "L Q s sp QS2 G W Wp nu c delta sigma kappa sigma_s")
Lp_nu = 2*Ls + Ls**2/4 + Qs + 4*ss                         # (G1)
Qp_nu2 = cs**2*QS2s + (1 - cs**2)*Gs_                      # (G3)
Psi = Ls + sgs*Qs + sgss*ss - kps*Ws
Psip_nu = Lp_nu + sgs*Qp_nu2/nus + sgss*sps*nus - kps*Wps*nus
rhs1 = (ds*Ls + Ls**2/4 + (1 - (2 - ds)*sgs)*Qs + sgs*cs**2*QS2s/nus + sgs*(1 - cs**2)*Gs_/nus
        + (4 - (2 - ds)*sgss)*ss + sgss*nus*sps + (2 - ds)*kps*Ws - kps*nus*Wps)
sig_val = 1/(2 - 9*cs**3 - 4*cs**2)
report("Lemma 7 step 0: Psi' nu - (2-delta) Psi equals (1) (from (G1), (G3)), and 1 - (2-delta) sigma = -4c^2 sigma "
       "for delta = 9c^3, sigma = 1/(2 - delta - 4c^2)",
       sp.simplify(Psip_nu - (2 - ds)*Psi - rhs1) == 0
       and sp.simplify((1 - (2 - 9*cs**3)*sig_val) + 4*cs**2*sig_val) == 0)
xs, Bp2, Ls2 = sp.symbols("x Bp2 L2")
mQs = (2 + 3*xs)*(2 + xs) + Ls2/4*(8 + Ls2 + 11*xs)
report("Lemma 7 step 1: m_Q - 4 - 4u + 4s = 8x - 13x^2 + L(8 + L + 11x)/4 + 4(s - |B_perp|^2) with u = 4x^2 + |B_perp|^2",
       sp.expand(mQs - 4 - 4*(4*xs**2 + Bp2) + 4*ss - (8*xs - 13*xs**2 + Ls2/4*(8 + Ls2 + 11*xs) + 4*(ss - Bp2))) == 0)
elapsed()

# Lemma 4: derivative of Phi at b = r e_1
h = sp.Matrix(sp.symbols("h0:4"))
rp, tt = sp.symbols("rp t", positive=True)
E1 = sp.Matrix([1, 0, 0, 0])
bb = rp*E1 + tt*h
nb = sp.sqrt(sum(x**2 for x in bb))
Phi = 2*bb*bb.T/nb - nb/2*sp.eye(4)
DPhi = Phi.diff(tt).subs(tt, 0)
DPhi_page = 2*(h*E1.T + E1*h.T) - 2*h[0]*E1*E1.T - h[0]/2*sp.eye(4)
report("Lemma 4: D Phi(r e_1)[h] = 2(h e_1^T + e_1 h^T) - 2 h_1 e_1 e_1^T - (h_1/2) Pi_1, "
       "its squared norm is 3h_1^2 + 8(h_2^2 + h_3^2 + h_4^2), and |Phi(b)| = sqrt3 |b|",
       all(sp.simplify(DPhi[i, j] - DPhi_page[i, j]) == 0 for i in range(4) for j in range(4))
       and sp.expand(sum(x**2 for x in DPhi_page) - (3*h[0]**2 + 8*(h[1]**2 + h[2]**2 + h[3]**2))) == 0
       and sp.simplify(sum(x**2 for x in Phi.subs(tt, 0)) - 3*rp**2) == 0)

# section 7: starting point
a0 = sp.Matrix(sp.symbols("a0:4"))
z0 = sum(x**2 for x in a0)
aaT = a0*a0.T
Delta0 = sp.diag(*[(aaT - z0/4*sp.eye(4))[i, i] for i in range(4)])
cc = sp.symbols("cc")
A0 = cc*aaT + (1 - cc)*sp.diag(*[a0[i]**2 for i in range(4)])
t4 = sp.Matrix(sp.symbols("t0:4"))
B0 = cc*a0*t4.T
X0 = A0 - A0.trace()/4*sp.eye(4)
Q0 = sum(x**2 for x in X0) - 3*sum(x**2 for x in B0)
nt = sum(x**2 for x in t4)
report("start: Tr A = z_0 and Q_0 = (3/4) c^2 z_0 L_0 + (1-c^2)|Delta_0|^2 when |d_0| = 1 "
       "(d_0 with coordinates t_j in the share-2 frame)",
       sp.expand(A0.trace() - z0) == 0
       and sp.expand((Q0 - sp.Rational(3, 4)*cc**2*z0*(z0 - 4) - (1 - cc**2)*sum(x**2 for x in Delta0))
                     .subs(t4[3], 0).subs({t4[0]: 1, t4[1]: 0, t4[2]: 0})) == 0
       and sp.expand(sum(x**2 for x in B0) - cc**2*z0*nt) == 0)
Dd = cc*t4*t4.T + (1 - cc)*sp.diag(*[t4[i]**2 for i in range(4)])
S4 = sum(x**4 for x in t4)
report("start (homogeneous in |d_0|^2 = sum t_j^2): d_0^T D d_0 = c + (1-c) sum t_j^4, "
       "s_0 = (1-c^2)(1 - sum t_j^4), so 1 - d_0^T D d_0 = s_0/(1+c)",
       sp.expand((t4.T*Dd*t4)[0] - (cc*nt**2 + (1 - cc)*S4)) == 0
       and sp.expand(nt**2 - sum(x**2 for x in Dd) - (1 - cc**2)*(nt**2 - S4)) == 0)
sz, cphi = sp.symbols("sz cphi", positive=True)
report("start: c z_0/4 - (c/2) sqrt(z_0) cos phi = c(z_0/4 - sqrt(z_0)/2) + (c/2) sqrt(z_0)(1 - cos phi), "
       "z_0/4 - sqrt(z_0)/2 = sqrt(z_0) L_0 / (4(sqrt(z_0) + 2)), and (a_0 a_0^T)_0 = (z_0/4) T_e",
       sp.expand(cc*sz**2/4 - cc/2*sz*cphi - (cc*(sz**2/4 - sz/2) + cc/2*sz*(1 - cphi))) == 0
       and sp.simplify(sz**2/4 - sz/2 - sz*(sz**2 - 4)/(4*(sz + 2))) == 0
       and sp.simplify((aaT - z0/4*sp.eye(4)) - z0/4*(4*aaT/z0 - sp.eye(4))) == sp.zeros(4, 4))
elapsed()

# ===========================================================================
# PART II: constants
# ===========================================================================
print("Part II: constants (exact rationals; c_0 = 1/10, K = 14, sigma_s = 1/2, h_1 = h_2 = 1/40, h_3 = 1/100)")


def sqrt_up(p, M=10**18):
    p = Fr(p)
    n = -(-p.numerator*M*M//p.denominator)
    r = isqrt(n)
    if r*r < n:
        r += 1
    return Fr(r, M)


def f9(x, n=9):
    return "%.*g" % (n, float(x))


C0 = Fr(1, 10)
K = Fr(14)
SIG_S = Fr(1, 2)
H1 = H2 = Fr(1, 40)
H3 = Fr(1, 100)
S2U, S3U, S12U = sqrt_up(2), sqrt_up(3), sqrt_up(12)

PAGE = {
    "k_u": "4.05", "k_alpha": "17.3525", "k_s": "4.338125", "w_max": "1.0125", "z_max": "4.05",
    "nu_min": "0.95661875", "nu_max": "1.0405", "iota": "1.09276", "k_x": "1.006231", "k_y": "7.65132",
    "k_h": "10.2890", "k_1": "4.29760", "k_2": "3.17132", "lamA": "1.41664", "chi": "1.09501",
    "sigma": "0.512558", "kappa": "0.0717582", "ybar_max": "1.42466", "xbar_max": "0.0333580",
    "Gam_s": "0.00138917", "Gam_t": "0.0203647", "Dmax": "0.0307200", "xp_max": "0.0487180",
    "K_Delta": "1210.10", "C_3": "1.05429", "Theta": "1.9135",
}
P = {k: Fr(v) for k, v in PAGE.items()}
c = C0
c2 = c*c
print("Table: each displayed value recomputed from its formula with the displayed inputs")
report("k_u = 4 + 5c_0^2 = 4.05, k_alpha = 5(1 + k_u c_0^2) + 3k_u = 17.3525, k_s = k_alpha/4 = 4.338125",
       4 + 5*c2 == P["k_u"] and 5*(1 + P["k_u"]*c2) + 3*P["k_u"] == P["k_alpha"] and P["k_alpha"]/4 == P["k_s"])
report("w_max = 1 + 5c_0^2/4 = 1.0125, z_max = 4 + 5c_0^2 = 4.05, nu_min = 1 - k_s c_0^2 = 0.95661875, "
       "nu_max = 1 + k_u c_0^2 = 1.0405",
       1 + Fr(5, 4)*c2 == P["w_max"] and 4 + 5*c2 == P["z_max"] and 1 - P["k_s"]*c2 == P["nu_min"]
       and 1 + P["k_u"]*c2 == P["nu_max"])
UPPER = [
    ("iota >= nu_min^-2", "iota", 1/P["nu_min"]**2),
    ("k_x >= sqrt(1 + 5c_0^2/4)", "k_x", sqrt_up(1 + Fr(5, 4)*c2)),
    ("k_y >= sqrt(k_alpha) + sqrt12 k_x", "k_y", sqrt_up(P["k_alpha"]) + S12U*P["k_x"]),
    ("k_h >= 2 w_max sqrt(k_alpha) + (sqrt3/2) c_0 (k_alpha + k_u)", "k_h",
     2*P["w_max"]*sqrt_up(P["k_alpha"]) + S3U/2*c*(P["k_alpha"] + P["k_u"])),
    ("k_1 >= 2 w_max + 16 k_x c_0 + (sqrt3/2) k_y c_0", "k_1", 2*P["w_max"] + 16*P["k_x"]*c + S3U/2*P["k_y"]*c),
    ("k_2 >= 2 + 5c_0^2/4 + 3 k_x c_0 + 1.12 k_y c_0", "k_2",
     2 + Fr(5, 4)*c2 + 3*P["k_x"]*c + Fr(112, 100)*P["k_y"]*c),
    ("lambda_A bar >= w_max + (sqrt3/2) sqrt(k_alpha) c_0 + k_s c_0^2", "lamA",
     P["w_max"] + S3U/2*sqrt_up(P["k_alpha"])*c + P["k_s"]*c2),
    ("chi >= 1/(1 - 2 k_s c_0^2)", "chi", 1/(1 - 2*P["k_s"]*c2)),
    ("sigma >= 1/(2 - 9c_0^3 - 4c_0^2)", "sigma", 1/(2 - 9*c**3 - 4*c2)),
    ("kappa >= 14 sigma c_0^2", "kappa", K*P["sigma"]*c2),
]
xm, ym, Lm, sm, zm = P["k_x"]*c, P["k_y"]*c, 5*c2, P["k_s"]*c2, P["z_max"]
UPPER += [
    ("ybar_max >= (c k_1 k_y c + (3/2) c k_x c 5c^2 + c (6 k_x c + c z_max) k_s c^2 + k_h c)/nu_min", "ybar_max",
     (c*P["k_1"]*ym + Fr(3, 2)*c*xm*Lm + c*(6*xm + c*zm)*sm + P["k_h"]*c)/P["nu_min"]),
    ("xbar_max >= c_0^2 k_x k_2/nu_min", "xbar_max", c*xm*P["k_2"]/P["nu_min"]),
    ("Gamma_s >= 24 chi^2 xbar_max^2 k_s c^2", "Gam_s", 24*P["chi"]**2*P["xbar_max"]**2*sm),
    ("Gamma_tau >= [24 chi^2 xbar_max^2((k_s c^2 + c z_max)^2 k_s c^2 + 16 k_x^2 c^3 z_max) "
     "+ 2c^3 lamA^2 z_max] iota", "Gam_t",
     (24*P["chi"]**2*P["xbar_max"]**2*((sm + c*zm)**2*sm + 16*xm**2*c*zm) + 2*c**3*P["lamA"]**2*zm)*P["iota"]),
    ("Delta_max >= ((Gamma_s + Gamma_tau) k_s c^2)^(1/2)", "Dmax", sqrt_up((P["Gam_s"] + P["Gam_t"])*sm)),
    ("x'_max >= xbar_max + Delta_max/2", "xp_max", P["xbar_max"] + P["Dmax"]/2),
    ("K_Delta >= (1+h_1)/(4h_3) + 8(1 + 1/h_1) x'_max + 16 sqrt2 (1 + 1/h_1)^2 Delta_max", "K_Delta",
     (1 + H1)/(4*H3) + 8*(1 + 1/H1)*P["xp_max"] + 16*S2U*(1 + 1/H1)**2*P["Dmax"]),
    ("C_3 >= (1 + h_1)(1 + h_1 + (h_3/4) ybar_max)", "C_3", (1 + H1)*(1 + H1 + H3/4*P["ybar_max"])),
]
for nm, key, val in UPPER:
    report("%s: %s <= displayed %s" % (nm, f9(val, 12), PAGE[key]), val <= P[key])
th = (2 - 9*c**3)/P["nu_max"]
report("Theta = (2 - 9c_0^3)/nu_max = %s >= displayed 1.9135" % f9(th, 12), th >= P["Theta"])
elapsed()

print("Small numerical facts in the text")
report("c_0 < sqrt(4/7); 15 - 390c_0^2 - 525c_0^4 = 15 - 3.9 - 0.0525 >= 11.04",
       C0**2 < Fr(4, 7) and 390*c2 == Fr("3.9") and 525*c2**2 == Fr("0.0525") and 15 - Fr("3.9") - Fr("0.0525") >= Fr("11.04"))
report("Fact 4 (d): (3/4 + 1/2)^(1/2) = sqrt5/2 <= 1.12", Fr(5, 4) <= Fr(112, 100)**2)
report("Corollary 1: 16 (sqrt3/2)^3 = 6 sqrt3 and 4 (sqrt3/2) = 2 sqrt3",
       sp.simplify(16*(sp.sqrt(3)/2)**3 - 6*sp.sqrt(3)) == 0 and sp.simplify(4*sp.sqrt(3)/2 - 2*sp.sqrt(3)) == 0)
report("Lemma 7 step 3: 2(3/2)^2 = 9/2, 4(3/2)^3 = 27/2, (27/2) * 4 * 5 = 270, 23/4 * 5 = 115/4",
       2*Fr(3, 2)**2 == Fr(9, 2) and 4*Fr(3, 2)**3 == Fr(27, 2) and Fr(27, 2)*4*5 == 270 and Fr(23, 4)*5 == Fr(115, 4))
report("Lemma 7 (bounds): k_s c_0^2 < 1/4, so lambda_1(D) >= 1 - s > 3/4 and s, s' < 1/4", P["k_s"]*c2 < Fr(1, 4))

# ---------------------------------------------------------------------------
# conditions at c_0 from the displayed constants
# ---------------------------------------------------------------------------
print("Conditions at c_0 from the displayed constants")
delta = 9*c**3
nu_min, nu_max, iota, chi = P["nu_min"], P["nu_max"], P["iota"], P["chi"]
sigma, kappa = P["sigma"], P["kappa"]
KD, C3, Gs, Gt, lamA = P["K_Delta"], P["C_3"], P["Gam_s"], P["Gam_t"], P["lamA"]
k1, k2, kh, kx, ky = P["k_1"], P["k_2"], P["k_h"], P["k_x"], P["k_y"]
kxy = kx + ky
BR = {}   # name -> (positive part, negative part)
BR["(B1)"] = (Fr(15), 390*c2 + 525*c2*c2)
BR["8/13 - k_x c_0"] = (Fr(8, 13), xm)
BR["2 - k_x c_0"] = (Fr(2), xm)
BR["1 - (sqrt3/2) k_y c_0"] = (Fr(1), S3U/2*ym)
BR["sigma - 1/2"] = (sigma, Fr(1, 2))
BR["1/4 - k_s c_0^2"] = (Fr(1, 4), sm)
BR["1 - c_0 z_max"] = (Fr(1), c*zm)
BR["[B_perp]"] = (Fr(12), 2*kh*c + 3*lamA**2)
BR["b_1"] = (Fr(9), 8*kx/nu_min)
BR["b_2"] = (Fr(1, 4), c2*(8 + 5*c2 + 11*xm)/(4*nu_min)
             + kappa*iota*(9*(1 + H1)*(1 + H2)*c**3*k2*xm**3 + 270*(1 + H2)**2*C3*c**5*xm**3))
BR["b_3"] = ((1 - c2)/nu_max, K*c2*iota*(2*(1 + H1)*c*xm*k2 + 4*C3*kh*c))
BR["b_4"] = (K*(2 - delta), (20 + 5*xm + Fr(115, 4)*c2)/nu_min + 4*K*iota*(1 + H1)*(1 + H2)*c**3*k2*k1**2)
BR["b_5"] = (K*(2 - delta), 2*S3U*(P["w_max"] + 4*xm)/nu_min + 16*K*iota*C3*(1 + H2)**2*c**3*k1**3)
BR["b_6"] = (4 - 2*SIG_S,
             c2/nu_min*(20*c2 + SIG_S*(8*xm + Fr(5, 4)*c2*(8 + 5*c2 + 11*xm) + 4*sm)) + kappa*nu_max*KD*Gt
             + kappa*iota*(2*(1 + H1)*(1 + 1/H2)*c**3*xm*k2*(6*xm + c*zm)**2*sm
                           + 4*(1 + 1/H2)**2*C3*c**3*(6*xm + c*zm)**3*sm**2))
BR["b_7"] = (SIG_S*nu_min, kappa*nu_max*KD*Gs)
BR["start L_0"] = (Fr(1), Fr(9, 4)*kappa*kxy*c**3*5*c2)
BR["start |Delta_0|^2"] = ((1 - c2)/2, 3*kappa*kxy*c)
BR["start s_0"] = (SIG_S, 9*kappa*kxy*c**3*zm*chi)
DISPLAY = {"(B1)": "11.04", "8/13 - k_x c_0": "0.514", "2 - k_x c_0": "1.89", "1 - (sqrt3/2) k_y c_0": "0.337",
           "sigma - 1/2": "0.0125", "1/4 - k_s c_0^2": "0.206", "1 - c_0 z_max": "0.595", "[B_perp]": "3.92",
           "b_1": "0.585", "b_2": "0.226", "b_3": "0.277", "b_4": "2.37", "b_5": "1.22", "b_6": "1.15",
           "b_7": "0.352", "start L_0": "0.99993", "start |Delta_0|^2": "0.308", "start s_0": "0.475"}
for nm, (pp, nn) in BR.items():
    val = pp - nn
    report("%s = %s >= displayed %s > 0" % (nm, f9(val, 8), DISPLAY[nm]), val >= Fr(DISPLAY[nm]) > 0)

print("Numbers in the theorem and in the table section")
report("sigma nu_max <= 0.512558 * 1.0405 = %s <= 0.53332" % f9(sigma*nu_max, 9), sigma*nu_max <= Fr("0.53332"))
report("0.99993/0.53332 = %s >= 1.87 and Theta >= 1.9135" % f9(Fr("0.99993")/Fr("0.53332"), 9),
       Fr("0.99993")/Fr("0.53332") >= Fr("1.87") and P["Theta"] >= Fr("1.9135"))
marg = {nm: Fr(DISPLAY[nm])/BR[nm][0] for nm in BR}
order = sorted(marg, key=lambda k: marg[k])
print("    relative margins (displayed lower bound / positive part), smallest first:")
print("    " + ", ".join("%s %.4f" % (k, float(marg[k])) for k in order[:6]))
bs = sorted([k for k in marg if k.startswith("b_")], key=lambda k: marg[k])
report("among b_1..b_7 the smallest relative margins are b_5 (~4.4%), b_1 (~6.5%), b_4 (~8.5%)",
       bs[:3] == ["b_5", "b_1", "b_4"] and "%.1f" % (100*marg["b_5"]) == "4.4"
       and "%.1f" % (100*marg["b_1"]) == "6.5" and "%.1f" % (100*marg["b_4"]) == "8.5")
print("    note: over all listed conditions the smallest relative margin is %s (%.2f%%)"
      % (order[0], 100*float(marg[order[0]])))
elapsed()

# ---------------------------------------------------------------------------
# side evidence on 20 rational points and the range remark
# ---------------------------------------------------------------------------


def conditions(cv, k, params):
    """All conditions as (positive part, negative part) at retention cv with constants k fixed and
    the c-dependent chain recomputed (roots by rational upper bounds)."""
    Kp, ss_, h1, h2, h3 = params
    cq = cv*cv
    zmx = 4 + 5*cq
    nmin = 1 - k["k_s"]*cq
    nmax = 1 + k["k_u"]*cq
    io = 1/nmin**2
    ch = 1/(1 - 2*k["k_s"]*cq)
    lA = k["w_max"] + S3U/2*sqrt_up(k["k_alpha"])*cv + k["k_s"]*cq
    dl = 9*cv**3
    sg = 1/(2 - dl - 4*cq)
    kp = Kp*sg*cq
    xm_, ym_, sm_ = k["k_x"]*cv, k["k_y"]*cv, k["k_s"]*cq
    ybar = (cv*k["k_1"]*ym_ + Fr(3, 2)*cv*xm_*5*cq + cv*(6*xm_ + cv*zmx)*sm_ + k["k_h"]*cv)/nmin
    xbar = cv*xm_*k["k_2"]/nmin
    gs = 24*ch**2*xbar**2*sm_
    gt = (24*ch**2*xbar**2*((sm_ + cv*zmx)**2*sm_ + 16*xm_**2*cv*zmx) + 2*cv**3*lA**2*zmx)*io
    dm = sqrt_up((gs + gt)*sm_)
    xpm = xbar + dm/2
    kd = (1 + h1)/(4*h3) + 8*(1 + 1/h1)*xpm + 16*S2U*(1 + 1/h1)**2*dm
    c3 = (1 + h1)*(1 + h1 + h3/4*ybar)
    kxy_ = k["k_x"] + k["k_y"]
    C = {}
    C["(B1)"] = (Fr(15), 390*cq + 525*cq*cq)
    C["8/13 - k_x c"] = (Fr(8, 13), xm_)
    C["2 - k_x c"] = (Fr(2), xm_)
    C["1 - (sqrt3/2) k_y c"] = (Fr(1), S3U/2*ym_)
    C["sigma - 1/2"] = (sg, Fr(1, 2))
    C["1/4 - k_s c^2"] = (Fr(1, 4), sm_)
    C["1 - c z_max"] = (Fr(1), cv*zmx)
    C["[B_perp]"] = (Fr(12), 2*k["k_h"]*cv + 3*lA**2)
    C["b_1"] = (Fr(9), 8*k["k_x"]/nmin)
    C["b_2"] = (Fr(1, 4), cq*(8 + 5*cq + 11*xm_)/(4*nmin)
                + kp*io*(9*(1 + h1)*(1 + h2)*cv**3*k["k_2"]*xm_**3 + 270*(1 + h2)**2*c3*cv**5*xm_**3))
    C["b_3"] = ((1 - cq)/nmax, Kp*cq*io*(2*(1 + h1)*cv*xm_*k["k_2"] + 4*c3*k["k_h"]*cv))
    C["b_4"] = (Kp*(2 - dl), (20 + 5*xm_ + Fr(115, 4)*cq)/nmin + 4*Kp*io*(1 + h1)*(1 + h2)*cv**3*k["k_2"]*k["k_1"]**2)
    C["b_5"] = (Kp*(2 - dl), 2*S3U*(k["w_max"] + 4*xm_)/nmin + 16*Kp*io*c3*(1 + h2)**2*cv**3*k["k_1"]**3)
    C["b_6"] = (4 - 2*ss_,
                cq/nmin*(20*cq + ss_*(8*xm_ + Fr(5, 4)*cq*(8 + 5*cq + 11*xm_) + 4*sm_)) + kp*nmax*kd*gt
                + kp*io*(2*(1 + h1)*(1 + 1/h2)*cv**3*xm_*k["k_2"]*(6*xm_ + cv*zmx)**2*sm_
                         + 4*(1 + 1/h2)**2*c3*cv**3*(6*xm_ + cv*zmx)**3*sm_**2))
    C["b_7"] = (ss_*nmin, kp*nmax*kd*gs)
    C["start L_0"] = (Fr(1), Fr(9, 4)*kp*kxy_*cv**3*5*cq)
    C["start |Delta_0|^2"] = ((1 - cq)/2, 3*kp*kxy_*cv)
    C["start s_0"] = (ss_, 9*kp*kxy_*cv**3*zmx*ch)
    C["Theta - 1"] = ((2 - dl)/nmax, Fr(1))
    return C


print("Side evidence: c = k/200, k = 1..20, constants fixed at the displayed values")
kdisp = {n: P[n] for n in ("k_u", "k_alpha", "k_s", "w_max", "k_x", "k_y", "k_h", "k_1", "k_2")}
params = (K, SIG_S, H1, H2, H3)
Cref = conditions(C0, kdisp, params)
ok_mono = True
for kk in range(1, 21):
    cv = Fr(kk, 200)
    Cc = conditions(cv, kdisp, params)
    for nm, (pp, nn) in Cc.items():
        pr, nr = Cref[nm]
        okN = nn <= nr
        okP = pp >= pr or nm == "sigma - 1/2"      # sigma >= 1/2 holds for every c; its positive part grows with c
        if not (okN and okP and pp - nn > 0):
            ok_mono = False
            print("    fails at c = %s: %s (N <= N(c_0): %s, P >= P(c_0): %s)" % (cv, nm, okN, okP))
report("at all 20 points every negative part <= its value at c_0, every positive part >= its value at c_0 "
       "(except sigma, see the page), every condition > 0", ok_mono)


def all_ok(c0g, Kp, ss_, h, h3):
    k = {}
    k["k_u"] = 4 + 5*c0g**2
    k["k_alpha"] = 5*(1 + k["k_u"]*c0g**2) + 3*k["k_u"]
    k["k_s"] = k["k_alpha"]/4
    k["w_max"] = 1 + Fr(5, 4)*c0g**2
    k["k_x"] = sqrt_up(1 + Fr(5, 4)*c0g**2, 10**12)
    k["k_y"] = sqrt_up(k["k_alpha"], 10**12) + S12U*k["k_x"]
    k["k_h"] = 2*k["w_max"]*sqrt_up(k["k_alpha"], 10**12) + S3U/2*c0g*(k["k_alpha"] + k["k_u"])
    k["k_1"] = 2*k["w_max"] + 16*k["k_x"]*c0g + S3U/2*k["k_y"]*c0g
    k["k_2"] = 2 + Fr(5, 4)*c0g**2 + 3*k["k_x"]*c0g + Fr(112, 100)*k["k_y"]*c0g
    Cg = conditions(c0g, k, (Kp, ss_, h, h, h3))
    return [n for n, (pp, nn) in Cg.items() if not pp - nn > 0]


print("Range remark")
bad = all_ok(Fr(51, 500), Fr(35, 2), Fr(1, 4), Fr(1, 40), Fr(1, 200))
report("c_0 = 51/500 with K = 35/2, sigma_s = 1/4, h_1 = h_2 = 1/40, h_3 = 1/200: all conditions hold %s" % bad,
       not bad)
count = 0
all_fail = True
union = set()
for j in range(16, 50):
    for ss_ in (Fr(1, 4), Fr(1, 2), Fr(1)):
        for hh in (Fr(1, 80), Fr(1, 40), Fr(1, 20)):
            for h3 in (Fr(1, 200), Fr(1, 100), Fr(1, 50)):
                count += 1
                b = all_ok(Fr(103, 1000), Fr(j, 2), ss_, hh, h3)
                if not b:
                    all_fail = False
                union |= set(b)
print("    conditions that fail somewhere on the grid: %s" % sorted(union))
report("c_0 = 103/1000: each of the %d grid parameter sets (K = 8, 17/2, ..., 49/2) fails some condition"
       % count, all_fail and count == 918)
report("c_0 = 103/1000: the failing conditions are among b_3, b_4, b_5, b_6, b_7",
       union <= {"b_3", "b_4", "b_5", "b_6", "b_7"})
elapsed()

print()
if N_FAILED == 0:
    print("ALL CHECKS PASSED (%d checks): the identities of J.5.22 hold symbolically, every displayed constant "
          "is on the safe side of its formula, every condition holds at c_0 = 1/10 with the displayed bounds, "
          "and the range remark replays (the inequality chain of Lemmas 1-7 and the induction are paper "
          "arguments)." % N_CHECKS)
    sys.exit(0)
print("CHECKS FAILED: %d of %d" % (N_FAILED, N_CHECKS))
sys.exit(1)
