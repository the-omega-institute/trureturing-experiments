#!/usr/bin/env python3
"""Replay the exact certificates for the two-beat extremum and its threshold
(Theorem E and Theorem E' of Appendix J.5.21).

Run with Python 3, SymPy and mpmath.  Apart from one 50-digit cross-check
(step 8, labelled) all arithmetic is exact and rational.

Setting.  R^8 is split into two shares of four cells, with projections Pi_1,
Pi_2.  For a state rho write A, D for its diagonal blocks and B for the
off-diagonal 4x4 block; z(rho) = Tr A / Tr D is the weight ratio.  A split frame
is an orthonormal basis of R^8 whose first four vectors span share 1.  One beat
in a split frame is S = c*rho + (1-c)*diag(rho) (diag taken in that frame,
0 < c < 1) followed by rho' = S^2.  Start from a pure state rho_0 = v v^T with
gamma_k = |Pi_k v|^2 and z_0 = gamma_1/gamma_2 >= 4.  Lemma 20 of J.5.16 gives
the frames that minimise the ratio after one beat; by Fact 3 of J.5.21 the
half-step in any such frame is S = c*rho + (1-c)*((1/4) Tr A Pi_1 + D).  Taking
these frames in every beat gives the trajectory rho_n^flat with ratio
z_n^flat, which depends only on c, z_0 and n.

Theorem E.  Let 0 < c < 1, z_0 >= 4, and z_0 <= 250 or c >= c_sharp, where
c_sharp is the unique positive root of

  l(c) = 144c^13+1584c^12+5592c^11+8280c^10+9313c^9+8631c^8+6844c^7
         +4732c^6+2614c^5+1042c^4+324c^3+52c^2+c-1.

For any two split frames in the first two beats, z_2 >= z_2^flat.

Theorem E'.  Let 0 < c < 1 and z_0 >= 4.  z_2 >= z_2^flat holds for all split
frames of the first two beats if and only if Psharp_0(c, z_0) >= 0.  This holds
for every z_0 when c >= c_sharp; for 0 < c < c_sharp, Psharp_0(c, .) has exactly
one positive zero z_sharp(c) > 250 and the condition is z_0 <= z_sharp(c); for
z_0 > z_sharp(c) an explicit history gives z_2 < z_2^flat.

The proof (page J.5.21, sections 3 and 4) reduces the comparison to the sign of
a polynomial P in the central moments Achk_2, Achk_3, Achk_4 of the first-beat
weights of share 1, with coefficients P_1..P_4 (and P_0) in c and z, then to
Psharp = P_1 (12 P_2 + 7 P_4) - P_3^2 = (1-c)^3 Psharp_0(c, z).

What this script checks (deterministic):
  1. From the 8x8 definition (first beat in an arbitrary split frame, written in
     the amplitudes of v in that frame) it builds Tr A_1, Tr A_1^2, Tr D_1^2,
     |B_1|_F^2 and compares them with the step-2 formulas of the page.  From
     these traces it rebuilds P (step 4) and checks P = P_1 A2 + P_2 A2^2
     + P_3 A3 + P_4 A4 with P_0..P_4 as printed on the page, together with the
     step-3 facts that are polynomial identities or coefficient signs.
  2. Psharp = (1-c)^3 Psharp_0 with integer coefficients, degree 21 in c and 8
     in z, no further factor (1-c); the identities for 12P_2+7P_4 and
     6P_2+(7/2)P_4 used in Theorem E'; Lemma 3 and the value at w*.
  3. Step 7(a): the z^8 coefficient is 64 c^8 l(c); the identity
     4 l = (8c^3+7c^2+6c+3)(3c+1)^2 L_1 - (1-c) L_3^2; l has one sign change;
     l(969513663/10^10) < 0 < l(969513664/10^10).
  4. Step 7(b): the coefficients of z^0..z^7 are c^m_k f_k(c) with
     m_k = 4,2,0,2,4,4,6,8 and every f_k has positive Bernstein coefficients on
     [0, 1] (minimum printed).
  5. Step 7(c): bivariate Bernstein coefficients of Psharp_0 on the five boxes
     c in [0,1/16],[1/16,1/8],[1/8,1/4],[1/4,1/2],[1/2,1], z in [4,250] are all
     positive; the minimum on each box is printed and compared, to the nearest
     integer, with 393216, 516586, 805206, 3267481, 241557558.
  6. Feasibility certificate of Theorem E': the two inequalities U >= 0, V >= 0
     (expanded in powers of z-4) have Bernstein coefficients >= 0 on
     c in [0, 969513664/10^10], and > 0 for the (z-4)^0 coefficients; their
     equivalence with -z/6 <= w* <= z/2.
  7. Two-beat runs in exact rational arithmetic on the 8x8 matrices: Example 1,
     the five points on the Lemma-3 family, and three counterexamples beyond the
     threshold (c = 1/100, 1/20, 19/200 with initial ratios 4036, 988, 4921).
     The runs use the identity M = Dv Mhat Dv, Dv = diag(v): every matrix of the
     walk is stored as Mhat, which is rational even when v is not, and
     (M N)hat = Mhat diag(v_i^2) Nhat.  The second beat uses the closed form of
     Fact 3 (the half-step in any Lemma-20 frame).  The ratios are compared with
     the step-2/step-3 closed form and with the sign of P.
  8. 50-digit cross-check of step 7 with explicit frames: the second-beat frame
     is constructed (share 1 by plane rotations equalising the diagonal of A,
     share 2 by an eigenbasis of D) and the beat is taken as c rho + (1-c) diag.
  9. Section 6 of the page: the two identities of Proposition 1 (symbolic, with
     e the first coordinate vector, which is no loss by rotation invariance),
     Example 2 and the values attached to example (iv) of J.5.16.
 10. Numbers the page marks NUM, replayed with exact arithmetic where it is
     cheap: z_sharp(1/100), z_sharp(1/20), z_sharp(19/200) to two decimals, and
     the grid statement about the minimum of z_sharp (no negative value at
     z_0 = 279.4, negatives exactly for c in [0.0615, 0.0630] at z_0 = 279.5 on
     the grid c = k/10^4).

NOT checked by the script (paper arguments on the page; the script uses only
their conclusions): step 1 (Lemma 20 of J.5.16 and the reduction to the second
beat in a Lemma-20 frame); Fact 3 of J.5.21; the monotonicity argument of
step 3 (adding the same nonnegative number to numerator and denominator of a
ratio > 1); Lemmas 1 and 2 (Cauchy-Schwarz moment inequalities; the script
only checks that the Lemma-3 family attains them); the reduction of step 5 to
the quadratic in w; Descartes' rule of signs and the logic of Theorem E'
assembling the certificates.  The limits z_sharp(c) -> infinity at c -> 0 and
c -> c_sharp, Proposition 2 and the three-beat searches of section 5 are not
replayed.
"""
import sys
import time
import platform
from fractions import Fraction as Fr
from math import comb

import sympy as sp
import mpmath as mp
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


print("python %s, sympy %s, mpmath %s" % (platform.python_version(), sp.__version__, mp.__version__))

# ---------------------------------------------------------------------------
# Polynomials printed on the page (step 4, step 7, Theorem E')
# ---------------------------------------------------------------------------
c, z = sp.symbols("c z")
eps = 1 - c
P0 = 9*c**6*z**3 + 6*c**5*z**3 + 24*c**5*z**2 + c**4*z**3 + 24*c**4*z**2 + 16*c**4*z + 32*c**2*z + 16
Kc = 7*c**4 - 2*c**3 + 2*c + 1
P2 = 4*eps**2*Kc*P0
P4 = 16*c**2*eps**3*(3*c + 1)*P0
P1_over_eps = (c**4*(48*c**7 + 168*c**6 + 93*c**5 + 115*c**4 + 58*c**3 + 22*c**2 + 9*c - 1)*z**5
               + 8*c**4*(6*c**7 + 18*c**6 + 88*c**5 + 101*c**4 + 62*c**3 + 28*c**2 + 12*c + 5)*z**4
               + 16*c**2*(-15*c**9 + 15*c**8 + 75*c**7 + 61*c**6 + 58*c**5 + 74*c**4 + 22*c**3 + 22*c**2 + 4*c + 4)*z**3
               + 32*(-12*c**10 + 16*c**9 + 20*c**8 + 56*c**7 + 32*c**6 + 14*c**5 + 22*c**4 + 5*c**3 + 5*c**2 + c + 1)*z**2
               + 64*c**2*(16*c**4 + 13*c**3 + 7*c**2 + 2*c + 2)*z + 512*c**4)
P1 = eps*P1_over_eps
H3 = (c**2*(24*c**6 + 72*c**5 + 67*c**4 + 32*c**3 - 2*c**2 - 1)*z**4      # P_3 / (4 c^2 eps^2)
      + 8*c**4*(c + 1)*(3*c**3 + 9*c**2 + 25*c + 11)*z**3
      + 16*c**2*(c + 1)*(-3*c**5 + 15*c**4 + 4*c**3 + 4*c**2 + 8*c + 8)*z**2
      + 64*(2*c**6 + 6*c**4 + c**2 + 2*c + 1)*z + 192*c**2)
P3 = 4*c**2*eps**2*H3
ELL = (144*c**13 + 1584*c**12 + 5592*c**11 + 8280*c**10 + 9313*c**9 + 8631*c**8 + 6844*c**7
       + 4732*c**6 + 2614*c**5 + 1042*c**4 + 324*c**3 + 52*c**2 + c - 1)
G = 8*c**3 + 7*c**2 + 6*c + 3
L1 = 48*c**7 + 168*c**6 + 93*c**5 + 115*c**4 + 58*c**3 + 22*c**2 + 9*c - 1
L3 = 24*c**6 + 72*c**5 + 67*c**4 + 32*c**3 - 2*c**2 - 1
C_LO = Fr(969513663, 10**10)
C_HI = Fr(969513664, 10**10)

# ---------------------------------------------------------------------------
# Step 1: traces of rho_1 from the 8x8 definition
# ---------------------------------------------------------------------------
print("Step 1: the first beat from the 8x8 matrices")
Ramp, ca, *V = ring("c,x1,x2,x3,x4,y1,y2,y3,y4", QQ)
NN = 8
S0 = [[ca*V[i]*V[j] + ((1 - ca)*V[i]**2 if i == j else 0) for j in range(NN)] for i in range(NN)]
rho1 = [[sum(S0[i][k]*S0[k][j] for k in range(NN)) for j in range(NN)] for i in range(NN)]
I1, I2 = range(0, 4), range(4, 8)
tr_A = sum(rho1[i][i] for i in I1)
tr_A2 = sum(rho1[i][j]**2 for i in I1 for j in I1)
tr_D2 = sum(rho1[i][j]**2 for i in I2 for j in I2)
b_F2 = sum(rho1[i][j]**2 for i in I1 for j in I2)

# one ring for everything polynomial below
RB = ring("c,z,q1,q2,q3,p1,p2,p3,p4,r1,r2,r3,r4", QQ)
Rb, Cb, Zb, Q1, Q2, Q3, Pa1, Pa2, Pa3, Pa4, Ra1, Ra2, Ra3, Ra4 = RB
PW = [Pa1, Pa2, Pa3, Pa4]
RW = [Ra1, Ra2, Ra3, Ra4]


def to_weights(f):
    """Rewrite a polynomial in c and the amplitudes as a polynomial in c and the
    squared amplitudes p_i = x_i^2, r_j = y_j^2; report whether all exponents are even."""
    out = Rb.zero
    even = True
    for mon, co in f.terms():
        if any(k % 2 for k in mon[1:]):
            even = False
        e = [k // 2 for k in mon[1:]]
        out += Rb({(mon[0], 0, 0, 0, 0) + tuple(e): co})
    return out, even


TA, ev1 = to_weights(tr_A)
TA2, ev2 = to_weights(tr_A2)
TD2, ev3 = to_weights(tr_D2)
BB2, ev4 = to_weights(b_F2)
report("the four traces of rho_1 are even in every amplitude (polynomials in the weights)",
       ev1 and ev2 and ev3 and ev4)

# step-2 formulas of the page, homogeneous version with Dhat_1 = 1 (sum of the r_j is 1)
zz = sum(PW)
Ah = {m: sum(pi**m for pi in PW) for m in range(1, 5)}
Dh = {m: sum(rj**m for rj in RW) for m in range(1, 5)}
e_ = 1 - Cb
page_TA = (1 - Cb**2)*Ah[2] + Cb**2*zz*(zz + 1)
page_TA2 = (Cb**4*zz**4 + 4*Cb**3*e_*zz**2*Ah[2] + 4*Cb**2*e_**2*zz*Ah[3] + 2*Cb**2*e_**2*Ah[2]**2
            + e_**3*(3*Cb + 1)*Ah[4] + 2*Cb**2*(Cb**2*zz**3 + 2*Cb*e_*zz*Ah[2] + e_**2*Ah[3]) + Cb**4*zz**2)
page_TD2 = (Cb**4 + 4*Cb**3*e_*Dh[2] + 4*Cb**2*e_**2*Dh[3] + 2*Cb**2*e_**2*Dh[2]**2 + e_**3*(3*Cb + 1)*Dh[4]
            + 2*Cb**2*zz*(Cb**2 + 2*Cb*e_*Dh[2] + e_**2*Dh[3]) + Cb**4*zz**2)
page_BB2 = Cb**2*(e_**2*(Ah[3] + zz*Dh[3]) + 2*e_**2*Ah[2]*Dh[2] + 2*Cb*e_*(Ah[2] + zz*Dh[2])*(1 + zz)
                  + Cb**2*zz*(1 + zz)**2)


def unit_share2(f):
    """Impose r1+r2+r3+r4 = 1 (the normalisation gamma_2 = 1 of the hat weights)."""
    return f.compose(Ra4, 1 - Ra1 - Ra2 - Ra3)


for nm, mine, page in (("Tr A_1", TA, page_TA), ("Tr A_1^2", TA2, page_TA2),
                       ("Tr D_1^2", TD2, page_TD2), ("|B_1|_F^2", BB2, page_BB2)):
    report("step 2: %s from the 8x8 matrices equals the page formula (hat weights, Dhat_1 = 1)" % nm,
           unit_share2(mine) == unit_share2(page))
elapsed()

# N's from the 8x8 traces; second share concentrated in one cell (r = (1,0,0,0))
N1 = Cb**2*TA2 + QQ(1, 4)*(1 - Cb**2)*TA**2
N2 = TD2
NX = Cb**2*BB2


def concentrate(f):
    return f.compose([(Ra1, Rb.one), (Ra2, Rb.zero), (Ra3, Rb.zero), (Ra4, Rb.zero)])


def share1(f, vals):
    return f.compose(list(zip(PW, vals)))


N1o, N2o, NXo = concentrate(N1), concentrate(N2), concentrate(NX)
report("step 3: N_2 circle = (1 + c^2 z)^2 (z = p1+..+p4)", N2o == (1 + Cb**2*zz)**2)

# step 3: coefficient signs of the Dhat terms (eps treated as an independent nonnegative symbol)
E3, M3 = sp.symbols("eps zhat")
Ahs = sp.symbols("Ah2:5")
Dhs = sp.symbols("Dh2:5")
TD2s = (c**4 + 4*c**3*E3*Dhs[0] + 4*c**2*E3**2*Dhs[1] + 2*c**2*E3**2*Dhs[0]**2 + E3**3*(3*c + 1)*Dhs[2]
        + 2*c**2*M3*(c**2 + 2*c*E3*Dhs[0] + E3**2*Dhs[1]) + c**4*M3**2)
NXs = c**2*c**2*(E3**2*(Ahs[1] + M3*Dhs[1]) + 2*E3**2*Ahs[0]*Dhs[0] + 2*c*E3*(Ahs[0] + M3*Dhs[0])*(1 + M3)
                 + c**2*M3*(1 + M3)**2)
ok = True
for f in (TD2s, NXs):
    for mon, co in sp.Poly(sp.expand(f), c, E3, M3, *Ahs, *Dhs).terms():
        if any(mon[6:]) and co <= 0:
            ok = False
report("step 3: in N_2 and N_x every monomial containing a Dhat_m has a positive coefficient "
       "(c, eps, z, Ahat_m >= 0)", ok)
tA_lb = sp.expand((1 - c**2)*(z**2/4) + c**2*z*(z + 1) - 2*(1 + c**2*z) - (z**2/4 - 2 + c**2*(sp.Rational(3, 4)*z**2 - z)))
tt = sp.symbols("t")
shifted = sp.Poly(sp.expand((z**2/4 - 2 + c**2*(sp.Rational(3, 4)*z**2 - z)).subs(z, 4 + tt)), tt, c)
report("step 3: Tr A_1 - 2(1+c^2 z) = z^2/4 - 2 + c^2(3z^2/4 - z) + (1-c^2) Achk_2, and the right side "
       "has positive coefficients in t = z-4",
       tA_lb == 0 and all(co > 0 for co in shifted.coeffs()))

# step 4: P from the 8x8 traces, weights p_i = z/4 + q_i
zq = Zb/4
q4 = -(Q1 + Q2 + Q3)
qs = [Q1, Q2, Q3, q4]
flat = [zq]*4
gen = [zq + qi for qi in qs]
N1g, NXg = share1(N1o, gen), share1(NXo, gen)
N1f, NXf = share1(N1o, flat), share1(NXo, flat)
N2c = share1(N2o, flat)            # N_2 circle depends only on z = sum p
report("substituting p_i = z/4 + q_i keeps z = p1+..+p4", share1(zz, gen) == Zb)
P_rebuilt = 256*((N1g + NXg)*(N2c + NXf) - (N1f + NXf)*(N2c + NXg))


def to_ring(expr):
    return Rb.from_expr(sp.expand(expr))


Ck = {m: sum(qi**m for qi in qs) for m in (2, 3, 4)}
P_page = (to_ring(P1)*Ck[2] + to_ring(P2)*Ck[2]**2 + to_ring(P3)*Ck[3] + to_ring(P4)*Ck[4])
report("step 4: P rebuilt from the 8x8 traces equals P_1 A2 + P_2 A2^2 + P_3 A3 + P_4 A4 with the page's P_0..P_4",
       P_rebuilt == P_page)
report("step 4: P_0 has positive integer coefficients (P_0 > 0)",
       all(co > 0 and co.is_integer for co in sp.Poly(P0, c, z).coeffs()))
report("step 4: 7c^4 - 2c^3 + 2c + 1 = 7c^4 + 2c(1-c^2) + 1", sp.expand(Kc - (7*c**4 + 2*c*(1 - c**2) + 1)) == 0)
elapsed()

# ---------------------------------------------------------------------------
# Step 2 of this script: Psharp, its factor, Lemma 3
# ---------------------------------------------------------------------------
print("Psharp and the identities of steps 5-6 and Theorem E'")
Psharp = sp.expand(P1*(12*P2 + 7*P4) - P3**2)
qt, rm = sp.div(sp.Poly(Psharp, c, z), sp.Poly(sp.expand(eps**3), c, z))
P0s_poly = qt
P0s = qt.as_expr()
_, rm2 = sp.div(P0s_poly, sp.Poly(eps, c, z))
report("Psharp = (1-c)^3 Psharp_0 with Psharp_0 a polynomial", rm.is_zero)
report("Psharp_0 is not divisible by (1-c) again", not rm2.is_zero)
report("Psharp_0 has integer coefficients", all(co.is_integer for co in P0s_poly.coeffs()))
report("Psharp_0 has degree 21 in c and 8 in z",
       sp.Poly(P0s, c).degree() == 21 and sp.Poly(P0s, z).degree() == 8)
report("24(7c^4-2c^3+2c+1) + 56c^2(1-c)(3c+1) = 8(8c^3+7c^2+6c+3)",
       sp.expand(24*Kc + 56*c**2*eps*(3*c + 1) - 8*G) == 0)
report("12 P_2 + 7 P_4 = 16 (1-c)^2 G P_0 and 6 P_2 + (7/2) P_4 = 8 (1-c)^2 G P_0",
       sp.expand(12*P2 + 7*P4 - 16*eps**2*G*P0) == 0
       and sp.expand(6*P2 + sp.Rational(7, 2)*P4 - 8*eps**2*G*P0) == 0)
# Lemma 3 (generic symbols for the coefficients)
gP1, gP2, gP3, gP4, w = sp.symbols("gP1 gP2 gP3 gP4 w")
fam = [sp.Rational(3, 2)*w, -w/2, -w/2, -w/2]
A2f, A3f, A4f = (sum(x**m for x in fam) for m in (2, 3, 4))
report("Lemma 3: on (3w/2,-w/2,-w/2,-w/2) A2 = 3w^2, A3 = 3w^3, A4 = 21w^4/4, Lemmas 1 and 2 hold with equality",
       sp.expand(A2f - 3*w**2) == 0 and sp.expand(A3f - 3*w**3) == 0 and sp.expand(A4f - sp.Rational(21, 4)*w**4) == 0
       and sp.expand(A3f**2 - A2f*(A4f - A2f**2/4)) == 0 and sp.expand(A3f**2 - A2f**3/3) == 0)
Pgen = gP1*A2f + gP2*A2f**2 + gP3*A3f + gP4*A4f
brk = gP1 + gP3*w + (3*gP2 + sp.Rational(7, 4)*gP4)*w**2
wst = -gP3/(6*gP2 + sp.Rational(7, 2)*gP4)
report("Lemma 3: P = 3w^2 [P_1 + P_3 w + (3P_2 + 7P_4/4) w^2]; at w* the bracket is Psharp/(12P_2+7P_4)",
       sp.expand(Pgen - 3*w**2*brk) == 0
       and sp.simplify(brk.subs(w, wst) - (gP1*(12*gP2 + 7*gP4) - gP3**2)/(12*gP2 + 7*gP4)) == 0)
report("the family's weights z/4 + (3w/2, -w/2, -w/2, -w/2) are >= 0 iff -z/6 <= w <= z/2 (end points)",
       sp.solve(z/4 + sp.Rational(3, 2)*w, w) == [-z/6] and sp.solve(z/4 - w/2, w) == [z/2])
elapsed()

# ---------------------------------------------------------------------------
# exact helpers for Bernstein coefficients
# ---------------------------------------------------------------------------


def coeffs_c(expr):
    """Ascending integer/rational coefficient list in c."""
    p = sp.Poly(sp.expand(expr), c)
    out = [Fr(0)]*(p.degree() + 1)
    for (k,), co in p.terms():
        co = sp.Rational(co)
        out[k] = Fr(int(co.p), int(co.q))
    return out


def taylor(cf, a, h):
    """Coefficients of f(a + h s) in s, f given by ascending coefficients."""
    n = len(cf) - 1
    out = [Fr(0)]*(n + 1)
    for k, ck in enumerate(cf):
        if ck == 0:
            continue
        for j in range(k + 1):
            out[j] += ck*comb(k, j)*a**(k - j)*h**j
    return out


def power_to_bern(p):
    n = len(p) - 1
    return [sum((Fr(comb(i, j), comb(n, j))*p[j] for j in range(i + 1)), Fr(0)) for i in range(n + 1)]


def bern1(cf, a, b):
    """Bernstein coefficients (degree = len(cf)-1) of a polynomial on [a, b]."""
    return power_to_bern(taylor(cf, Fr(a), Fr(b) - Fr(a)))


def ev(cf, x):
    acc = Fr(0)
    for co in reversed(cf):
        acc = acc*x + co
    return acc


# Psharp_0 as a dict (i, j) -> integer, i = power of c, j = power of z
PS = {}
for (i, j), co in sp.Poly(P0s, c, z).terms():
    PS[(i, j)] = int(co)
DEG_C, DEG_Z = 21, 8
zcoef = [[Fr(PS.get((i, j), 0)) for i in range(DEG_C + 1)] for j in range(DEG_Z + 1)]  # zcoef[j] = coeffs in c


def P0s_at(cv, zv):
    return sum(ev(zcoef[j], cv)*zv**j for j in range(DEG_Z + 1))


# ---------------------------------------------------------------------------
# Step 7 (a): the z^8 coefficient and c_sharp
# ---------------------------------------------------------------------------
print("Step 7 (a): the z^8 coefficient and c_sharp")
z8 = sp.Poly(P0s, z).coeff_monomial(z**8)
report("z^8 coefficient of Psharp_0 = 64 c^8 l(c) with l as printed", sp.expand(z8 - 64*c**8*ELL) == 0)
report("P_0 has z^3 coefficient c^4 (3c+1)^2", sp.expand(sp.Poly(P0, z).coeff_monomial(z**3) - c**4*(3*c + 1)**2) == 0)
report("4 l = (8c^3+7c^2+6c+3)(3c+1)^2 L_1 - (1-c) L_3^2 (L_1, L_3 the leading brackets of P_1/eps, P_3/(4c^2 eps^2))",
       sp.expand(4*ELL - (G*(3*c + 1)**2*L1 - (1 - c)*L3**2)) == 0)
lc = coeffs_c(ELL)
nz = [x for x in reversed(lc) if x != 0]
changes = sum(1 for a_, b_ in zip(nz, nz[1:]) if a_*b_ < 0)
report("the coefficients of l change sign exactly once and l(0) = -1", changes == 1 and lc[0] == -1)
lv_lo, lv_hi = ev(lc, C_LO), ev(lc, C_HI)
print("    l(969513663/10^10) = %.3e, l(969513664/10^10) = %.3e" % (float(lv_lo), float(lv_hi)))
report("l(969513663/10^10) < 0 < l(969513664/10^10), so 0.0969513663 < c_sharp < 0.0969513664",
       lv_lo < 0 < lv_hi)

# ---------------------------------------------------------------------------
# Step 7 (b): z^0 .. z^7 coefficients positive on (0, 1]
# ---------------------------------------------------------------------------
print("Step 7 (b): the coefficients of z^0 .. z^7")
M_K = [4, 2, 0, 2, 4, 4, 6, 8]
ok_m = True
ok_b = True
for k in range(8):
    cf = zcoef[k]
    m = next(i for i, x in enumerate(cf) if x != 0)
    if m != M_K[k]:
        ok_m = False
    f = cf[m:]
    while f and f[-1] == 0:
        f.pop()
    B = bern1(f, 0, 1)
    mn = min(B)
    if mn <= 0:
        ok_b = False
    print("    z^%d: c^%d * f_%d, deg f = %d, min Bernstein coefficient on [0,1] = %s (%.6g)"
          % (k, m, k, len(f) - 1, mn, float(mn)))
report("lowest powers of c in the coefficients of z^0..z^7 are 4,2,0,2,4,4,6,8", ok_m)
report("each f_k has all Bernstein coefficients on [0,1] positive, so the z^0..z^7 coefficients are > 0 on (0,1]", ok_b)
report("coefficient of z^2 at c = 0 is 24576", zcoef[2][0] == 24576)
elapsed()

# ---------------------------------------------------------------------------
# Step 7 (c): five boxes, z in [4, 250]
# ---------------------------------------------------------------------------
print("Step 7 (c): box certificate for z in [4, 250]")
PAGE_BOX = [393216, 516586, 805206, 3267481, 241557558]
boxes = [(Fr(0), Fr(1, 16)), (Fr(1, 16), Fr(1, 8)), (Fr(1, 8), Fr(1, 4)), (Fr(1, 4), Fr(1, 2)), (Fr(1, 2), Fr(1))]
ZA, ZH = Fr(4), Fr(246)
for (ca_, cb_), pv in zip(boxes, PAGE_BOX):
    # rows: z-power j -> coefficients in s after c = ca + (cb-ca) s
    rows = [taylor(zcoef[j], ca_, cb_ - ca_) for j in range(DEG_Z + 1)]
    # now shift z = 4 + 246 t: coefficient of s^i t^l
    mat = [[Fr(0)]*(DEG_Z + 1) for _ in range(DEG_C + 1)]
    for i in range(DEG_C + 1):
        col = [rows[j][i] for j in range(DEG_Z + 1)]
        tcol = taylor(col, ZA, ZH)
        for l in range(DEG_Z + 1):
            mat[i][l] = tcol[l]
    # Bernstein in s (per column), then in t (per row)
    b1 = [[Fr(0)]*(DEG_Z + 1) for _ in range(DEG_C + 1)]
    for l in range(DEG_Z + 1):
        bc = power_to_bern([mat[i][l] for i in range(DEG_C + 1)])
        for i in range(DEG_C + 1):
            b1[i][l] = bc[i]
    mn = min(min(power_to_bern(b1[i])) for i in range(DEG_C + 1))
    print("    c in [%s, %s]: min Bernstein coefficient (degrees 21, 8) = %s ~ %.10g (page: %d)"
          % (ca_, cb_, mn, float(mn), pv))
    report("box c in [%s, %s], z in [4, 250]: all Bernstein coefficients > 0, minimum is %d to the nearest integer"
           % (ca_, cb_, pv), mn > 0 and abs(mn - pv) <= Fr(1, 2))
elapsed()

# ---------------------------------------------------------------------------
# Feasibility of w* (Theorem E')
# ---------------------------------------------------------------------------
print("Theorem E': feasibility of w*")
Uf = sp.expand(z*G*P0 - 3*P3/(4*eps**2))
Vf = sp.expand(z*G*P0 + P3/(4*eps**2))
report("P_3/(4 eps^2) = c^2 * (printed P_3/(4 c^2 eps^2)), so U and V are integer polynomials",
       all(co.is_integer for co in sp.Poly(Uf, c, z).coeffs()) and all(co.is_integer for co in sp.Poly(Vf, c, z).coeffs()))
Dden = 6*P2 + sp.Rational(7, 2)*P4
wstar = -P3/Dden
report("(z/2 - w*)(6P_2 + 7P_4/2) = 4 eps^2 V and (w* + z/6)(6P_2 + 7P_4/2) = (4/3) eps^2 U",
       sp.expand((z/2)*Dden + P3 - 4*eps**2*Vf) == 0 and sp.expand((z/6)*Dden - P3 - sp.Rational(4, 3)*eps**2*Uf) == 0)
for nm, f in (("U (w* >= -z/6)", Uf), ("V (w* <= z/2)", Vf)):
    pz = sp.Poly(sp.expand(f.subs(z, z + 4)), z)
    mins = []
    ok_all = True
    for k in range(pz.degree() + 1):
        ck = pz.coeff_monomial(z**k)
        if ck == 0:
            mins.append(None)
            continue
        B = bern1(coeffs_c(ck), 0, C_HI)
        mins.append(min(B))
        if min(B) < 0 or (k == 0 and min(B) <= 0):
            ok_all = False
    print("    %s: min Bernstein coefficient per power of (z-4) on [0, 969513664/10^10]: %s"
          % (nm, ", ".join("-" if x is None else "%.6g" % float(x) for x in mins)))
    report("%s: all Bernstein coefficients >= 0, those of (z-4)^0 > 0" % nm, ok_all)
elapsed()

# ---------------------------------------------------------------------------
# Exact two-beat runs
# ---------------------------------------------------------------------------
print("Exact two-beat runs (8x8 matrices in the Dv-scaled form; support = 4 cells of share 1, 1 cell of share 2)")


def hat_mul(X, Y, p):
    n = len(p)
    return [[sum(X[i][k]*p[k]*Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def half_coord(M, cv):
    """c M + (1-c) diag M in the coordinate frame (scaled form)."""
    n = len(M)
    return [[cv*M[i][j] + ((1 - cv)*M[i][i] if i == j else 0) for j in range(n)] for i in range(n)]


def half_lemma20(M, cv, p):
    """Fact 3: c M + (1-c)((1/4) Tr A Pi_1 + D) (scaled form; cells 0..3 share 1, cell 4 share 2)."""
    trA = sum(p[i]*M[i][i] for i in range(4))
    out = [[cv*M[i][j] for j in range(5)] for i in range(5)]
    for i in range(4):
        out[i][i] += (1 - cv)*(trA/4)/p[i]
    out[4][4] += (1 - cv)*M[4][4]
    return out


def ratio(M, p):
    return sum(p[i]*M[i][i] for i in range(4))/(p[4]*M[4][4])


def two_beats(cv, p, first):
    J = [[Fr(1)]*5 for _ in range(5)]
    Sa = half_coord(J, cv) if first == "coord" else half_lemma20(J, cv, p)
    r1 = hat_mul(Sa, Sa, p)
    Sb = half_lemma20(r1, cv, p)
    return ratio(hat_mul(Sb, Sb, p), p)


def closed_form(cv, zv, wts):
    """Step-2/3 closed form (N1 + Nx)/(N2 + Nx) for hat weights wts of share 1, share 2 in one cell."""
    A = {m: sum(Fr(x)**m for x in wts) for m in (2, 3, 4)}
    cc = cv
    e = 1 - cc
    zz_ = zv
    TA_ = (1 - cc**2)*A[2] + cc**2*zz_*(zz_ + 1)
    TA2_ = (cc**4*zz_**4 + 4*cc**3*e*zz_**2*A[2] + 4*cc**2*e**2*zz_*A[3] + 2*cc**2*e**2*A[2]**2
            + e**3*(3*cc + 1)*A[4] + 2*cc**2*(cc**2*zz_**3 + 2*cc*e*zz_*A[2] + e**2*A[3]) + cc**4*zz_**2)
    TD2_ = (cc**4 + 4*cc**3*e + 4*cc**2*e**2 + 2*cc**2*e**2 + e**3*(3*cc + 1)
            + 2*cc**2*zz_*(cc**2 + 2*cc*e + e**2) + cc**4*zz_**2)
    BB2_ = cc**2*(e**2*(A[3] + zz_) + 2*e**2*A[2] + 2*cc*e*(A[2] + zz_)*(1 + zz_) + cc**2*zz_*(1 + zz_)**2)
    n1 = cc**2*TA2_ + Fr(1, 4)*(1 - cc**2)*TA_**2
    nx = cc**2*BB2_
    return (n1 + nx)/(TD2_ + nx), n1 + nx, TD2_ + nx


PS_expr = {nm: sp.lambdify((c, z), f, "sympy") for nm, f in (("P1", P1), ("P2", P2), ("P3", P3), ("P4", P4))}


def P_value(cv, zv, wts):
    q = [Fr(x) - Fr(zv)/4 for x in wts]
    A2_, A3_, A4_ = (sum(x**m for x in q) for m in (2, 3, 4))
    cs, zs = sp.Rational(cv.numerator, cv.denominator), sp.Rational(zv.numerator, zv.denominator)
    vals = [sp.Rational(PS_expr[k](cs, zs)) for k in ("P1", "P2", "P3", "P4")]
    vals = [Fr(int(x.p), int(x.q)) for x in vals]
    return vals[0]*A2_ + vals[1]*A2_**2 + vals[2]*A3_ + vals[3]*A4_, vals


def run(cv, wts, label):
    """wts: share-1 hat weights (rational); share 2 one cell of weight 1."""
    wts = [Fr(x) for x in wts]
    zv = sum(wts)
    p = wts + [Fr(1)]
    z2 = two_beats(cv, p, "coord")
    z2f = two_beats(cv, p, "lemma20")
    z2f_eq = two_beats(cv, [zv/4]*4 + [Fr(1)], "coord")
    cf_g, num_g, den_g = closed_form(cv, zv, wts)
    cf_f, num_f, den_f = closed_form(cv, zv, [zv/4]*4)
    Pv, _ = P_value(cv, zv, wts)
    d = z2 - z2f
    good = (z2 == cf_g and z2f == cf_f and z2f == z2f_eq and Pv == 256*(num_g*den_f - num_f*den_g))
    return d, z2f, Pv, good


mp.mp.dps = 50
# Example 1
d, z2f, Pv, good = run(Fr(1, 20), [255, 245, 250, 250], "Example 1")
print("    Example 1: z2 - z2flat = %s ~ %s, z2flat ~ %s"
      % (d, mp.nstr(mp.mpf(d.numerator)/d.denominator, 20), mp.nstr(mp.mpf(z2f.numerator)/z2f.denominator, 18)))
report("8x8 walk agrees with the closed form (N1+Nx)/(N2+Nx), with the flat run from equal weights, and "
       "256 * (cross difference) = P from P_1..P_4 (Example 1)", good)
report("Example 1: z2 - z2flat = -155263950196416525/92940997654076 ~ -1670.5647035800600024, "
       "z2flat ~ 29790243.1454636425",
       d == Fr(-155263950196416525, 92940997654076)
       and mp.nstr(mp.mpf(d.numerator)/d.denominator, 20) == "-1670.5647035800600024"
       and mp.nstr(mp.mpf(z2f.numerator)/z2f.denominator, 18) == "29790243.1454636425")
q_ex1 = [Fr(255 - 250), Fr(245 - 250), Fr(0), Fr(0)]
report("Example 1: Achk_3 = 0 and P_1 < 0 there",
       sum(x**3 for x in q_ex1) == 0 and P_value(Fr(1, 20), Fr(1000), [255, 245, 250, 250])[1][0] < 0)

# five points on the Lemma-3 family
TABLE = [(Fr(3, 50), 300, "27.19", "-11539.169065"), (Fr(3, 50), 285, "25.46", "-2791.192947"),
         (Fr(1, 20), 310, "28.70", "-18707.465384"), (Fr(9, 100), 700, "57.76", "-1034.995154"),
         (Fr(19, 200), 2500, "203.30", "-1607.517895")]
ok_tab = True
ws_expr = sp.lambdify((c, z), sp.cancel(wstar), "sympy")
for cv, zv, wpage, dpage in TABLE:
    zf = Fr(zv)
    ws = sp.Rational(ws_expr(sp.Rational(cv.numerator, cv.denominator), zv))
    ws = Fr(int(ws.p), int(ws.q))
    wts = [zf/4 + Fr(3, 2)*ws] + [zf/4 - ws/2]*3
    d, z2f, Pv, good = run(cv, wts, "table")
    Pvals = P_value(cv, zf, wts)[1]
    p1pos = Pvals[0] > 0
    psneg = P0s_at(cv, zf) < 0
    feas = -zf/6 <= ws <= zf/2
    wstr = "%.2f" % float(ws)
    dstr = mp.nstr(mp.mpf(d.numerator)/d.denominator, len(dpage) - 2)
    line_ok = good and p1pos and psneg and feas and wstr == wpage and dstr == dpage and d < 0
    ok_tab = ok_tab and line_ok
    print("    c = %s, z0 = %d: w* = %s (page %s), z2 - z2flat = %s (page %s), P_1 > 0: %s, Psharp_0 < 0: %s, "
          "feasible: %s" % (cv, zv, wstr, wpage, dstr, dpage, p1pos, psneg, feas))
report("five points on the Lemma-3 family: w* rational and feasible, P_1 > 0 > Psharp, differences as printed "
       "(exact runs agree with the closed form and with P)", ok_tab)

# three counterexamples beyond the threshold
CEX = [(Fr(1, 100), 43, 27, 4036), (Fr(1, 20), 20, 14, 988), (Fr(19, 200), 43, 32, 4921)]
cex_results = []
ok_cex = True
for cv, a_, b_, z0 in CEX:
    wts = [Fr(a_*a_), Fr(b_*b_), Fr(b_*b_), Fr(b_*b_)]
    zf = sum(wts)
    d, z2f, Pv, good = run(cv, wts, "cex")
    psv = P0s_at(cv, zf)
    cex_results.append((cv, a_, b_, d))
    print("    c = %s, v = (%d,%d,%d,%d | 1,0,0,0): z0 = %s, Psharp_0 = %.4e, P = %.4e, z2 - z2flat = %s"
          % (cv, a_, b_, b_, b_, zf, float(psv), float(Pv), mp.nstr(mp.mpf(d.numerator)/d.denominator, 15)))
    ok_cex = ok_cex and good and zf == z0 and psv < 0 and d < 0 and Pv < 0
report("three counterexamples (c = 1/100, 1/20, 19/200; z0 = 4036, 988, 4921): Psharp_0 < 0, exact two-beat "
       "difference < 0, consistent with the closed form and with P < 0", ok_cex)
elapsed()

# ---------------------------------------------------------------------------
# 50-digit cross-check with explicit frames
# ---------------------------------------------------------------------------
print("50-digit cross-check with explicit Lemma-20 frames on 8x8 matrices")


def equalize(A):
    """Orthogonal 4x4 Q (columns) with every diagonal entry of Q^T A Q equal to Tr A / 4."""
    n = A.rows
    Q = mp.eye(n)
    B = A.copy()
    m = sum(B[i, i] for i in range(n))/n
    for _ in range(n):
        dv = [B[i, i] - m for i in range(n)]
        hi = max(range(n), key=lambda i: dv[i])
        lo = min(range(n), key=lambda i: dv[i])
        if abs(dv[hi]) < mp.mpf(10)**-45 and abs(dv[lo]) < mp.mpf(10)**-45:
            break

        def f(t):
            return mp.cos(t)**2*B[hi, hi] + 2*mp.sin(t)*mp.cos(t)*B[hi, lo] + mp.sin(t)**2*B[lo, lo] - m
        t0, t1 = mp.mpf(0), mp.pi/2   # f(t0) >= 0 >= f(t1)
        for _ in range(220):
            tm = (t0 + t1)/2
            if f(tm) > 0:
                t0 = tm
            else:
                t1 = tm
        t = (t0 + t1)/2
        Rm = mp.eye(n)
        Rm[hi, hi] = mp.cos(t)
        Rm[lo, hi] = mp.sin(t)
        Rm[hi, lo] = -mp.sin(t)
        Rm[lo, lo] = mp.cos(t)
        Q = Q*Rm
        B = Rm.T*B*Rm
    return Q


def frame_for(rho):
    F = mp.zeros(8, 8)
    F[0:4, 0:4] = equalize(rho[0:4, 0:4])
    _, QD = mp.eigsy(rho[4:8, 4:8])
    F[4:8, 4:8] = QD
    return F


def beat(rho, F, cv):
    S = cv*rho
    for k in range(8):
        f = F[:, k]
        S += (1 - cv)*(f.T*rho*f)[0]*(f*f.T)
    return S*S


def zr(M):
    return sum(M[i, i] for i in range(4))/sum(M[i, i] for i in range(4, 8))


def frame_quality(rho, F):
    """Largest deviation from a Lemma-20 frame: unequal share-1 diagonal, off-diagonal share-2 entries."""
    T = F.T*rho*F
    m = sum(T[i, i] for i in range(4))/4
    dev = max(abs(T[i, i] - m) for i in range(4))
    off = max(abs(T[i, j]) for i in range(4, 8) for j in range(4, 8) if i != j)
    return max(dev, off)


ok_mp = True
cases = [(Fr(1, 20), [mp.sqrt(255), mp.sqrt(245), mp.sqrt(250), mp.sqrt(250)],
          Fr(-155263950196416525, 92940997654076))]
for cv, a_, b_, d in cex_results:
    cases.append((cv, [a_, b_, b_, b_], d))
for cv, amps, d_exact in cases:
    cm = mp.mpf(cv.numerator)/cv.denominator
    v = mp.matrix([mp.mpf(x) for x in amps] + [1, 0, 0, 0])
    rho0 = v*v.T
    rho1 = beat(rho0, mp.eye(8), cm)
    F1 = frame_for(rho1)
    rho2 = beat(rho1, F1, cm)
    F0f = frame_for(rho0)
    r1f = beat(rho0, F0f, cm)
    F1f = frame_for(r1f)
    r2f = beat(r1f, F1f, cm)
    dm = zr(rho2) - zr(r2f)
    de = mp.mpf(d_exact.numerator)/d_exact.denominator
    qual = max(frame_quality(rho1, F1), frame_quality(rho0, F0f), frame_quality(r1f, F1f))
    rel = abs(dm - de)/abs(de)
    print("    c = %s: z2 - z2flat (50 digits) = %s, relative difference to exact = %s, frame defect = %s"
          % (cv, mp.nstr(dm, 15), mp.nstr(rel, 3), mp.nstr(qual, 3)))
    ok_mp = ok_mp and rel < mp.mpf(10)**-30 and qual < mp.mpf(10)**-35
report("explicit frames reproduce the four exact differences to 30 digits (numerical cross-check, not exact)", ok_mp)
elapsed()

# ---------------------------------------------------------------------------
# Section 6: Proposition 1, Example 2, (iv) of J.5.16
# ---------------------------------------------------------------------------
print("Section 6: Proposition 1, Example 2, example (iv)")
I4 = sp.eye(4)


def fro2(M):
    return sum(x**2 for x in M)


def tl(M):
    return M - M.trace()/4*I4


def Q_of(M5):
    """Q(M) = |(A_M)_0|_F^2 - 3 |B_M|_F^2 for a 5x5 matrix (share 1 = cells 0..3, share 2 = cell 4)."""
    return fro2(tl(M5[0:4, 0:4])) - 3*fro2(M5[0:4, 4])


def z_of(M5):
    return M5[0:4, 0:4].trace()/M5[4, 4]


rs = sp.symbols("R0:9")
Rm = sp.Matrix([[rs[0], rs[1], rs[2], rs[3]], [rs[1], rs[4], rs[5], rs[6]], [rs[2], rs[5], rs[7], rs[8]],
                [rs[3], rs[6], rs[8], -(rs[0] + rs[4] + rs[7])]])
wv, xv = sp.symbols("w x")
e1 = sp.Matrix([1, 0, 0, 0])
Te = 4*e1*e1.T - I4
Y = wv*I4 + xv*Te + Rm
beta = 2*xv*e1
M5 = sp.zeros(5, 5)
M5[0:4, 0:4] = Y
M5[0:4, 4] = beta
M5[4, 0:4] = beta.T
M5[4, 4] = 1
M5sq = M5*M5
qv = (e1.T*Rm*e1)[0]
Re = Rm*e1
nR2 = fro2(Rm)
Re2 = fro2(Re)
R3 = Rm*Rm*Rm
QM = sp.expand(Q_of(M5))
QM2 = sp.expand(Q_of(M5sq))
prop1a = sp.expand(QM - (8*xv*qv + nR2))
prop1b = sp.expand(QM2 - (12*xv**2*(wv - 1)*(3*wv + 1 + 6*xv) + qv*(32*wv**2*xv + (88*wv - 24)*xv**2 + 24*xv**3)
                          + nR2*(4*wv**2 - 12*wv*xv - 2*xv**2) + Re2*(48*wv*xv + 12*xv**2) + 16*xv**2*qv**2
                          + (4*wv - 4*xv)*R3.trace() + 16*xv*(e1.T*R3*e1)[0] - 4*xv*qv*nR2
                          + (Rm**4).trace() - nR2**2/4))
report("Proposition 1: Q(M) = 8 x q + |R|^2 (symbolic, R a general traceless symmetric matrix)", prop1a == 0)
report("Proposition 1: the expansion of Q(M^2) (symbolic)", prop1b == 0)
Pperp = I4 - e1*e1.T
rvec = Pperp*Rm*e1
Rperp = Pperp*Rm*Pperp + qv/3*Pperp
O3 = ((4 - 4*xv)*R3.trace() + 16*xv*(e1.T*R3*e1)[0] - 4*xv*qv*nR2 + (Rm**4).trace() - nR2**2/4)
w1form = sp.expand(QM2.subs(wv, 1) - ((2 + 3*xv)*(2 + xv)*QM.subs(wv, 1)
                                      + xv*(sp.Rational(64, 3)*(1 + xv)*qv**2 + (8 + 2*xv)*fro2(rvec)
                                            - 5*(4 + xv)*fro2(Rperp)) + O3))
report("Proposition 1 at w = 1 in the three components; |R|^2 = 4q^2/3 + 2|r|^2 + |R_perp|^2, |Re|^2 = q^2 + |r|^2",
       w1form == 0 and sp.expand(nR2 - (sp.Rational(4, 3)*qv**2 + 2*fro2(rvec) + fro2(Rperp))) == 0
       and sp.expand(Re2 - (qv**2 + fro2(rvec))) == 0 and sp.expand(Rperp.trace()) == 0)

# Example 2
Rt = sp.Rational
Yx = sp.diag(Rt(169, 100), Rt(101, 100), Rt(53, 100), Rt(77, 100))
bx = sp.Matrix([Rt(1, 2), 0, 0, 0])
Mx = sp.zeros(5, 5)
Mx[0:4, 0:4] = Yx
Mx[0:4, 4] = bx
Mx[4, 0:4] = bx.T
Mx[4, 4] = 1
lam = sp.symbols("lam")
cp = sp.expand((Mx - lam*sp.eye(5)).det())
cp_page = sp.expand(-(lam - Rt(101, 100))*(lam - Rt(53, 100))*(lam - Rt(77, 100))
                    * (lam**2 - Rt(269, 100)*lam + Rt(144, 100)))
report("Example 2: eigenvalues 101/100, 53/100, 77/100, (269 +- sqrt 14761)/200; the smallest is 53/100 > 0",
       cp == cp_page and (Rt(269, 100))**2 - 4*Rt(144, 100) == Rt(14761, 10000) and 163**2 > 14761)
xx = Rt(1, 4)
Rx = tl(Yx) - xx*Te
qx = Rx[0, 0]
rx = Pperp*Rx*e1
Rpx = Pperp*Rx*Pperp + qx/3*Pperp
report("Example 2: w = 1, x = 1/4, q = -3/50, r = 0, R_perp = diag(0, 6/25, -6/25, 0)",
       Yx.trace()/4 == 1 and qx == Rt(-3, 50) and rx == sp.zeros(4, 1)
       and Rpx == sp.diag(0, Rt(6, 25), Rt(-6, 25), 0))
Mx2 = Mx*Mx
report("Example 2: z(M) = 4, Q(M) = 0, z(M^2) = 4, Q(M^2) = -436077/781250; second-order term = -0.612",
       z_of(Mx) == 4 and Q_of(Mx) == 0 and z_of(Mx2) == 4 and Q_of(Mx2) == Rt(-436077, 781250)
       and -5*xx*(4 + xx)*fro2(Rpx) == Rt(-612, 1000))


def lemma20_half(M, cc):
    out = cc*M
    trA = M[0:4, 0:4].trace()
    for i in range(4):
        out[i, i] += (1 - cc)*trA/4
    out[4, 4] += (1 - cc)*M[4, 4]
    return out


Snext = lemma20_half(Mx2, c)
znext = sp.simplify(z_of(Snext*Snext) - 4)
target = -13954464*c**2/(625*(72361*c**2 + 62500))
vals = [znext.subs(c, Rt(1, 20)), znext.subs(c, Rt(1, 2)), znext.subs(c, Rt(9, 10))]
report("Example 2: next beat in a Lemma-20 frame gives z - 4 = -13954464 c^2/(625(72361 c^2 + 62500)); "
       "~ -8.905e-4, -0.06926, -0.1493 at c = 1/20, 1/2, 9/10",
       sp.simplify(znext - target) == 0
       and ["%.4g" % float(x) for x in vals] == ["-0.0008905", "-0.06926", "-0.1493"])

# (iv) of J.5.16
Aiv = sp.eye(4)
Aiv[2, 3] = Aiv[3, 2] = 1
biv = sp.Matrix([2, 0, 1, 1])/3
riv = sp.zeros(5, 5)
riv[0:4, 0:4] = Aiv
riv[0:4, 4] = biv
riv[4, 0:4] = biv.T
riv[4, 4] = 1
Siv = c*riv + (1 - c)*sp.diag(*[riv[i, i] for i in range(5)])
Siv2 = (Siv*Siv).applyfunc(sp.expand)
zfr = sp.simplify(z_of(lemma20_half(Siv2, c)*lemma20_half(Siv2, c)))
report("(iv): z(rho) = 4, Q(rho) = 0, Q(S) = 0, Q(S^2) = (4/9) c^3 (c-4), and the next Lemma-20 beat gives "
       "z/4 - 1 = -c^5(4-c)/(2c^6+8c^5+28c^4+12c^2+9) (the closed form of J.5.16)",
       z_of(riv) == 4 and Q_of(riv) == 0 and sp.expand(Q_of(Siv)) == 0
       and sp.expand(Q_of(Siv2) - Rt(4, 9)*c**3*(c - 4)) == 0
       and sp.simplify(zfr/4 - 1 + c**5*(4 - c)/(2*c**6 + 8*c**5 + 28*c**4 + 12*c**2 + 9)) == 0)
# coordinates of S at c = 1/2 (e = beta/|beta|, beta = B_S u with u the share-2 cell)
Sh = Siv.subs(c, Rt(1, 2))
bS = Sh[0:4, 4]
xS = sp.sqrt(fro2(bS))/2
eS = bS/sp.sqrt(fro2(bS))
TeS = 4*eS*eS.T - I4
RS = tl(Sh[0:4, 0:4]) - xS*TeS
qS = sp.simplify((eS.T*RS*eS)[0])
PpS = I4 - eS*eS.T
rS2 = sp.simplify(fro2(PpS*RS*eS))
RpS2 = sp.simplify(fro2(PpS*RS*PpS + qS/3*PpS))
report("(iv) at c = 1/2: w = 1, x = sqrt6/12, q = 1/6 - sqrt6/4, |r|^2 = 1/18, |R_perp|^2 = 19/54",
       Sh[0:4, 0:4].trace()/4 == 1 and sp.simplify(xS - sp.sqrt(6)/12) == 0
       and sp.simplify(qS - (Rt(1, 6) - sp.sqrt(6)/4)) == 0 and rS2 == Rt(1, 18) and RpS2 == Rt(19, 54))
elapsed()

# ---------------------------------------------------------------------------
# NUM statements replayed
# ---------------------------------------------------------------------------
print("Threshold values marked NUM on the page, replayed exactly")


def zsharp_bracket(cv, lo, hi, tol):
    """Bisection with exact values; Psharp_0(cv, .) > 0 on [0, z#) and < 0 beyond (by 7(a)(b), cv < c#)."""
    assert P0s_at(cv, lo) > 0 > P0s_at(cv, hi)
    while hi - lo > tol:
        mid = (lo + hi)/2
        if P0s_at(cv, mid) > 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


ok_z = True
for cv, page in ((Fr(1, 100), "1578.13"), (Fr(1, 20), "299.11"), (Fr(19, 200), "1819.35")):
    lo, hi = zsharp_bracket(cv, Fr(250), Fr(10**4), Fr(1, 10**6))
    s_lo, s_hi = "%.2f" % float(lo), "%.2f" % float(hi)
    print("    z_sharp(%s) in [%.6f, %.6f] (page ~%s)" % (cv, float(lo), float(hi), page))
    ok_z = ok_z and s_lo == page and s_hi == page
report("z_sharp(1/100), z_sharp(1/20), z_sharp(19/200) round to 1578.13, 299.11, 1819.35", ok_z)
neg_lo = [k for k in range(1, 970) if P0s_at(Fr(k, 10**4), Fr(2794, 10)) < 0]
neg_hi = [k for k in range(1, 970) if P0s_at(Fr(k, 10**4), Fr(2795, 10)) < 0]
print("    grid c = k/10^4, k = 1..969: negatives at z0 = 279.4: %d; at z0 = 279.5: k = %s..%s"
      % (len(neg_lo), neg_hi[0] if neg_hi else "-", neg_hi[-1] if neg_hi else "-"))
report("grid statement: no negative value at z0 = 279.4 (hence none for z0 <= 279.4); at z0 = 279.5 the negative "
       "values are exactly c = 0.0615 .. 0.0630", not neg_lo and neg_hi == list(range(615, 631)))
lo, hi = zsharp_bracket(Fr(622, 10**4), Fr(250), Fr(400), Fr(1, 10**6))
print("    z_sharp(0.0622) in [%.6f, %.6f] (page: minimum ~279.41 near c ~ 0.0622)" % (float(lo), float(hi)))
report("z_sharp(0.0622) rounds to 279.41", "%.2f" % float(lo) == "279.41" and "%.2f" % float(hi) == "279.41")
elapsed()

print()
if N_FAILED == 0:
    print("ALL CHECKS PASSED (%d checks): Theorem E and Theorem E' of J.5.21 -- the step-2 and step-4 polynomials "
          "from the 8x8 definition, the c_sharp bracket, the sign certificates for the z^0..z^8 coefficients, the "
          "five box certificates on z in [4, 250], the feasibility certificate for w*, Example 1, the five-point "
          "table and three exact counterexamples (steps 1, 3, 5 and the logic of Theorem E' are paper arguments)."
          % N_CHECKS)
    sys.exit(0)
print("CHECKS FAILED: %d of %d" % (N_FAILED, N_CHECKS))
sys.exit(1)
