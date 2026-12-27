#!/usr/bin/env python3
"""Second reader: independent rigorous check of the three inequalities of Lemma 6
(Section 12.3 of the note tribonacci-pair-block-bulk-gaps.md), written from the
definitions in the note only.  The constants called sigma, K and K' here are c_2,
Gamma and Gamma' in the note.

Everything is ball arithmetic (python-flint arb/acb).

Differences from a direct transcription of the note's proof:
  * the letters' first-order data omega, z are derived by hand (closed form) and
    then compared with the matrix definition G = M(0)^{-1} M'(0);
  * (iii) is evaluated from the full Taylor series of the block matrices in x,
    truncated at degree DEG, with a rigorous bound of the tail in the weighted
    l^1 norm  ||P||_R = sum_k |P_k| R^k   (a Banach algebra norm);
  * suprema over all levels n >= N0 are taken level by level up to N0+TAILN and
    closed with an exact eigenvector bound.

No arguments.
"""
import sys
from fractions import Fraction as Q
from flint import arb, acb, arb_poly, fmpq, ctx

ctx.prec = 640
DEG = 190          # degree of the Taylor polynomials
TAILN = 60


def rat(q):
    q = Q(q)
    return arb(fmpq(q.numerator, q.denominator))


def up(x):
    """an upper bound (exact arb) of a ball"""
    return x.upper()


def lo(x):
    return x.lower()


def show(x, d=8):
    return x.str(d, radius=False)


ONE, ZERO = arb(1), arb(0)
PI = arb.pi()


# ---------------------------------------------------------------- beta, lambda
def tribonacci_root():
    f = lambda t: ((t - 1) * t - 1) * t - 1
    a, b = Q(18, 10), Q(19, 10)
    for _ in range(700):
        m = (a + b) / 2
        if f(m) < 0:
            a = m
        else:
            b = m
    assert f(a) < 0 <= f(b)
    # f is increasing on [1.8, 1.9] (f' = 3t^2-2t-1 > 0), so the root is in [a, b]
    lo_, hi_ = rat(a), rat(b)
    return lo_.union(hi_)


BETA = tribonacci_root()
BI = 1 / BETA
assert (((BETA - 1) * BETA - 1) * BETA - 1).contains(0)
FREQ = (BI, BI**2, BI**3)                         # frequencies of A, B, C
# x^3-x^2-x-1 = (x-beta)(x^2+(beta-1)x+1/beta)
disc = 4 * BI - (BETA - 1) ** 2
assert disc > 0
LAM = acb(-(BETA - 1) / 2, disc.sqrt() / 2)
assert abs(LAM**3 - LAM**2 - LAM - 1).contains(0)
assert (abs(LAM) - BI.sqrt()).contains(0)
RT = BI.sqrt()                                    # |lambda| = beta^{-1/2}

LEFT = (1 / LAM, 1 / LAM**2, 1 / LAM**3)          # left eigenvector of S for lambda
RIGHT = (LAM, (LAM + 1) / LAM, acb(1))            # right eigenvector of S for lambda
# check both eigenvector relations with S = [[1,1,0],[1,0,1],[1,0,0]]
SM = ((1, 1, 0), (1, 0, 1), (1, 0, 0))
for j in range(3):
    assert abs(sum(LEFT[i] * SM[i][j] for i in range(3)) - LAM * LEFT[j]).contains(0)
    assert abs(sum(SM[j][i] * RIGHT[i] for i in range(3)) - LAM * RIGHT[j]).contains(0)
LR = sum(LEFT[i] * RIGHT[i] for i in range(3))


def contracting_constants(v0):
    """v0 (3 arbs) with  FREQ . v0 = 0.  Then |(S^n v0)_U| <= c_U beta^{-n/2}."""
    assert sum(FREQ[i] * v0[i] for i in range(3)).contains(0)
    pair = abs(sum(LEFT[i] * v0[i] for i in range(3))) / abs(LR)
    return [up(2 * abs(RIGHT[u]) * pair) for u in range(3)]


def lengths(n):
    a = b = c = 1
    for _ in range(n):
        a, b, c = a + b, a + c, a
    return a, b, c


# ----------------------------------------------------------------------- data
GAPS = {
    "G1": dict(lab=(-1, 2, 1), p=(Q("2.195"), Q("-0.628"), Q("0.804"), Q("-1.220")),
               w=Q(1, 100), N0=21, c1=Q(4), sig=Q("0.0032"),
               tab={0: (0.029570, 0.002161, 0.018431, 0.001047),
                    1: (0.029570, 0.002994, 0.026970, 0.001643),
                    -1: (0.029570, 0.002990, 0.026932, 0.001639)}),
    "G2": dict(lab=(1, -1, 1), p=(Q("0.7816"), Q("-1.623"), Q("0.283"), Q("2.248")),
               w=Q(1, 50), N0=19, c1=Q(3, 2), sig=Q("0.028"),
               tab={0: (0.094879, 0.023159, 0.076689, 0.010551),
                    1: (0.094879, 0.026432, 0.087750, 0.012554),
                    -1: (0.094879, 0.026448, 0.087801, 0.012554)}),
}


# --------------------------------------------------------- 2x2 helpers (4-tuples)
def mm(P, R):
    a, b, c, d = P
    e, f, g, h = R
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def opnorm(P):
    """|P| = |rotation part| + |reflection part|  (exact formula for real 2x2)"""
    a, b, c, d = P
    al = ((a + d) ** 2 + (c - b) ** 2).sqrt()
    be = ((a - d) ** 2 + (b + c) ** 2).sqrt()
    return (al + be) / 2


# ------------------------------------------------------------ letters as series
class Curve:
    def __init__(self, gap, kappa):
        g = GAPS[gap]
        self.g, self.name, self.kappa = g, gap, kappa
        a, b, c = g["lab"]
        self.nu = a * FREQ[0] + b * FREQ[1] + c * FREQ[2]
        self.th = PI * (1 - self.nu)
        self.c, self.s = self.th.cos(), self.th.sin()
        assert self.s > 0
        p = list(g["p"])
        p[0] += kappa * g["w"]
        self.p = p
        # E(x) = 2c + p0 x + p1 x^2 + ...
        self.Epoly = arb_poly([2 * self.c] + [rat(q) for q in p])

    def letters(self, deg):
        """Taylor polynomials (degree deg) of F^{-1} M_a F, a = A, B, C:
           [[ (E-c)/t , -s/t ], [ (t - c(E-c)/t)/s , c/t ]]"""
        c, s = self.c, self.s
        Ec = self.Epoly - arb_poly([c])
        out = []
        for a in range(3):
            if a == 0:
                t = arb_poly([1, -2, 1])
                ti = arb_poly([k + 1 for k in range(deg + 1)])
            elif a == 1:
                t = arb_poly([1, -1])
                ti = arb_poly([1] * (deg + 1))
            else:
                t = arb_poly([1])
                ti = arb_poly([1])
            Et = trunc(Ec * ti, deg)
            out.append((Et, arb_poly([-s]) * ti, (t - arb_poly([c]) * Et) * (1 / s), arb_poly([c]) * ti))
        return out

    def letter_l1(self, R):
        """upper bounds of ||M_a||_R (sum over k of |M_{a,k}| R^k, op norm):
        |M_a(0)| = 1 (rotation) plus the entrywise l^1 norms of the rest"""
        c, s = abs(self.c), self.s
        E1 = sum(abs(rat(q)) * R ** (j + 1) for j, q in enumerate(self.p))    # ||E-E0||
        res = []
        for a in range(3):
            if a == 0:
                q = 1 / (1 - R) ** 2 - 1
                dt = 2 * R + R**2
            elif a == 1:
                q = 1 / (1 - R) - 1
                dt = R
            else:
                q = ZERO
                dt = ZERO
            # (E-c)/t - c = (E-E0)/t + c(1/t-1)
            e11 = E1 * (1 + q) + c * q
            e12 = s * q
            e21 = (dt + c * e11) / s
            e22 = c * q
            res.append(up(1 + e11 + e12 + e21 + e22))
        return res


def trunc(P, deg):
    if P.degree() <= deg:
        return P
    return arb_poly(P.coeffs()[: deg + 1])


def mmt(P, R, deg):
    a, b, c, d = P
    e, f, g, h = R
    return (trunc(a * e + b * g, deg), trunc(a * f + b * h, deg),
            trunc(c * e + d * g, deg), trunc(c * f + d * h, deg))


def coeff(P, k):
    return P[k] if k <= P.degree() else ZERO


# ----------------------------------------------------------------- the checks
def constants(cv):
    """all quantities of steps 1-5 of the proof, from the definitions"""
    g = cv.g
    N0, c1, sig = g["N0"], rat(g["c1"]), rat(g["sig"])
    nu, c, s = cv.nu, cv.c, cv.s
    lab = g["lab"]

    # step 1: Delta
    d0 = [nu - lab[i] for i in range(3)]
    CD = contracting_constants(d0)
    # level by level sup, closed by the eigenvector bound
    m = list(lab)
    L = [1, 1, 1]
    true_sup = ZERO
    for n in range(N0 + TAILN + 1):
        if n >= N0:
            for i in range(3):
                v = abs(nu * L[i] - m[i])
                assert v <= CD[i] * RT**n * (1 + arb(2) ** -400)
                true_sup = true_sup.max(up(v))
        L = [L[0] + L[1], L[0] + L[2], L[0]]
        m = [m[0] + m[1], m[0] + m[2], m[0]]
    tail = up(max_arb(CD) * RT ** (N0 + TAILN + 1))
    assert tail < true_sup
    Dbar_eig = up(max_arb(CD) * RT**N0)          # C_Delta beta^{-N0/2}
    Dbar_true = true_sup

    # step 2: first order data of the letters, closed form derived by hand:
    #   z = -k - i (p0+2kc)/(2s),  omega = -(p0+2kc)/(2s),   k = (2,1,0)
    p0 = rat(cv.p[0])
    zl, ol = [], []
    for k in (2, 1, 0):
        q = -(p0 + 2 * k * c) / (2 * s)
        ol.append(q)
        zl.append(acb(-k, q))
    # compare with G = M(0)^{-1} M'(0) from the series
    let = cv.letters(3)
    for a in range(3):
        M0 = tuple(coeff(e, 0) for e in let[a])
        M1 = tuple(coeff(e, 1) for e in let[a])
        inv = (M0[3], -M0[1], -M0[2], M0[0])
        G = mm(inv, M1)
        assert (G[0] + G[3]).contains(0)
        assert ((G[2] - G[1]) / 2 - ol[a]).contains(0)
        assert ((G[0] - G[3]) / 2 - zl[a].real).contains(0)
        assert ((G[1] + G[2]) / 2 - zl[a].imag).contains(0)
        # the block at x=0 is the rotation by theta_0
        assert (M0[0] - c).contains(0) and (M0[2] - s).contains(0)
        assert (M0[1] + s).contains(0) and (M0[3] - c).contains(0)

    # step 3: omega
    eta = sum(FREQ[i] * ol[i] for i in range(3))
    CO = contracting_constants([ol[i] - eta for i in range(3)])
    # step 4: z, level by level
    L = [1, 1, 1]
    m = list(lab)
    z = list(zl)
    om = list(ol)
    data = {}
    for n in range(N0 + TAILN + 1):
        if n >= N0:
            data[n] = (list(L), list(z), list(om), [nu * L[i] - m[i] for i in range(3)])
        # UV with U = A_n:  z_{UV} = z_U + e^{2 pi i Delta_U} z_V
        ph = acb(0, 2 * PI * (nu * L[0] - m[0])).exp()
        z = [z[0] + ph * z[1], z[0] + ph * z[2], z[0]]
        om = [om[0] + om[1], om[0] + om[2], om[0]]
        L = [L[0] + L[1], L[0] + L[2], L[0]]
        m = [m[0] + m[1], m[0] + m[2], m[0]]
    LN, zN, oN, dN = data[N0]
    zeta_ball = zN[0] / LN[0]
    zeta = acb(zeta_ball.real.mid(), zeta_ball.imag.mid())     # a fixed number
    az = abs(zeta)
    tau0 = max_arb([up(abs(zN[i] / LN[i] - zeta)) for i in range(3)])
    # the recursion only contains Delta of U = A_n, so the constant of the A component suffices
    tau = up(tau0 + PI * az * CD[0] * RT**N0 / (1 - RT))
    tau_crude = up(tau0 + PI * az * Dbar_eig / (1 - RT))
    # true deviations on the computed levels must be below tau
    tau_true = ZERO
    om_true = ZERO
    for n, (Ln, zn, on, dn) in data.items():
        for i in range(3):
            tau_true = tau_true.max(up(abs(zn[i] / Ln[i] - zeta)))
            om_true = om_true.max(up(abs(on[i]) / Ln[i]))
    assert tau_true <= tau
    om_sup = up(abs(eta) + max_arb(CO) * RT**N0 / min(LN))
    assert om_true <= om_sup
    eps = up(tau + om_sup)
    K = up(az + eps)
    K1 = up(K + c1 * sig)
    lhs1 = K1**2 + c1 * K1 * sig / 2
    lhs2 = 4 * PI * Dbar_eig * (1 + c1 * K) / c1 + eps + sig * c1 / 2
    # the coarser variant: the maximum of the three constants also in the geometric series
    eps_c = up(tau_crude + om_sup)
    K_c = up(az + eps_c)
    K1_c = up(K_c + c1 * sig)
    lhs1_c = K1_c**2 + c1 * K1_c * sig / 2
    lhs2_c = 4 * PI * Dbar_eig * (1 + c1 * K_c) / c1 + eps_c + sig * c1 / 2
    # sharper version, with the level by level suprema instead of the eigenvector constants
    # (the true sup over all n>=N0 of |z/|U|-zeta| is tau_true once the tail is added)
    tail_tau = up(PI * az * max_arb(CD) * RT ** (N0 + TAILN) / (1 - RT))
    tail_om = up(max_arb(CO) * RT ** (N0 + TAILN) / min(data[N0 + TAILN][0]))
    eps_t = up(tau_true + tail_tau + max_arb([om_true, up(abs(eta) + tail_om)]))
    K_t = up(az + eps_t)
    lhs2_t = 4 * PI * Dbar_true * (1 + c1 * K_t) / c1 + eps_t + sig * c1 / 2
    return dict(Dbar_eig=Dbar_eig, Dbar_true=Dbar_true, zeta=zeta, az=az, eta=eta, tau0=tau0, tau=tau,
                tau_true=tau_true, om_sup=om_sup, om_true=om_true, eps=eps, eps_t=eps_t, K=K, K1=K1,
                lhs1=lhs1, lhs2=lhs2, lhs2_t=lhs2_t, lhs1_c=lhs1_c, lhs2_c=lhs2_c, data=data, sig=sig, c1=c1, N0=N0)


def max_arb(v):
    r = v[0]
    for t in v[1:]:
        r = r.max(t)
    return r


def second_derivative_sup(cv, pieces=400):
    """rigorous bounds of  sup_{0<=x<=c1/L} |M_U''(x)| / |U|^2  for the three N0-level blocks.
    Taylor polynomials of degree DEG in y = x*L (L=|A_{N0}|), tail by the l^1_R norm."""
    g = cv.g
    N0, c1 = g["N0"], rat(g["c1"])
    La, Lb, Lc = lengths(N0)
    L = La
    let = cv.letters(DEG)
    # rescale: coefficient of x^k  ->  coefficient of y^k  (y = x L)
    sc = []
    for a in range(3):
        ent = []
        for e in let[a]:
            cf = e.coeffs()
            ent.append(arb_poly([cf[k] / arb(L) ** k for k in range(len(cf))]))
        sc.append(tuple(ent))
    A, B, C = sc
    # ratio R/X = 5 in the y variable
    X = c1
    R = 5 * X
    l1 = cv.letter_l1(R / L)
    nA, nB, nC = [t.log() for t in l1]          # logs of the norms (add up)
    for _ in range(N0):
        # M_{UV} = M_V M_U
        A, B, C = mmt(B, A, DEG), mmt(C, A, DEG), A
        nA, nB, nC = nA + nB, nA + nC, nA
    res = []
    for nm, P, lg, LU in (("A", A, nA, La), ("B", B, nB, Lb), ("C", C, nC, Lc)):
        # |coefficient of y^k| <= exp(lg)/R^k.  tail of the second derivative (in y) on [0,X]:
        # sum_{k>DEG} k(k-1) X^{k-2}/R^k = R^{-2} sum_{k>DEG} k(k-1) q^{k-2},  q = X/R = 1/5
        q = X / R
        # sum_{k>=m} k(k-1) q^{k-2} <= m(m-1) q^{m-2} / (1 - q (m+1)/(m-1))
        mm_ = DEG + 1
        ratio = q * (mm_ + 1) / (mm_ - 1)
        tail = up(up(lg).exp() / R**2 * mm_ * (mm_ - 1) * q ** (mm_ - 2) / (1 - ratio))
        d2 = [e.derivative().derivative() for e in P]
        hi, low = ZERO, ZERO
        argmax = None
        for j in range(pieces):
            a_, b_ = X * j / pieces, X * (j + 1) / pieces
            y = a_.union(b_)
            vals = tuple(e(y) + arb(0, tail) for e in d2)
            v = up(opnorm(vals))
            if v > hi:
                hi, argmax = v, j
        for j in range(0, pieces + 1, max(1, pieces // 40)):
            y = X * j / pieces
            vals = tuple(e(y) + arb(0, tail) for e in d2)
            low = low.max(lo(opnorm(vals)))
        # derivative in x = L^2 * derivative in y
        f = (arb(L) / LU) ** 2
        # determinant check of the polynomials at a few points
        for j in (0, pieces // 3, pieces):
            y = X * j / pieces
            tv = up(up(lg).exp() * q**mm_ / (1 - q))
            M = tuple(e(y) + arb(0, tv) for e in P)
            dd = M[0] * M[3] - M[1] * M[2]
            assert dd.contains(1) and dd.rad() < arb(2) ** -60, (nm, j, dd)
        res.append((nm, up(hi * f), lo(low * f), argmax, tail))
    return res


def main():
    ok = True
    print("Second reader: independent check of Lemma 6 (ball arithmetic, %d bits, Taylor degree %d)" % (ctx.prec, DEG))
    print("beta = %s   |lambda| = beta^(-1/2) = %s" % (show(BETA, 20), show(RT, 15)))
    for gap in ("G1", "G2"):
        for kappa in (0, 1, -1):
            cv = Curve(gap, kappa)
            r = constants(cv)
            t = GAPS[gap]["tab"][kappa]
            print("\n%s  kappa=%+d   nu=%s  2cos(theta0)=%s  p0=%s" % (
                gap, kappa, show(cv.nu, 10), show(2 * cv.c, 10), float(cv.p[0])))
            print("  |A_N0|, |B_N0|, |C_N0| = %s   x_* = c1/|A_N0| = %s" % (
                lengths(r["N0"]), show(r["c1"] / lengths(r["N0"])[0], 8)))
            print("  Dbar: eigenvector bound %s ; true sup over n>=N0 %s" % (show(r["Dbar_eig"]), show(r["Dbar_true"])))
            print("  zeta = %s %s i   |zeta| = %s   (table %.6f)" % (
                show(r["zeta"].real), show(r["zeta"].imag), show(r["az"]), t[0]))
            print("  eta = %s   sup|omega|/|U| <= %s  (true %s)" % (show(r["eta"]), show(r["om_sup"]), show(r["om_true"])))
            print("  tau0 = %s   tau = %s  (true sup %s)" % (show(r["tau0"]), show(r["tau"]), show(r["tau_true"])))
            print("  eps = %s   K = %s   K' = %s" % (show(r["eps"]), show(r["K"]), show(r["K1"])))
            c_i = bool(r["lhs1"] <= r["sig"])
            c_ii = bool(r["lhs2"] < r["az"])
            print("  (i)   lhs = %s  (table %.6f)   <= sigma = %s : %s" % (show(up(r["lhs1"])), t[1], show(r["sig"]), c_i))
            print("  (ii)  lhs = %s  (table %.6f)   <  |zeta| : %s     with true sups: %s" % (
                show(up(r["lhs2"])), t[2], c_ii, show(up(r["lhs2_t"]))))
            print("        with the coarser constant: (i) %s , (ii) %s   both hold: %s" % (
                show(up(r["lhs1_c"])), show(up(r["lhs2_c"])), bool(r["lhs1_c"] <= r["sig"] and r["lhs2_c"] < r["az"])))
            for nm_, v_, t_ in (("|zeta|", r["az"], t[0]), ("(i)", up(r["lhs1"]), t[1]), ("(ii)", up(r["lhs2"]), t[2])):
                d_ = abs(float(v_.mid()) - t_)
                print("        %s against the table: difference %.1e  %s" % (nm_, d_, "agrees to the printed digits" if d_ <= 1.01e-6 else "DIFFERS"))
            print("  c1|zeta| = %s < 1 : %s" % (show(r["c1"] * r["az"]), bool(r["c1"] * r["az"] < 1)))
            sd = second_derivative_sup(cv)
            hi = max_arb([v[1] for v in sd])
            low = max_arb([v[2] for v in sd])
            c_iii = bool(hi <= r["sig"])
            print("  (iii) sup|M''|/|U|^2 in [%s, %s]  (table, an upper bound: %.6f)  <= sigma : %s" % (
                show(low), show(hi), t[3], c_iii))
            for v in sd:
                print("         block %s: <= %s, >= %s, largest on piece %s, tail %s" % (
                    v[0], show(v[1]), show(v[2]), v[3], show(v[4], 3)))
            ok &= c_i and c_ii and c_iii and bool(r["c1"] * r["az"] < 1)
            sys.stdout.flush()
    print("\nRESULT:", "all of (i), (ii), (iii) hold for the six curves" if ok else "SOMETHING FAILS")


if __name__ == "__main__":
    main()
