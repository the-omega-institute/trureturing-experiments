#!/usr/bin/env python3
"""
Ball-arithmetic certificate (python-flint 0.9.0): no localisation window with Fourier
support inside (-log 5, log 5), for either of the two boxes
  second (default)  (L2, U2) = (21.022039636, 21.022039642)
  first             (L1, U1) = (14.134725139, 14.134725145)   (--preset first)

Only the prime side of the Guinand-Weil formula is used (Lemma 5 of arXiv:1309.1526v1, the form quoted in
Appendix C.14 of the Omega unification volume); no zero of zeta enters.

Structure (the proof is in first-two-ordinates-log5-obstruction.md, next to this file):
  Part A  lower form b <= Q on the two parity sectors of {G in PW_tau : G(0)=G'(0)=0},
          G = -u^2 F,  b(F) = P(F) + (1/4pi) int_{|r|<R} W F^2 + c_R int_{|r|>R} r^4 F^2;
          finite section in the orthonormal basis e_n (n>=2), rigorous Gauss-Legendre error,
          rigorous tail; LDL^T in ball arithmetic.  Output: mu0, mu1 with
          |v(x)|^2 <= mu0 Q_Sigma,  |v'(x)|^2 <= mu1 Q_Sigma  for x in the box.
  Part B  explicit psi0 (rational Fourier-side coefficients), psi0 >= 1 on the box,
          rigorous upper bound for Q(psi0) on the whole real line, Phi1 = sup_box |(psi0^2)'|.
  Part C  w sqrt(mu0 mu1) Q(psi0)^+ < 1 - (w/2) Phi1.

Suprema are taken as the largest exact upper endpoint of the enclosures.  A non-finite enclosure is never
skipped: in the rectangle bounds of the quadrature error (Parts A and B) a box whose enclosure is not finite
is split into four until every piece is finite, and everywhere else a non-finite ball stops the program.
(With one box per segment arb's digamma returns a non-finite enclosure on the segments 3 <= s <= 35.)

Usage:
  python3 experiments/ch39-omega-research/replay/first-two-ordinates-log5-obstruction-certificate.py
                  [--preset second|first] [--box L U] [--R 256] [--Mh 185] [--N 64] [--prec 600]
                  [--R2 400] [--N2 96] [--psi0 builtin|FILE] [--mutate none|noP|logpi|prime2x]
Exit status 0 and the line 'CERTIFIED' on success; an AssertionError otherwise.
"""
import sys, time, argparse
from flint import arb, acb, arb_mat, ctx, fmpq

ap = argparse.ArgumentParser()
ap.add_argument('--preset', default='second', choices=['second', 'first'])
ap.add_argument('--box', nargs=2, default=None)
ap.add_argument('--R', type=int, default=256)
ap.add_argument('--Mh', type=int, default=185)
ap.add_argument('--N', type=int, default=64)
ap.add_argument('--prec', type=int, default=600)
ap.add_argument('--R2', type=int, default=400)
ap.add_argument('--N2', type=int, default=96)
ap.add_argument('--psi0', default='builtin')
ap.add_argument('--lam0', default='1e-20')
ap.add_argument('--mutate', default='none', choices=['none', 'noP', 'logpi', 'prime2x'])
args = ap.parse_args()
BOXES = {'second': ['21.022039636', '21.022039642'], 'first': ['14.134725139', '14.134725145']}
if args.box is None:
    args.box = BOXES[args.preset]
ctx.prec = args.prec
T0 = time.time()
def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)

# ---------------------------------------------------------------- constants
Lq = fmpq(*[int(t) for t in (args.box[0].replace('.', ''), 10 ** len(args.box[0].split('.')[1]))])
Uq = fmpq(*[int(t) for t in (args.box[1].replace('.', ''), 10 ** len(args.box[1].split('.')[1]))])
L = arb(Lq); U = arb(Uq); w = U - L; xm = (L + U) / 2
pi = arb.pi(); tau = arb(5).log() / 2
LOGPI = pi.log() if args.mutate != 'logpi' else -pi.log()
PSIGN = 1 if args.mutate != 'noP' else 0
lam = [(2, arb(2).log()), (3, arb(3).log()), (4, arb(2).log())]  # prime powers n < 5 = (Lambda(n))
PFAC = 2 if args.mutate != 'prime2x' else 4
c2 = sum(PFAC * l / arb(n).sqrt() for n, l in lam)
p = (L * L + arb(1) / 4) * (U * U + arb(1) / 4)                   # -q(i/2) > 0
log('box', L.str(12), U.str(12), 'w', w.str(5), 'mutation', args.mutate)

def q(z): return (z * z - L * L) * (U * U - z * z)
def Omega(z):   # analytic continuation of Re psi(1/4 + i r/2) - log pi
    if isinstance(z, arb):
        return acb(arb(1) / 4, z / 2).digamma().real - LOGPI
    a = acb(arb(1) / 4) + acb(0, 1) * z / 2
    b = acb(arb(1) / 4) - acb(0, 1) * z / 2
    return (a.digamma() + b.digamma()) / 2 - LOGPI
def V(r):
    s = Omega(r)
    for n, l in lam:
        s -= PFAC * l / arb(n).sqrt() * (r * arb(n).log()).cos()
    return s
def W(r): return -q(r) * V(r)

# ---------------------------------------------------------------- Gauss-Legendre data
B_ELL = arb('0.4')                       # half-height of the rectangles, < 1/2
def gl_data(N):
    nodes = [arb.legendre_p_root(N, k, weight=True) for k in range(N)]
    # Bernstein ellipse for the map [-1,1] -> segment of length 1: semi-minor (rho-1/rho)/4 = B_ELL
    rho = 2 * B_ELL + (4 * B_ELL * B_ELL + 1).sqrt()
    a_half = (rho + 1 / rho) / 4         # semi-major axis in r-units
    # N-point Gauss-Legendre on [-1,1], f analytic with |f| <= M inside the Bernstein ellipse E_rho:
    #   f = sum' a_k T_k with |a_k| <= 2 M rho^(-k); the rule is exact up to degree 2N-1 and, by symmetry of the
    #   nodes, both the integral and the rule vanish on odd T_k; for even k >= 4,
    #   |I(T_k) - I_N(T_k)| <= 2/(k^2-1) + 2 <= 32/15.  Summing over even k >= 2N (N >= 2):
    #   |I - I_N| <= (64/15) M rho^(-2N) / (1 - rho^(-2)) = (64/15) M rho^(2-2N) / (rho^2 - 1).
    assert N >= 2
    fac = arb(64) / 15 * rho ** (2 - 2 * N) / (rho * rho - 1)
    return nodes, a_half, fac
def up(x):
    """exact upper endpoint of a ball; a non-finite enclosure is an error and never counts as zero"""
    assert x.is_finite(), 'non-finite enclosure'
    return x.upper()
def sup2(a, b):
    """the larger of two exact points (balls of radius zero, so the comparison is decided)"""
    assert a.is_finite() and b.is_finite() and a.rad() == 0 and b.rad() == 0
    return b if b > a else a
BOXES = [0, 0]   # boxes evaluated, boxes split because their enclosure was not finite
def box_sup(x0, x1, y0, y1, cR, cosh_b, depth=0):
    """upper bound of |q(z)| (|Omega(z)| + c2 cosh_b)/4pi + |cR| |z|^4 on the box [x0, x1] x [y0, y1];
    x0, x1, y0, y1 are floats, i.e. exact dyadic numbers.  On a wide box arb's digamma can return a non-finite
    enclosure (it does for the one-box rectangles of the segments 3 <= s <= 35).  Such a box is split at its
    float midpoints into four boxes, which share their edges and therefore cover it."""
    BOXES[0] += 1
    z = acb(arb(x0).union(arb(x1)), arb(y0).union(arb(y1)))
    val = abs(q(z)) * (abs(Omega(z)) + c2 * cosh_b) / (4 * pi) + abs(cR) * abs(z) ** 4
    if val.is_finite():
        return val.upper()
    BOXES[1] += 1
    assert depth < 12, 'enclosure not finite after 12 subdivisions'
    xmid = (x0 + x1) / 2; ymid = (y0 + y1) / 2
    assert x0 < xmid < x1 and y0 < ymid < y1
    best = arb(0)
    for xa, xb in ((x0, xmid), (xmid, x1)):
        for ya, yb in ((y0, ymid), (ymid, y1)):
            best = sup2(best, box_sup(xa, xb, ya, yb, cR, cosh_b, depth + 1))
    return best
def rect_sup_Wtilde(s, a_half, cR):
    """upper bound of |W(z)/4pi - cR z^4| on [s+1/2-a, s+1/2+a] x [-B_ELL, B_ELL] (box enclosures).
    The rectangle is enlarged by 1e-9 on each side before it is cut at float points, so the float boxes
    cover it; the bound holds on the larger rectangle, where the functions are still analytic."""
    old = ctx.prec; ctx.prec = 128
    nx = 1 if s >= 3 else 16; ny = 1 if s >= 3 else 8
    pad = 1e-9
    xlo = float((arb(s) + arb(1) / 2 - a_half).lower()) - pad; xhi = float((arb(s) + arb(1) / 2 + a_half).upper()) + pad
    yhi = float(B_ELL.upper()) + pad; ylo = -yhi
    assert arb(xlo) < arb(s) + arb(1) / 2 - a_half and arb(xhi) > arb(s) + arb(1) / 2 + a_half and arb(yhi) > B_ELL
    assert yhi < 0.45                                   # stays inside |Im z| < 1/2, away from the poles of Omega
    xs = [xlo + (xhi - xlo) * i / nx for i in range(nx)] + [xhi]
    ys = [ylo + (yhi - ylo) * i / ny for i in range(ny)] + [yhi]
    assert all(a < b for a, b in zip(xs, xs[1:])) and all(a < b for a, b in zip(ys, ys[1:]))
    best = arb(0)
    cosh_b = (yhi * arb(4).log()).cosh()                # |cos(z log n)| <= cosh(|Im z| log 4) for n <= 4
    for ix in range(nx):
        for iy in range(ny):
            best = sup2(best, box_sup(xs[ix], xs[ix + 1], ys[iy], ys[iy + 1], cR, cosh_b))
    ctx.prec = old
    return best

# ================================================================= Part A
R = args.R; Rb = arb(R); Mh = args.Mh; N = args.N
OmR = Omega(Rb)
assert OmR - c2 > 0, 'Omega(R) - c2 must be > 0'
cR = (1 - L * L / (Rb * Rb)) * (1 - U * U / (Rb * Rb)) * (OmR - c2) / (4 * pi)
assert cR > 0
log('A: R', R, 'Mh', Mh, 'N', N, 'Omega(R)-c2', (OmR - c2).str(8), 'c_R', cR.str(10))
nmax = 2 * Mh + 2
idxs = [list(range(2, nmax, 2)), list(range(3, nmax, 2))]
cn = [((2 * n + 1) * tau / pi).sqrt() for n in range(nmax + 3)]

def jseries(n, x):
    x2 = x * x / 2
    df = arb(1)
    for m in range(1, 2 * n + 2, 2): df *= m
    t = arb(1); s = arb(1); k = 0
    while True:
        k += 1
        t = -t * x2 / (k * (2 * n + 2 * k + 1))
        s += t
        ratio = x2 / ((k + 1) * (2 * n + 2 * k + 3))
        if k > 2 and ratio < 1 and abs(t).upper() < arb(2) ** (-(ctx.prec + 30)):
            break
    nxt = abs(t) * x2 / ((k + 1) * (2 * n + 2 * k + 3))   # alternating, decreasing: remainder <= next term
    return x ** n / df * (s + arb(0, nxt.upper()))
def jvec(x, top):
    """j_0..j_{top+1}(x), x>0 real ball; requires top > x (series start, downward recurrence)"""
    assert x < top
    j = [None] * (top + 2)
    j[top + 1] = jseries(top + 1, x); j[top] = jseries(top, x)
    for n in range(top, 0, -1):
        j[n - 1] = (2 * n + 1) / x * j[n] - j[n + 1]
    return j

nodes, a_half, glfac = gl_data(N)
E2 = (tau * B_ELL).exp() * 4 * tau * tau * (4 * pi * tau).sqrt() / (2 * pi)   # sup |e_n(z)/z^2|, |Im z|<=B_ELL, n>=2
Bm = [arb_mat(Mh, Mh) for s in (0, 1)]
quad_err = arb(0)
CH = 4   # segments per matrix multiplication
for s0 in range(0, R, CH):
    rows = [[], []]; wts = []
    for s in range(s0, min(R, s0 + CH)):
        for (xk, wk) in nodes:
            r = arb(s) + (xk + 1) / 2
            j = jvec(tau * r, nmax + 1); r2 = r * r
            wts.append(wk * (W(r) / (4 * pi) - cR * r2 * r2))   # jacobian 1/2 times symmetry 2
            for sec in (0, 1):
                rows[sec].append([cn[n] * j[n] / r2 for n in idxs[sec]])
    for sec in (0, 1):
        E = arb_mat(rows[sec]); nr = len(wts)
        Bm[sec] += E.transpose() * arb_mat([[wts[i] * E[i, c] for c in range(Mh)] for i in range(nr)])
    for s in range(s0, min(R, s0 + CH)):
        quad_err += glfac * rect_sup_Wtilde(s, a_half, cR) * E2 * E2      # (1/2 jacobian)*(2 symmetry)
    if s0 % 64 == 0:
        log('  assembled segments up to', min(R, s0 + CH))
assert quad_err.is_finite()
log('A: quadrature error per entry <=', quad_err.str(5))
log('A: rectangle boxes evaluated', BOXES[0], ' split because the enclosure was not finite', BOXES[1])

# P term: e_n(i/2) = c_n i^n i_n(tau/2), i_n = modified spherical Bessel (positive series)
def iseries(n, y):
    y2 = y * y / 2
    df = arb(1)
    for m in range(1, 2 * n + 2, 2): df *= m
    t = arb(1); s = arb(1); k = 0
    while True:
        k += 1
        t = t * y2 / (k * (2 * n + 2 * k + 1)); s += t
        if k > 2 and t.upper() < arb(2) ** (-(ctx.prec + 30)): break
    return y ** n / df * (s + arb(0, (2 * t).upper()))   # ratio < 1/2 afterwards
iv = [cn[n] * iseries(n, tau / 2) for n in range(nmax)]
def Pmat(m, n):   # 16 p Re(e_m(i/2) e_n(i/2)),  i^{m+n} = (-1)^{(m+n)/2} for equal parity
    return 16 * p * PSIGN * (-1) ** ((m + n) // 2) * iv[m] * iv[n]
Sa = sum(iv[n] ** 2 for n in range(nmax))
for sec in (0, 1):
    for a_, m in enumerate(idxs[sec]):
        Bm[sec][a_, a_] += cR
        for b_, n in enumerate(idxs[sec]):
            Bm[sec][a_, b_] += Pmat(m, n) + arb(0, quad_err.upper())

# ---- tail constants
def tail_sum(term, n0):
    """sum_{n>=n0} term(n) for positive terms with decreasing ratios: first 6 terms + geometric remainder"""
    s = arb(0)
    for n in range(n0, n0 + 6): s += term(n)
    ratio = term(n0 + 6) / term(n0 + 5)
    assert ratio < 1
    return s + term(n0 + 6) / (1 - ratio)
def dfact(n):
    d = arb(1)
    for m in range(1, 2 * n + 2, 2): d *= m
    return d
qabs_max = sup2(sup2(up(abs(q(arb(0)))), up(abs(q(Rb)))), up(((U * U - L * L) / 2) ** 2))
Om0 = Omega(arb(0))
Hmax = qabs_max * (sup2(up(-Om0), up(OmR)) + c2) / (4 * pi) + cR * Rb ** 4
eps_t = 2 * Hmax * tail_sum(lambda n: (2 * n + 1) * tau / pi * tau ** (2 * n) * Rb ** (2 * n - 3) / ((2 * n - 3) * dfact(n) ** 2), nmax)
CA = Hmax * (2 * tau / pi) ** 4
epsP = tail_sum(lambda n: (2 * n + 1) * tau / pi * (tau / 2) ** (2 * n) * tau.exp() / dfact(n) ** 2, nmax)
delta1 = (CA * eps_t).sqrt() + 16 * p * (Sa * epsP).sqrt()
delta2 = eps_t + 16 * p * epsP
cprime = cR - delta1 - delta2
log('A: Hmax', Hmax.str(5), 'eps_tail', eps_t.str(5), 'epsP', epsP.str(5), 'delta1', delta1.str(5), 'delta2', delta2.str(5))
lam0 = arb(args.lam0)
assert cprime > lam0

# ---- point functionals at the box midpoint
jx = jvec(tau * xm, nmax + 1)
kx = []; dx = []
for n in range(nmax):
    en = cn[n] * jx[n]
    jd = (n * jx[n - 1] - (n + 1) * jx[n + 1]) / (2 * n + 1) if n > 0 else -jx[1]
    end = cn[n] * tau * jd
    kx.append(-en / xm ** 2); dx.append(-end / xm ** 2 + 2 * en / xm ** 3)
x_ = tau * xm
eps_k = tail_sum(lambda n: (2 * n + 1) * tau / pi * x_ ** (2 * n) / dfact(n) ** 2, nmax) / xm ** 4
# |e_n'(x)| <= c_n tau x^(n-1)/(2n-1)!!  (from |j_n'| <= max(|j_{n-1}|,|j_{n+1}|)); |d_n| <= |e_n'|/x^2 + 2|e_n|/x^3
eps_d = 2 * tail_sum(lambda n: (2 * n + 1) * tau / pi * (tau * x_ ** (n - 1) / dfact(n - 1)) ** 2, nmax) / xm ** 4 \
      + 2 * tail_sum(lambda n: (2 * n + 1) * tau / pi * (2 * x_ ** n / dfact(n)) ** 2, nmax) / xm ** 6

def approx_congruence(A):
    """Z (exact floating entries) with Z A Z^T ~ I, from an LDL^T computed in midpoint arithmetic."""
    n_ = len(A)
    Am = [[A[i][j].mid() for j in range(n_)] for i in range(n_)]
    Lm = [[arb(0)] * n_ for _ in range(n_)]; D = [arb(0)] * n_
    for i in range(n_):
        for j in range(i + 1):
            s = Am[i][j]
            for k in range(j): s = (s - Lm[i][k] * Lm[j][k] * D[k]).mid()
            if i == j:
                D[i] = s; Lm[i][i] = arb(1)
            else:
                Lm[i][j] = (s / D[j]).mid()
    if not all(d.mid() > 0 for d in D):
        return None
    Li = [[arb(0)] * n_ for _ in range(n_)]          # inverse of unit lower triangular Lm (midpoints)
    for i in range(n_):
        Li[i][i] = arb(1)
        for j in range(i):
            s = arb(0)
            for k in range(j, i): s = (s - Lm[i][k] * Li[k][j]).mid()
            Li[i][j] = s
    return arb_mat([[(Li[i][j] / D[i].sqrt()).mid() for j in range(n_)] for i in range(n_)])

m0 = arb(0); m1 = arb(0)
for sec in (0, 1):
    A = [[Bm[sec][a_, b_] - ((delta1 + lam0) if a_ == b_ else 0) for b_ in range(Mh)] for a_ in range(Mh)]
    Z = approx_congruence(A)
    assert Z is not None, 'sector %d: midpoint LDL of B-(delta1+lam0)I has a non-positive pivot' % sec
    S = Z * arb_mat(A) * Z.transpose()                 # rigorous (ball) congruence
    eta = arb(0)
    for i in range(Mh):
        row = arb(0)
        for j in range(Mh):
            row += abs(S[i, j] - (1 if i == j else 0))
        eta = sup2(eta, up(row))                       # a non-finite row is an error, not a zero
    log('A: sector', ['even', 'odd'][sec], '|Z A Z^T - I|_inf <=', eta.str(5))
    assert eta < 1, 'sector %d: B - (delta1+lam0) I not certified positive definite' % sec
    k = arb_mat([[kx[n]] for n in idxs[sec]]); d = arb_mat([[dx[n]] for n in idxs[sec]])
    zk = Z * k; zd = Z * d
    nk = sum(zk[i, 0] ** 2 for i in range(Mh)); nd = sum(zd[i, 0] ** 2 for i in range(Mh))
    m0s = nk / (1 - eta) + eps_k / cprime          # k^T A^{-1} k = (Zk)^T S^{-1} (Zk) <= |Zk|^2/(1-eta)
    m1s = nd / (1 - eta) + eps_d / cprime
    log('A: sector', ['even', 'odd'][sec], 'positive definite certified; m0 <=', m0s.upper().str(8), ' m1 <=', m1s.upper().str(8))
    m0 += arb(m0s.upper()); m1 += arb(m1s.upper())
# box variation:  |Phi''(y)| <= C2 |G|,  |G|^2 <= Q/lam0
C2 = (2 * tau ** 5 / 5).sqrt() * (2 * tau / pi) ** 2 * (2 * pi).sqrt() / (2 * pi)
sq_mu1 = m1.sqrt() + w / 2 * C2 / lam0.sqrt()
sq_mu0 = m0.sqrt() + w / 2 * sq_mu1
log('A: mu0 <=', (sq_mu0 ** 2).str(8), ' mu1 <=', (sq_mu1 ** 2).str(8))

# ================================================================= Part B
# ---- psi0 library (inlined)
# psi0(u) = (tau0/pi) * int_0^1 Gp(s) cos(tau0 u s) ds,  Gp(s) = (1-s^2)^5 * sum_k a_k P_{2k}(s)  (a_k rational)
# Gp is an even polynomial sum_j g_j s^{2j} with rational g_j; Gp vanishes to order 5 at s=1.
from flint import fmpq_poly
def legendre_q(n):
    # P_n as fmpq_poly via recurrence
    P0=fmpq_poly([1]); P1=fmpq_poly([0,1])
    if n==0: return P0
    for k in range(1,n):
        P0,P1=P1,(fmpq_poly([0,2*k+1])*P1-k*P0)/(k+1)
    return P1
class Psi0:
    def __init__(self,a,tau0=fmpq(4,5),mexp=5):
        self.tau0=tau0; base=fmpq_poly([1,0,-1])**mexp
        Gp=fmpq_poly([0])
        for k,ak in enumerate(a): Gp+=fmpq(ak)*base*legendre_q(2*k)
        self.Gp=Gp; self.deg=Gp.degree(); self.mexp=mexp
        self.coeffs=[Gp[i] for i in range(self.deg+1)]       # g_i s^i (odd ones zero)
        # derivatives at s=1
        d=[]; P=Gp
        for i in range(self.deg+1): d.append(P(1)); P=P.derivative()
        self.d1=d
        for i in range(mexp): assert d[i]==0
        self.G1=sum(abs(self.coeffs[i])/(i+1) for i in range(self.deg+1))          # >= int_0^1 |Gp|
        self.G1s=sum(abs(self.coeffs[i])/(i+2) for i in range(self.deg+1))         # >= int_0^1 s|Gp|
    def mom(self,m):   # int_0^1 Gp(s) s^m ds  (exact rational)
        return sum(self.coeffs[i]/(i+m+1) for i in range(self.deg+1) if self.coeffs[i]!=0)
    def C_small(self,x,hyper=False):
        # sum_m (+-1)^m x^{2m}/(2m)! mu_{2m};  |mu_{2m}| <= G1
        s=arb(0); t=arb(1); m=0; x2=x*x
        G1=arb(self.G1)
        while True:
            term=t*arb(self.mom(2*m))
            s+= term if (hyper or m%2==0) else -term
            m+=1; t=t*x2/((2*m-1)*(2*m))
            if m>4 and (t*G1).upper() < arb(2)**(-(ctx.prec+10)) and (x2/((2*m+1)*(2*m+2))).upper()<arb('0.5'):
                break
        # remainder: sum_{k>=m} t_k G1 with ratio <= 1/2
        return s+arb(0,(2*t*G1).upper())
    def C_large(self,x):
        sx=x.sin(); cx=x.cos(); s=arb(0); xp=x**(self.mexp+1)
        for i in range(self.mexp,self.deg+1):
            sg=-1 if (i//2)%2 else 1
            s+=sg*arb(self.d1[i])*(sx if i%2==0 else cx)/xp
            xp=xp*x
        return s
    def __call__(self,u):
        x=arb(self.tau0)*u
        if (abs(x)).upper()<8: return arb(self.tau0)/arb.pi()*self.C_small(x)
        return arb(self.tau0)/arb.pi()*self.C_large(abs(x))
    def at_i(self,y):   # psi0(i y), real
        return arb(self.tau0)/arb.pi()*self.C_small(arb(self.tau0)*y,hyper=True)
    def strip_bound(self,b):   # |psi0(z)| for |Im z|<=b
        return arb(self.tau0)/arb.pi()*(arb(self.tau0)*b).exp()*arb(self.G1)
    def deriv_bound(self):     # sup_R |psi0'|
        return arb(self.tau0)**2/arb.pi()*arb(self.G1s)
    def tail_A(self,R2):       # |psi0(u)| <= A u^{-(mexp+1)} for u>=R2
        x0=arb(self.tau0)*R2; s=arb(0)
        for i in range(self.mexp,self.deg+1):
            s+=abs(arb(self.d1[i]))*x0**(self.mexp-i)
        return arb(self.tau0)/arb.pi()*s/arb(self.tau0)**(self.mexp+1)

PSI0_SECOND = [
    '4521351675371596816934833009533517493/15625000000000000000000000000000000',
    '6584601991242080290294695199602578551/15625000000000000000000000000000000',
    '-728366204773487346194889868609597657913/1000000000000000000000000000000000000',
    '414782521430218228893704831759536635487/1000000000000000000000000000000000000',
    '40581847049671366001633294613938878781/250000000000000000000000000000000000',
    '-123486656604178999388042061423756263437/1000000000000000000000000000000000000',
    '91825698702350026865128913178278199487/1000000000000000000000000000000000000',
    '-8963430988010665857819923009622830969/1000000000000000000000000000000000000',
    '1719961394052362364363883235268559657/250000000000000000000000000000000000',
    '1194885018571649773873129173134126091/1000000000000000000000000000000000000',
    '-96940021985689064831912366893299/1000000000000000000000000000000000000',
    '-42089776671919838805756928119307619/1000000000000000000000000000000000000',
    '-48817280605399914386504338991120613/500000000000000000000000000000000000',
    '-8172201104110921017847687467587609/1000000000000000000000000000000000000',
]
PSI0_FIRST = [
    '-26068172731936820864162625075342069791/1000000000000000000000000000000000000',
    '-26749989678211061555689652021137464793/1000000000000000000000000000000000000',
    '80797463842184076909035691868840865257/1000000000000000000000000000000000000',
    '-18765784415633971865133857738101926241/250000000000000000000000000000000000',
    '13091440574299675819556284413580050243/500000000000000000000000000000000000',
    '-9216199897875440350688199328842399309/1000000000000000000000000000000000000',
    '-99317346394946317594499110302215043/1000000000000000000000000000000000000',
    '-71683039226068247622637842152320219/100000000000000000000000000000000000',
    '-103216000032613838382763409010743269/500000000000000000000000000000000000',
    '-91884926898937506070919283560315133/1000000000000000000000000000000000000',
    '-458540108255380030497107253792487/200000000000000000000000000000000000',
    '792779306904973035702737810828567/250000000000000000000000000000000000',
    '5210529009286147280027158941641263/1000000000000000000000000000000000000',
    '624393030885942480074747967761429/1000000000000000000000000000000000000',
]
PSI0_COEFFS = {'second': PSI0_SECOND, 'first': PSI0_FIRST}[args.preset]
_cl = PSI0_COEFFS if args.psi0 == 'builtin' else open(args.psi0).read().split()
coef = [fmpq(*map(int, l.split('/'))) if '/' in l else fmpq(int(l)) for l in _cl]
P0 = Psi0(coef)
boxball = arb(xm.mid(), (w / 2 + xm.rad() + arb(10) ** -40).upper())
assert boxball.contains(L) and boxball.contains(U)
def on_box(P):
    # Enclosure of psi0 on [L, U].  Direct evaluation on the ball is used when it already proves
    # positivity.  Otherwise (the closed form loses too much to cancellation on a wide ball) use the
    # mean-value enclosure: value on the midpoint ball, plus or minus (w/2) sup_R |psi0'|.
    direct = P(boxball)
    if direct.lower() > 0:
        return direct
    return P(xm) + arb(0, ((w / 2 + xm.rad()) * P.deriv_bound()).upper())
low = on_box(P0).lower()
if not (arb(low) >= 1):   # rescale (rational) so that psi0 >= 1 on the box
    assert arb(low) > 0, 'psi0 not positive on box'
    sc = fmpq(int((1 / arb(low)).upper().mid().__float__() * 10 ** 12) + 1, 10 ** 12)
    coef = [c * sc for c in coef]; P0 = Psi0(coef); low = on_box(P0).lower()
assert arb(low) >= 1, 'psi0 >= 1 on box failed'
psi_box = on_box(P0)
Phi1 = 2 * abs(psi_box) * P0.deriv_bound()
log('B: psi0 on box in', psi_box.str(12), ' Phi1 <=', Phi1.str(5), ' Fourier degree', P0.deg)
R2 = args.R2; N2 = args.N2
nodes2, a2, glfac2 = gl_data(N2)
SB = P0.strip_bound(B_ELL)
Qint = arb(0); Qerr = arb(0)
for s in range(R2):
    for (xk, wk) in nodes2:
        r = arb(s) + (xk + 1) / 2
        Qint += wk / 2 * W(r) * P0(r) ** 2 / (2 * pi)            # (1/4pi)*2*int_0^R2
    Ws = rect_sup_Wtilde(s, a2, arb(0))                           # sup |W|/4pi on rectangle
    Qerr += glfac2 / 2 * 2 * Ws * SB * SB
A6 = P0.tail_A(arb(R2))
OmR2 = Omega(arb(R2))
assert OmR2 > 0
Ctail = OmR2 + arb('1.3') / R2 + c2
tail = A6 ** 2 / (2 * pi) * (Ctail / (7 * arb(R2) ** 7) + 1 / (49 * arb(R2) ** 7))
Ppsi = p * PSIGN * P0.at_i(arb(1) / 2) ** 2
Qpsi = Ppsi + Qint + arb(0, (Qerr + tail).upper())
assert Qerr.is_finite() and tail.is_finite() and Qint.is_finite()
log('B: P(psi0)', Ppsi.str(10), ' integral', Qint.str(10), ' quad err', Qerr.str(3), ' tail', tail.str(3))
log('B: Q(psi0) in', Qpsi.str(10))

# ================================================================= Part C
Qplus = sup2(up(Qpsi), arb(0))
lhs = w * sq_mu0 * sq_mu1 * Qplus
rhs = 1 - w / 2 * Phi1
log('C: w sqrt(mu0 mu1) Q(psi0)^+ <=', lhs.upper().str(6), '  1-(w/2)Phi1 >=', rhs.lower().str(12))
assert lhs < rhs, 'final inequality fails'
log('CERTIFIED: every admissible localisation window for the box (%s, %s) with Fourier support in (-log5,log5) has S(H) <= 0' % tuple(args.box))
