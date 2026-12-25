"""Interval-arithmetic certificates for resolving the prime-power staircase on [2, N]
with finitely many zeta zeros (truncated integrated explicit formula): kernels supported
in [n-1, n+1] (Appendix M, "Kernels for the truncated explicit formula").

What is proved
--------------
For every integer node n in [2, N] and a fixed truncation K (the first K zeros
rho_j = 1/2 + i*gamma_j, 0 < gamma_1 < ... < gamma_K = T), a computable
reconstruction Lambda_K(n) satisfies

    |Lambda(n) - Lambda_K(n)| <= B(n; K) < (1/2) log 2,

so the certified interval [Lambda_K - B, Lambda_K + B] separates 0 from
[log 2, inf) and decides whether n is a prime power ("uniform half-gap
condition").  The program checks the inequality B(n; K) < (1/2) log 2 for all
nodes; it does not evaluate Lambda_K itself (the decision only needs B).

Common analytic input
---------------------
Frozen statements used (Lean, trureturing): the arithmetic potential U, the
integrated explicit formula U(x) = sum_rho x^rho/(rho(1-rho)) + log(2 pi) - T(x)
(x > 1), the total spectral mass sum_rho 1/(rho(1-rho)) = 2 lambda_1 =
2 + gamma - log(4 pi), and |Im rho| > 10.  With G(x) = sum_k Lambda(k)/k (x-k)_+,
two integrations by parts against a C^1 kernel phi with integrable phi'',
compact support in (1, inf) and no integer other than n in the support give the
smoothed explicit formula

    Lambda(n) phi(n)/n = int (1/x - 1/(x^2(x^2-1))) phi(x) dx - sum_rho int x^(rho-2) phi(x) dx.

The tail mass R(T) = sum_{|Im rho| > T} Re 1/(rho(1-rho)) = 2 lambda_1 - 2 sum_{j<=K} 1/(1/4+gamma_j^2)
is computed exactly from the first K zeros.  Track "RH" uses the frozen classical
Riemann hypothesis (beta = 1/2 for all tail zeros, Re 1/(rho(1-rho)) = 1/(1/4+gamma^2)).
Track "unconditional" uses only 0 < beta < 1, |rho(1-rho)|^-1 <= C(T) Re(1/(rho(1-rho)))
with C(T) = sqrt(1 + T^-2), and |rho(1-rho)| <= gamma^2 + 3/4.

The three certificates
----------------------
(1) Whole difference, x-uniform operator (B-spline kernel M_2q((x-n)/eta)):
    error of zero rho at n = n/(c_q eta^(2q-1)) * Delta_eta^(2q)[x^(rho+2q-2)] / (rho(1-rho) prod_{l=1}^{2q-2}(rho+l)),
    Delta_eta^(2q) f(n) = sum_{j=-q}^{q} (-1)^(q-j) binom(2q, q+j) f(n + j eta).
    The modulus is taken of the whole difference (cancellation kept):
      RH:      B = n/(c_q eta^(2q-1)) * sup_{g>=T} |Delta x^(2q-3/2+ig)| / prod_l |l+1/2+ig| * R(T)
      uncond:  B = n/(c_q eta^(2q-1)) * sup_{g>=T, 0<b<1} |Delta x^(b+2q-2+ig)| / prod_l |b+l+ig| * C(T) R(T)
    eta = 1/q for n >= 3 and eta = 9/(10 q) for n = 2.
(2)/(3) Log-scale windows phi(x) = x^(1/2) W((log x - c)/d), supp W = [-1, 1],
    c, d chosen so that the support is [n-1, n+1] (n >= 3) or [1.1, 3] (n = 2),
    What(z) = int W(u) e^(izu) du, u_n = (log n - c)/d:
      RH:      B = n^(1/2) d / W(u_n) * sup_{g>=T} (1/4+g^2) |What(g d)| * R(T)
      uncond:  B = n^(1/2) e^(c/2) d / W(u_n) * sup_{g>=T, 0<=a<=1/2} (g^2+3/4) |What((g - i a) d)| * C(T) R(T)
    (2) log-grid B-spline: W(u) = M_2q(q u), What(z) = (1/q) (sin(z/2q)/(z/2q))^(2q)
        (the whole 2q-th difference of e^(izu) on the grid u_j = j/q, divided by z^(2q)).
    (3) Kaiser-Bessel type: W(u) = (1-u^2) I_2(alpha sqrt(1-u^2)) / I_2(alpha),
        What(z) = 2 alpha^2 / I_2(alpha) * G(alpha^2 - z^2),
        G(s) = sum_k (s/2)^k / (k! (2k+5)!!) = [(1+3/s) sinh w - 3 cosh w / w] / (w s), w = sqrt(s).

Enclosing the suprema
---------------------
The sup over [T, inf) is split into [T, Gamma] and [Gamma, inf).  On [T, Gamma]
the variable gamma (and beta or a on the unconditional track) is covered by Arb
balls; each cell gives an upper bound of the modulus; a cell whose upper bound
exceeds the midpoint value by more than 5% is bisected (bounded depth).  On
[Gamma, inf) a closed-form envelope is used that is decreasing in gamma:
termwise bound S_p / prod sqrt(gamma^2 + ...) for (1); (1/4+g^2)(2q/(g d))^(2q)/q
(times cosh(d/4q)^(2q) off the line) for (2); for (3), with y = sqrt(xi^2 - alpha^2),
|What| <= 2 alpha^2/I_2(alpha) (1 + 3/y + 3/y^2)/y^3 (times cosh(xi d/(2Y)),
Y = sqrt(xi^2 - d^2/4 - alpha^2), off the line).  Gamma is increased until the
envelope is below the cell maxima, so it never dominates.  If the decreasing
envelope (or for (1) the termwise bound of the published certificate) evaluated
at T already gives B < 0.9 * (1/2) log 2, it is used directly for that node.

Zeros
-----
gamma_1..gamma_K are computed at run time with python-flint acb.zeta_zeros
(certified balls, index-isolated).  Both tracks assume that these K zeros are on
the critical line, simple, and exhaust 0 < Im rho <= gamma_K, as delivered by
that routine and by published verifications far beyond these heights.

Parameters and thresholds
-------------------------
All parameters (q, eta rule, alpha per node) are fixed data below; nothing is
searched at run time.  The K values in TABLE are values that suffice for these
parameters; they are not claimed to be minimal (smaller K may also pass).

Usage:  python explicit-truncation-narrow-kernel-certificate.py [10|100|all]   (default 10)
Runtime (one core, measured): mode 10 about 3 minutes; mode 100 about 42 minutes
(wall clock), dominated by the unconditional whole-difference certificate near n = 100.
Requires python-flint 0.9.0 (arb/acb) and the standard library only.
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb, factorial

import flint
from flint import arb, acb

flint.ctx.prec = 128

# ---------------------------------------------------------------- zeros, masses
def zeta_ordinates(K):
    old = flint.ctx.prec
    flint.ctx.prec = 200
    zs = []
    i = 1
    while i <= K:
        m = min(250, K - i + 1)
        zs.extend(z.imag for z in acb.zeta_zeros(i, m))
        i += m
    flint.ctx.prec = old
    return [arb(g) for g in zs]

TWO_LAMBDA1 = 2 + arb.const_euler() - (4 * arb.pi()).log()
HALF_GAP = arb(2).log() / 2


def tail_mass(GAM, K, two_lambda1=TWO_LAMBDA1):
    s = arb(0)
    for j in range(K):
        s += 2 / (arb(1) / 4 + GAM[j] ** 2)
    return two_lambda1 - s


def C_of(T):
    return (1 + 1 / (T * T)).sqrt()

# ---------------------------------------------------------------- B-spline data
def c_q(q):
    m = 2 * q - 1
    return Fr(sum((-1) ** (q - j) * comb(2 * q, q + j) * j ** m for j in range(1, q + 1)), factorial(m))


def arbF(f):
    return arb(f.numerator) / f.denominator


def S_p(n, eta, q, p):
    return sum(comb(2 * q, q + j) * (n + j * eta) ** p for j in range(-q, q + 1))


def eta_rule(n, q):
    return Fr(1, q) if n >= 3 else Fr(9, 10) / q


def book_B(n, q, T, R, track):
    """Published per-node certificate B_RH^(q) / B_uncond^(q) (termwise moduli)."""
    eta = arbF(eta_rule(n, q)); n_ = arb(n); cq = arbF(c_q(q))
    prod = arb(1)
    if track == 'RH':
        S = S_p(n_, eta, q, arb(2 * q) - arb(3) / 2)
        for l in range(1, 2 * q - 1):
            prod *= (T * T + (arb(l) + arb(1) / 2) ** 2).rsqrt()
        return n_ * R / (cq * eta ** (2 * q - 1)) * S * prod
    S = S_p(n_, eta, q, 2 * q - 1)
    for l in range(1, 2 * q - 1):
        prod *= (T * T + l * l).rsqrt()
    return n_ * C_of(T) * R / (cq * eta ** (2 * q - 1)) * S * prod

# ---------------------------------------------------------------- generic sup over [T, inf)
def adaptive(fun, lo, hi, depth, maxdepth):
    """Upper bound of fun over gamma in [lo, hi]; fun(ball, exact) -> arb upper value."""
    ub = fun(arb((lo + hi) / 2, (hi - lo) / 2), False)
    if depth < maxdepth:
        lb = fun(arb((lo + hi) / 2), True)
        if ub > 1.05 * lb:
            m = (lo + hi) / 2
            return max(adaptive(fun, lo, m, depth + 1, maxdepth), adaptive(fun, m, hi, depth + 1, maxdepth))
    return ub


def sup_tail(cell_funs, env_fun, T, width, ratio, maxdepth):
    """sup over g >= T: cells on [T, Gamma] for each fun in cell_funs (one per beta/a cell),
    plus the decreasing envelope env_fun(Gamma), Gamma increased until env <= ratio * cell max."""
    g = float(T.lower()); best = arb(0); limit = 400 * g
    while True:
        a, b = g, g + width
        for f in cell_funs:
            v = adaptive(f, a, b, 0, maxdepth)
            if v > best:
                best = v
        g = b
        env = env_fun(arb(g))
        if env is not None and env <= ratio * best:
            return max(best, env)
        if g > limit:
            raise RuntimeError("envelope never below cell maxima")

# ---------------------------------------------------------------- certificate (1): book operator, whole difference
def xw_bound(n, q, T, R, track):
    eta = arbF(eta_rule(n, q)); n_ = arb(n); cq = arbF(c_q(q))
    cs = [(-1) ** (q - j) * comb(2 * q, q + j) for j in range(-q, q + 1)]
    Ls = [(1 + arb(j) * eta / n).log() for j in range(-q, q + 1)]

    def f(g, bb):
        w = acb(bb + 2 * q - 2, g)
        s = acb(0)
        for c, L in zip(cs, Ls):
            s += c * (w * L).exp()
        num = arb(s.abs_upper()) * (n_ ** (bb + 2 * q - 2)).upper()
        den = arb(1)
        glo, blo = g.lower(), bb.lower()
        for l in range(1, 2 * q - 1):
            den *= ((blo + l) ** 2 + glo ** 2).sqrt()
        return (num / den.lower()).upper()

    if track == 'RH':
        bballs = [arb(0.5)]
    else:
        nb = 32 if n <= 20 else 8
        bballs = [arb((k + 0.5) / nb, 0.5 / nb) for k in range(nb)]
    funs = [(lambda g, exact, bb=bb: f(g, arb(bb.mid()) if exact else bb)) for bb in bballs]

    def env(g):
        prod = arb(1)
        if track == 'RH':
            S = S_p(n_, eta, q, arb(2 * q) - arb(3) / 2)
            for l in range(1, 2 * q - 1):
                prod *= (g * g + (arb(l) + arb(1) / 2) ** 2).sqrt()
        else:
            S = S_p(n_, eta, q, 2 * q - 1)
            for l in range(1, 2 * q - 1):
                prod *= (g * g + l * l).sqrt()
        return (S / prod).upper()

    M = sup_tail(funs, env, T, 0.02 * n / float(eta.mid()), 0.02, 8)
    B = n_ / (cq * eta ** (2 * q - 1)) * M * R
    if track == 'U':
        B *= C_of(T)
    return B

# ---------------------------------------------------------------- log-scale windows
def node_geom(n):
    lo, hi = (arb(n - 1), arb(n + 1)) if n >= 3 else (arb(11) / 10, arb(3))
    return (lo.log() + hi.log()) / 2, (hi.log() - lo.log()) / 2


def G_series(s, terms=60):
    t = acb(1); df = arb(15); tot = t / df
    for k in range(1, terms):
        t = t * s / (2 * k)
        df = df * (2 * k + 5)
        tot += t / df
    S = s.abs_upper()
    nxt = (S / 2) ** terms / (arb(terms).gamma() * terms) / df
    e = arb(0, 2 * nxt.upper())
    return tot + acb(e, e)


def G(s):
    if s.abs_upper() < 4:
        return G_series(s)
    if s.real.upper() < 0:
        y = (-s).sqrt()
        return -((1 - 3 / (y * y)) * y.sin() + 3 * y.cos() / y) / (y * y * y)
    w = s.sqrt()
    return ((1 + 3 / s) * w.sinh() - 3 * w.cosh() / w) / (w * s)


class KB:
    name = 'KB'
    def __init__(self, alpha):
        self.alpha = arbF(Fr(alpha).limit_denominator(10 ** 6))
        self.I2 = self.alpha.bessel_i(2)
        self.pref = 2 * self.alpha ** 2 / self.I2
    def hatW(self, z):
        return self.pref * G(self.alpha ** 2 - z * z)
    def W(self, u):
        s = 1 - u * u
        return s * (self.alpha * s.sqrt()).bessel_i(2) / self.I2
    def env(self, g, d, track):
        xi = g * d
        if track == 'RH':
            Y2 = xi * xi - self.alpha ** 2
            if not Y2 > 0:
                return None
            Y = Y2.sqrt()
            return ((arb(1) / 4 + g * g) * self.pref * (1 + 3 / Y + 3 / Y ** 2) / Y ** 3).upper()
        Y2 = xi * xi - (d / 2) ** 2 - self.alpha ** 2
        if not Y2 > 0:
            return None
        Y = Y2.sqrt()
        return ((g * g + arb(3) / 4) * self.pref * (xi * d / (2 * Y)).cosh() * (1 + 3 / Y + 3 / Y ** 2) / Y ** 3).upper()


class GS:
    name = 'GS'
    def __init__(self, q):
        self.q = q
    def hatW(self, z):
        t = z / (2 * self.q)
        return (t.sin() / t) ** (2 * self.q) / self.q
    def W(self, u):
        q = self.q; m = 2 * q - 1; x = arb(q) * u; tot = arb(0)
        for k in range(2 * q + 1):
            v = x + q - k
            if v > 0:
                tot += (-1) ** k * comb(2 * q, k) * v ** m
            elif not v < 0:
                raise ValueError("ball straddles a knot")
        return tot / factorial(m)
    def env(self, g, d, track):
        q = self.q; xi = g * d
        if track == 'RH':
            return ((arb(1) / 4 + g * g) * (2 * q / xi) ** (2 * q) / q).upper()
        return ((g * g + arb(3) / 4) * (d / (4 * q)).cosh() ** (2 * q) * (2 * q / xi) ** (2 * q) / q).upper()


def window_bound(ker, n, T, R, track):
    c, d = node_geom(n)
    pref = arb(n).sqrt() * d / ker.W((arb(n).log() - c) / d)
    if track == 'U':
        pref *= (c / 2).exp()
    fac = R if track == 'RH' else C_of(T) * R
    e0 = ker.env(arb(T.lower()), d, track)
    if e0 is not None:
        b = pref * e0 * fac
        if b.upper() < 0.9 * HALF_GAP.lower():
            return b
    if track == 'RH':
        funs = [lambda g, exact: ((arb(1) / 4 + g * g) * ker.hatW(acb(g * d)).abs_upper()).upper()]
    else:
        na = 4
        aballs = [arb((k + 0.5) / (2 * na), 0.5 / (2 * na)) for k in range(na)]
        funs = [(lambda g, exact, a=a: ((g * g + arb(3) / 4) *
                 ker.hatW(acb(g * d, -(arb(a.mid()) if exact else a) * d)).abs_upper()).upper()) for a in aballs]
    M = sup_tail(funs, lambda g: ker.env(g, d, track), T, 0.2 / float(d.mid()), 0.5, 6)
    return pref * M * fac

# ---------------------------------------------------------------- fixed parameters
# Kaiser-Bessel parameter alpha for every node (fixed data, chosen offline).
KB_ALPHA = {
    (10, 'RH'): {2: 35.125, 3: 24.0, 4: 17.375, 5: 13.625, 6: 11.125, 7: 9.375, 8: 8.0, 9: 6.5, 10: 5.0},
    (10, 'U'): {2: 42.875, 3: 29.25, 4: 21.375, 5: 16.75, 6: 13.75, 7: 11.625, 8: 10.0, 9: 8.75, 10: 7.0},
    (100, 'RH'): {
        2: 458.75, 3: 316.625, 4: 233.0, 5: 184.75, 6: 153.125, 7: 130.75, 8: 114.125, 9: 101.25,
        10: 91.0, 11: 82.5, 12: 75.5, 13: 69.625, 14: 64.625, 15: 60.125, 16: 56.375, 17: 53.0,
        18: 50.0, 19: 47.25, 20: 44.875, 21: 42.625, 22: 40.625, 23: 38.875, 24: 37.25, 25: 35.625,
        26: 34.25, 27: 33.0, 28: 31.75, 29: 30.625, 30: 29.5, 31: 28.625, 32: 27.625, 33: 26.75,
        34: 26.0, 35: 25.25, 36: 24.5, 37: 23.75, 38: 23.125, 39: 22.5, 40: 21.875, 41: 21.375,
        42: 20.875, 43: 20.375, 44: 19.875, 45: 19.375, 46: 18.875, 47: 18.5, 48: 18.125,
        49: 17.75, 50: 17.375, 51: 17.0, 52: 16.625, 53: 16.25, 54: 16.0, 55: 15.625, 56: 15.375,
        57: 15.125, 58: 14.75, 59: 14.5, 60: 14.25, 61: 14.0, 62: 13.75, 63: 13.5, 64: 13.375,
        65: 13.125, 66: 12.875, 67: 12.625, 68: 12.5, 69: 12.25, 70: 12.125, 71: 11.875, 72: 11.75,
        73: 11.5, 74: 11.375, 75: 11.25, 76: 11.0, 77: 10.875, 78: 10.75, 79: 10.625, 80: 10.5,
        81: 10.375, 82: 10.125, 83: 10.0, 84: 9.875, 85: 9.75, 86: 9.625, 87: 9.5, 88: 9.375,
        89: 9.25, 90: 9.125, 91: 8.625, 92: 8.5, 93: 8.375, 94: 8.25, 95: 8.125, 96: 8.0, 97: 7.5,
        98: 7.75, 99: 7.625, 100: 7.5,
    },
    (100, 'U'): {
        2: 607.75, 3: 419.625, 4: 309.0, 5: 245.0, 6: 203.125, 7: 173.625, 8: 151.5, 9: 134.375,
        10: 120.75, 11: 109.625, 12: 100.375, 13: 92.5, 14: 85.875, 15: 80.0, 16: 75.0, 17: 70.5,
        18: 66.5, 19: 62.875, 20: 59.75, 21: 56.875, 22: 54.25, 23: 51.75, 24: 49.625, 25: 47.625,
        26: 45.75, 27: 44.0, 28: 42.375, 29: 40.875, 30: 39.5, 31: 38.125, 32: 36.875, 33: 35.75,
        34: 34.75, 35: 33.625, 36: 32.75, 37: 31.75, 38: 31.0, 39: 30.125, 40: 29.375, 41: 28.625,
        42: 27.875, 43: 27.25, 44: 26.625, 45: 26.0, 46: 25.375, 47: 24.875, 48: 24.25, 49: 23.75,
        50: 23.25, 51: 22.75, 52: 22.375, 53: 21.875, 54: 21.5, 55: 21.125, 56: 20.625, 57: 20.25,
        58: 19.875, 59: 19.625, 60: 19.25, 61: 18.875, 62: 18.625, 63: 18.25, 64: 18.0, 65: 17.625,
        66: 17.375, 67: 17.125, 68: 16.875, 69: 16.625, 70: 16.375, 71: 16.125, 72: 15.875,
        73: 15.625, 74: 15.375, 75: 15.125, 76: 15.0, 77: 14.75, 78: 14.5, 79: 14.375, 80: 14.125,
        81: 14.0, 82: 13.75, 83: 13.625, 84: 13.5, 85: 13.25, 86: 13.125, 87: 13.0, 88: 12.75,
        89: 12.625, 90: 12.5, 91: 12.375, 92: 12.25, 93: 12.0, 94: 11.875, 95: 11.75, 96: 11.125,
        97: 11.0, 98: 10.875, 99: 11.0, 100: 10.875,
    },
}

TABLE = [  # (N, certificate, track, K, parameter description)
    (10, 'XW', 'RH', 26, 'q=2'), (10, 'XW', 'U', 44, 'q=3'),
    (10, 'GS', 'RH', 26, 'q=2'), (10, 'GS', 'U', 43, 'q=3'),
    (10, 'KB', 'RH', 18, 'alpha per node'), (10, 'KB', 'U', 24, 'alpha per node'),
    (100, 'XW', 'RH', 926, 'q=3'), (100, 'XW', 'U', 1348, 'q=4'),
    (100, 'KB', 'RH', 582, 'alpha per node'), (100, 'KB', 'U', 825, 'alpha per node'),
]
Q_OF = {'q=2': 2, 'q=3': 3, 'q=4': 4}


def kb_alpha(N, track, n, T):
    return KB_ALPHA[(N, track)][n]


def certify(N, cert, track, K, desc, GAM, two_lambda1=TWO_LAMBDA1, check=True):
    T = GAM[K - 1]
    R = tail_mass(GAM, K, two_lambda1)
    worst = (arb(-1), None, None)
    for n in range(2, N + 1):
        if cert == 'XW':
            q = Q_OF[desc]
            b = book_B(n, q, T, R, track)
            if not b.upper() < 0.9 * HALF_GAP.lower():
                b = xw_bound(n, q, T, R, track)
            par = desc
        elif cert == 'GS':
            b = window_bound(GS(Q_OF[desc]), n, T, R, track); par = desc
        else:
            a = kb_alpha(N, track, n, T)
            b = window_bound(KB(a), n, T, R, track); par = f'alpha={a}'
        if check:
            assert b.upper() < HALF_GAP.lower(), f"[2,{N}] {cert} {track} K={K}: node {n} bound {b.upper().str(6)} >= half gap"
        if b.upper() > worst[0]:
            worst = (b.upper(), n, par)
    return worst


def main(mode):
    t0 = time.time()
    Ns = {'10': [10], '100': [100], 'all': [10, 100]}[mode]
    Kmax = max(K for (N, _, _, K, _) in TABLE if N in Ns)
    Kmax = max(Kmax, 60)
    GAM = zeta_ordinates(Kmax)
    print(f"zeros: first {Kmax} ordinates, gamma_K = {GAM[-1].str(12)}   ({time.time()-t0:.1f}s)")
    print(f"half gap (1/2)log 2 = {HALF_GAP.str(10)}")
    rows = []
    if 10 in Ns:
        # reproduction of the published thresholds (q = 3): K = 42 (RH), 60 (unconditional)
        for track, K in [('RH', 42), ('U', 60)]:
            T = GAM[K - 1]
            for KK in (K - 1, K):
                R = tail_mass(GAM, KK)
                w = max((book_B(n, 3, GAM[KK - 1], R, track).upper() for n in range(2, 11)))
                print(f"published certificate q=3 {track:2s} K={KK}: max_n B = {w.str(6)}")
            R = tail_mass(GAM, K)
            bs = [(book_B(n, 3, T, R, track).upper(), n) for n in range(2, 11)]
            b, n = max(bs)
            assert b < HALF_GAP.lower()
            rows.append((10, 'published (termwise)', track, K, 'q=3', n, b, 0.0))
    for (N, cert, track, K, desc) in TABLE:
        if N not in Ns:
            continue
        t1 = time.time()
        b, n, par = certify(N, cert, track, K, desc, GAM)
        dt = time.time() - t1
        print(f"[2,{N}] {cert} {track:2s} K={K}: all nodes pass; tightest node n={n} ({par}) bound {b.str(6)}   ({dt:.0f}s)", flush=True)
        rows.append((N, cert, track, K, desc, n, b, dt))
    names = {'XW': 'whole difference, x-uniform', 'GS': 'log-grid B-spline', 'KB': 'Kaiser-Bessel window'}
    print("\nSummary (uniform half-gap condition, all integer nodes of [2,N])")
    print(f"{'N':>4} {'certificate':30s} {'track':6s} {'K':>5}  {'params':15s} {'tightest':>8}  bound")
    for (N, cert, track, K, desc, n, b, dt) in rows:
        print(f"{N:>4} {names.get(cert, cert):30s} {track:6s} {K:>5}  {desc:15s} {('' if n is None else n):>8}  {'' if b is None else b.str(6)}")
    print(f"\ntotal time {time.time()-t0:.0f}s")


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else '10')
