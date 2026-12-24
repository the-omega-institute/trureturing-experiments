#!/usr/bin/env python3
"""Unconditional Guinand-Weil bound for the remaining spectral mass, and the unconditional explicit N_0.

Companion program of guinand-weil-mass-bound-unconditional.md (cited below as "the companion note") in this
directory.

R(T) is the sum of Re 1/(rho(1-rho)) over the nontrivial zeros rho with |Im rho| > T, with multiplicity.
Lemma U of the companion note (no RH): for delta in DELTAS and T >= delta + 500, with s0 = T - delta and
L0 = log(s0/(2 pi)) + 1,

    R(T) <= [ (Mbar/m)(1 + eta) L0/(pi s0) + NEG log(s0 + 2)/(1/4 + s0^2) ] / (1 - tau_delta(T)),
    tau_delta(T) = (1 + 3/(4 T^2)) [ I0(delta) + 4 I1(delta)/T + 4 I2(delta)/T^2 + J(T) ] / m,

where m <= int_{-400}^{400} K, Mbar >= int_R K, K = beta^2, beta(z) = prod_{j>=1} sinc(a z/2^j), a = 69/200,
I_n(delta) >= int_delta^inf y^n A(y) dy with A(y) = sup_{|eta|<=1/2} (Re K(y + i eta))_+,
J(T) >= 4 int_{T/2}^inf (1/4 + 4y^2) A(y) dy and NEG = 256 (G0 + M1 + c_tail)/m with
G0 >= int_0^inf nu, M1 >= int_0^inf y nu(y) dy, nu(y) = sup_{|eta|<=1/2} (Re K(y + i eta))_-.

Every constant is the end point of a ball enclosure (python-flint).  The extrema of the harmonic function Re K over
the rectangles [x, x + 1/16] x [-1/2, 1/2] are taken on their boundaries, which the program covers by balls.

The archived program explicit-truncation-per-zero-and-n0-certificate.py of this directory (SHA-256 checked below)
supplies the kernel beta, the Lemma C2 constants Mbar, Q and the eta check, and the functions of Theorem C; this
program copies the three functions of Theorem C that select the mass bound (Phi, lambda0, phi_tail_bound) and adds
the branch 'GWU'.  By default it is loaded from the directory of this program.

Usage:
    python3 guinand-weil-mass-bound-unconditional.py              all checks (about 3 min of CPU)
    python3 guinand-weil-mass-bound-unconditional.py --constants  constants, claim P, sample values and the two
                                                                  corollaries only
    python3 guinand-weil-mass-bound-unconditional.py --quick      as the default run without the consistency checks
    python3 guinand-weil-mass-bound-unconditional.py --orig PATH  location of
                                                                  explicit-truncation-per-zero-and-n0-certificate.py
Each check prints one line; the last line is "RESULT: as stated" (exit 0) or "RESULT: FAILED" (exit 1).
"""
import hashlib
import importlib.util
import math
import os
import sys
import time

import flint
from flint import arb, acb

HERE = os.path.dirname(os.path.abspath(__file__))
ORIG_SHA = 'ec5c320c07308d5821ce50825978b07a580d96c2938e71911327fe29c3ab5071'
FAILURES = []
T_START = time.time()

XTOP = 400            # the grid of the kernel covers [0, XTOP]; the envelope e^{a^2/12} P^2 beyond
NX = 16               # cells of width 1/NX
NV = 8                # each vertical edge {x} x [0, 1/2] in NV balls
NT = 2                # each top edge [x, x + 1/NX] x {1/2} in NT balls
GRID_PREC = 64        # working precision of the grid (every value is an end point of a ball)
DELTAS = (20, 25, 30, 35, 40, 50, 60, 80, 100, 150)
SMIN = 500            # Lemma U is stated for s0 = T - delta >= 500
TAIL_DELTA = 150      # delta used by the lam >= 60 majorant

# N_0 of Theorem C on the unconditional track with Lemma U ('GWU'); c -> N_0
TABLE_U = (1.5, 2, 3, 4, 6, 8, 16)
CMIN_U = 0.85
EXPECT_N0_U = {1.5: 16318, 2: 8674, 3: 6223, 4: 5665, 6: 5389, 8: 5346, 16: 5303}


def say(msg):
    print(msg, flush=True)


def ok(msg):
    say(f"[ok] {msg}" if not FAILURES else f"[not asserted after a failure] {msg}")


def check(cond, step, msg):
    if cond:
        return True
    FAILURES.append((step, msg))
    say(f"FAIL [{step}] {msg}")
    say("RESULT: FAILED")
    sys.exit(1)


def finish():
    if FAILURES:
        say("RESULT: FAILED")
        sys.exit(1)
    say("RESULT: as stated")
    sys.exit(0)


def elapsed():
    return f"{time.time() - T_START:.0f}s"


def load_orig(path):
    data = open(path, 'rb').read()
    h = hashlib.sha256(data).hexdigest()
    check(h == ORIG_SHA, 'provenance', f'SHA-256 of {path} is {h}, expected {ORIG_SHA}')
    spec = importlib.util.spec_from_file_location('etpz', path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    m.check, m.ok, m.finish = check, ok, finish          # one reporting channel
    return m


M = None              # the archived program, loaded in main()
PI = None
UC = {}               # constants of Lemma U


# ---------------------------------------------------------------------------------------------- the kernel grid
def reK_box(xm, xr, ym, yr):
    """Enclosure of Re K on the box [xm +- xr] + i [ym +- yr] (all four numbers are dyadic floats)."""
    z = acb(arb(xm, xr), arb(ym, yr))
    b = M.gw_beta(z)
    v = (b * b).real
    check(v.is_finite(), 'grid', f'non-finite enclosure of Re K at {xm} + i {ym}')
    return v


def kernel_grid():
    """For every cell [x_i, x_i + 1/NX] of [0, XTOP]: U_i >= max and L_i <= min of Re K over the rectangle
    [x_i, x_i + 1/NX] x [-1/2, 1/2].  Re K is harmonic, so both extrema lie on the boundary; Re K(x - i eta) =
    Re K(x + i eta) (beta has real Taylor coefficients), so the boundary values are those on the two vertical
    edges {x} x [0, 1/2] and on the top edge [x_i, x_i + 1/NX] x {1/2}."""
    t0 = time.time()
    old = flint.ctx.prec
    flint.ctx.prec = GRID_PREC
    n = XTOP * NX
    vlo, vhi = [], []
    for i in range(n + 1):
        lo = hi = None
        for k in range(NV):
            v = reK_box(i / NX, 0.0, (2 * k + 1) / (4 * NV), 1 / (4 * NV))
            l, h = v.lower(), v.upper()
            lo = l if lo is None or l < lo else lo
            hi = h if hi is None or h > hi else hi
        vlo.append(lo)
        vhi.append(hi)
    U, L = [], []
    for i in range(n):
        lo = vlo[i] if vlo[i] < vlo[i + 1] else vlo[i + 1]
        hi = vhi[i] if vhi[i] > vhi[i + 1] else vhi[i + 1]
        for k in range(NT):
            v = reK_box((i + (2 * k + 1) / (2 * NT)) / NX, 1 / (2 * NT * NX), 0.5, 0.0)
            l, h = v.lower(), v.upper()
            lo = l if l < lo else lo
            hi = h if h > hi else hi
        U.append(hi)
        L.append(lo)
    flint.ctx.prec = old
    return U, L, time.time() - t0


def cell_moment(i, k):
    """int over the cell [i/NX, (i+1)/NX] of y^k dy (exact)."""
    a, b = arb(i) / NX, arb(i + 1) / NX
    return (b ** (k + 1) - a ** (k + 1)) / (k + 1)


def envelope(X, k):
    """Upper bound of int_X^inf y^k e^{a^2/12} P(y)^2 dy >= int_X^inf y^k A and >= int_X^inf y^k nu."""
    return UC['EA'] * M.gw_crude(X, k)


def setup_U():
    """All constants of Lemma U."""
    if UC:
        return UC
    G = M.gw_setup()            # 2a < log 2, sinh 1 - 1 < 0.18, Mbar, m_delta, Q_delta, eta check of Lemma C2
    a = M.GW_A
    UC['EA'] = (a * a / 12).exp()
    t0 = time.time()
    m400 = arb((G['m'][150] + 2 * M.gw_K_int(150, XTOP)).lower())
    UC['m'] = m400
    UC['Mbar'] = G['Mbar']
    UC['epsbar'] = arb((G['Mbar'] / m400 - 1).upper())
    Q = arb(M.gw_Q(m400, SMIN).upper())
    s = arb(SMIN)
    L0 = (s / (2 * PI)).log() + 1
    rel = arb(19) / 72 / (s * s * L0) + PI * Q / L0
    check(rel < M.GW_ETA, 'Lemma U', f'lower-order terms at s0 = 500: {rel.str(5)} not below eta = 2e-6')
    UC.update(Q=Q, rel=rel, msecs=time.time() - t0)
    U, Lw, secs = kernel_grid()
    n = len(U)
    AP = [u if u > 0 else arb(0) for u in U]               # >= A on the cell
    NU = [(-l) if l < 0 else arb(0) for l in Lw]           # >= nu on the cell
    # positivity region: the first cell where Re K is not shown positive
    first = next((i for i in range(n) if not (Lw[i] > 0)), None)
    check(first is not None and first >= 15 * NX, 'grid', f'Re K not shown positive on [0, 15] x [-1/2, 1/2]')
    UC['xpos'] = arb(first) / NX
    # suffix sums of AP * moments
    mom = [[cell_moment(i, k) for i in range(n)] for k in range(3)]
    SA = [[arb(0)] * (n + 1) for _ in range(3)]
    for k in range(3):
        acc = arb(0)
        for i in range(n - 1, -1, -1):
            acc += AP[i] * mom[k][i]
            SA[k][i] = acc
    UC['SA'] = SA
    env = [envelope(XTOP, k) for k in range(3)]
    UC['env'] = env
    I = {}
    for d in (0,) + DELTAS:
        I[d] = tuple(arb((SA[k][d * NX] + env[k]).upper()) for k in range(3))
    UC['I'] = I
    G0 = arb((sum((NU[i] for i in range(n)), arb(0)) / NX + env[0]).upper())
    M1 = arb((sum((NU[i] * mom[1][i] for i in range(n)), arb(0)) + env[1]).upper())
    numax = max((NU[i] for i in range(n)), key=lambda x: float(x))
    imax = max(range(n), key=lambda i: float(NU[i]))
    ctail = UC['EA'] * a ** -6 / (5 * arb(SMIN) ** 4)       # s0 G(s0 + 10) for s0 >= 500
    SG = arb((G0 + M1 + ctail).upper())
    UC.update(G0=G0, M1=M1, SG=SG, ctail=ctail, NEGC=arb((256 * SG / m400).upper()), numax=numax,
              xnumax=arb(imax) / NX, gsecs=secs, cells=n, AP=AP, NU=NU)
    return UC


def J_U(T):
    """J(T) >= 4 int_{T/2}^inf (1/4 + 4 y^2) A(y) dy, valid for every point of the ball T (J decreases in T)."""
    X = arb(arb(T).lower()) / 2
    if X >= XTOP:
        return 4 * UC['EA'] * (M.gw_crude(X, 0) / 4 + 4 * M.gw_crude(X, 2))
    i0 = int((X * NX).floor().unique_fmpz())
    SA, env = UC['SA'], UC['env']
    return 4 * (SA[0][i0] / 4 + 4 * SA[2][i0] + env[0] / 4 + 4 * env[2])


def tau_U(T, d):
    T = arb(T)
    I0, I1, I2 = UC['I'][d]
    return (1 + arb(3) / (4 * T * T)) * (I0 + 4 * I1 / T + 4 * I2 / (T * T) + J_U(T)) / UC['m']


def neg_U(s0):
    return UC['NEGC'] * (s0 + 2).log() / (arb(1) / 4 + s0 * s0)


def u_model(Tf, d):
    """Float model of Lemma U (only the choice of delta depends on it)."""
    s0 = Tf - d
    I0, I1, I2 = (float(x) for x in UC['I'][d])
    tau = (I0 + 4 * I1 / Tf + 4 * I2 / Tf ** 2) / float(UC['m'])
    main = (1 + float(UC['epsbar'])) * (1 + 2e-6) * (math.log(s0 / (2 * math.pi)) + 1) / (math.pi * s0)
    return (main + float(UC['NEGC']) * math.log(s0 + 2) / s0 ** 2) / (1 - tau)


def u_pick_delta(Tf):
    best = None
    for d in DELTAS:
        if Tf - d <= SMIN:
            continue
        v = u_model(Tf, d)
        if best is None or v < best[0]:
            best = (v, d)
    check(best is not None, 'Lemma U', f'T = {Tf} is below the range of the bound')
    return best[1]


def R_upper_U(T, d=None):
    """Lemma U (no RH): the bound of the module docstring; the default delta minimizes the float model at T."""
    setup_U()
    T = arb(T)
    if d is None:
        d = u_pick_delta(float(T.lower()))
    s0 = T - d
    check(s0 > SMIN, 'Lemma U', f'T - delta = {s0.str(6)} not above {SMIN}')
    tau = tau_U(T, d)
    check(tau < 1, 'Lemma U', f'tau = {tau.str(5)} not below 1')
    main = UC['Mbar'] / UC['m'] * (1 + M.GW_ETA) * ((s0 / (2 * PI)).log() + 1) / (PI * s0)
    return (main + neg_U(s0)) / (1 - tau)


# ---------------------------------------------------------------------------------------------- proof checks
def positivity_claim():
    """Claim P of the companion note: for s0 >= 500, zeros with s0 <= |Im rho| <= T contribute >= 0.  Needs
    m >= (1 + 3/(4 s0^2)) [I0(0) + 4 I1(0)/s0 + 4 I2(0)/s0^2 + J(s0)]; the right side decreases in s0
    (J(s0) >= 4 int_{s0/2}^inf (1/4 + 4y^2) A)."""
    s = arb(SMIN)
    I0, I1, I2 = UC['I'][0]
    rhs = (1 + arb(3) / (4 * s * s)) * (I0 + 4 * I1 / s + 4 * I2 / (s * s) + J_U(s))
    check(rhs < UC['m'], 'claim P', f'm = {UC["m"].str(8)} not above {rhs.str(8)}')
    return rhs


def convexity_check():
    """Consistency of the convexity lemma (proved in the companion note): Re w''(x + i eta) > 0 on sample balls of
    [10, 10^4] x [-1/2, 1/2]; w(z) = 1/(1/4 + z^2), w'' = (6 z^2 - 1/2)/(1/4 + z^2)^3."""
    n = 0
    for x in [10 + k / 4 for k in range(0, 400)] + [10 ** (1 + k / 50) for k in range(0, 151)]:
        for e in range(-4, 5):
            z = acb(arb(x, 1 / 8), arb(e / 8, 1 / 16))
            u = arb(1) / 4 + z * z
            v = ((6 * z * z - arb(1) / 2) / u ** 3).real
            check(v > 0, 'convexity', f"Re w'' not shown positive at {x} + i {e / 8}")
            n += 1
    return n


def contour_identity_check(t=40, eta=0.3):
    """Consistency of the contour shift: int w(r) K(gamma - r) dr = int w(s + i eta) K(t - s) ds for
    gamma = t + i eta (|eta| < 1/2); the real part of the right side is the convolution of Re w(. + i eta) with K.
    Both integrals on [-450, 450]; beyond, |K| <= e^{a^2/12} P(410)^2 and the weight integrates to <= 2/449."""
    old = flint.ctx.prec
    flint.ctx.prec = 64
    ta, ea = arb(t), arb(eta)
    g = acb(ta, ea)

    def f1(r, analytic):
        return M.gw_beta(g - r) ** 2 / (acb(arb(1) / 4) + r * r)

    def f2(s, analytic):
        z = s + acb(0, ea)
        return M.gw_beta(ta - s) ** 2 / (acb(arb(1) / 4) + z * z)

    def integ(f):
        tot = acb(0)
        lo = -450
        while lo < 450:
            tot += acb.integral(f, lo, lo + 50)
            lo += 50
        return tot
    lhs, rhs = integ(f1), integ(f2)
    flint.ctx.prec = old
    tail = UC['EA'] * M.gw_P(410) ** 2 * arb(2) / 449
    diff = lhs - rhs
    check(lhs.is_finite() and rhs.is_finite(), 'contour', 'non-finite integral')
    check(abs(diff).lower() <= 2 * tail, 'contour', f'contour shift residual {diff.str(5)} above the tails')
    W = (1 / (acb(arb(1) / 4) + g * g)).real
    check(lhs.real > UC['m'] * W, 'contour', 'Re int w K(gamma - .) below m_400 Re w(gamma)')
    return lhs, rhs, W, diff


def H_value(t, eta, s0):
    """Enclosure of m H(gamma) = int_{|r| >= s0} w(r) Re K(gamma - r) dr = int_{s0}^inf w(r) Re[K(gamma - r) +
    K(gamma + r)] dr, gamma = t + i eta (t > 0): acb.integral of w(r) K(gamma - r) on [s0, t + 150]; beyond,
    |K(gamma - r)| <= e^{a^2/12} P(r - t)^2 and w(r) <= w(t + 150); the term K(gamma + r) is at most
    e^{a^2/12} P(s0 + t)^2 times int_{s0}^inf w <= 1/s0."""
    old = flint.ctx.prec
    flint.ctx.prec = 64
    g = acb(arb(t), arb(eta))

    def f(r, analytic):
        return M.gw_beta(g - r) ** 2 / (acb(arb(1) / 4) + r * r)
    tot = acb(0)
    lo, top = arb(s0), arb(t) + 150
    while lo < top:
        hi = lo + 50 if lo + 50 < top else top
        tot += acb.integral(f, lo, hi)
        lo = hi
    flint.ctx.prec = old
    tail1 = UC['EA'] * M.gw_crude(150, 0) / (arb(1) / 4 + (arb(t) + 150) ** 2)
    tail2 = UC['EA'] * M.gw_P(arb(s0) + t) ** 2 / s0
    v = tot.real + arb(0, (tail1 + tail2).upper())
    check(v.is_finite(), 'per-zero', 'non-finite H')
    return v


def per_zero_samples():
    """Consistency of the three per-zero inequalities of Lemma U at sample points (s0 = 500, delta = 30, T = 530):
      |t| > T:            H >= (1 - tau) Re w(gamma),
      s0 <= |t| <= T:     H >= 0,
      |t| < s0:           H >= -(1/m) w(s0) [G(s0 - |t|) + G(s0 + |t|)],  G(y) = int_y^inf nu,
    with G bounded by the grid sum of the cell bounds of nu plus the envelope."""
    s0, d = 500, 30
    T = s0 + d
    tau = tau_U(arb(T), d)
    m = UC['m']
    NU = UC['NU']
    n = len(NU)
    ratios = []
    for t in (531, 560, 800):
        for eta in (0, 0.49):
            H = H_value(t, eta, s0) / m
            W = (1 / (acb(arb(1) / 4) + acb(arb(t), arb(eta)) ** 2)).real
            check(H > (1 - tau) * W, 'per-zero', f'H < (1 - tau) Re w at t = {t}, eta = {eta}')
            ratios.append(float((H / W).lower()))
    for t in (500, 529.9):
        H = H_value(t, 0.49, s0)
        check(H > 0, 'per-zero', f'H not positive at t = {t}, eta = 0.49')
    lowest_neg = None
    for t in (475, 482, 490, 499):
        for eta in (0.3, 0.49):
            H = H_value(t, eta, s0) / m
            i0 = int(math.floor((s0 - t) * NX))
            Gb = sum((NU[i] for i in range(i0, n)), arb(0)) / NX + UC['env'][0]
            bound = -(1 / m) * (1 / (arb(1) / 4 + arb(s0) ** 2)) * (Gb + UC['env'][0])
            check(H > bound, 'per-zero', f'H below the nu bound at t = {t}, eta = {eta}')
            v = float((H * m * (arb(1) / 4 + arb(s0) ** 2)).lower())
            lowest_neg = v if lowest_neg is None or v < lowest_neg else lowest_neg
    return min(ratios), 1 - float(tau.upper()), lowest_neg


def corollary(d):
    """For T >= d + 500: R(T) <= C (log(T/2pi) + 1)/(pi (T - d)) with
    C = [(Mbar/m)(1 + eta) + pi NEG log(502) 500/((1/4 + 500^2) L0(500))]/(1 - tau_d(d + 500)).
    Valid because L0 <= log(T/2pi) + 1, tau_d decreases in T, and log(s0 + 2) s0/((1/4 + s0^2) L0(s0)) decreases
    for s0 >= 500."""
    s = arb(SMIN)
    L0 = (s / (2 * PI)).log() + 1
    negrel = PI * UC['NEGC'] * (s + 2).log() * s / ((arb(1) / 4 + s * s) * L0)
    tau = tau_U(arb(SMIN + d), d)
    C = (UC['Mbar'] / UC['m'] * (1 + M.GW_ETA) + negrel) / (1 - tau)
    return arb(C.upper()), negrel, tau


def zeros_consistency(K):
    """Consistency only: R(gamma_K) < Rbar_U(gamma_{K+1}) at the computed zeros (R(T) from the frozen total
    2 + gamma_E - log 4 pi, assuming that the first K zeros of acb.zeta_zeros are all zeros up to gamma_K)."""
    G = M.zeta_ordinates(K)
    R = M.tail_masses(G)
    worst, at, n = None, None, 0
    for k in range(1, len(G)):
        T = G[k]
        if not (T - DELTAS[0] > SMIN + 1):
            continue
        ub = R_upper_U(T)
        check(R[k] < ub, 'zeros', f'R(gamma_K) above Rbar_U(gamma_(K+1)) at K = {k}')
        v = ub / R[k]
        if worst is None or v.lower() < worst.lower():
            worst, at = v, k
        n += 1
    return n, worst, at, G[-1]


# ---------------------------------------------------------------------------------------------- Theorem C (copies)
def Phi(lam, c, track, count):
    """Copy of the archived Phi with the extra count 'GWU' (Lemma U, no RH); everything else unchanged."""
    N = lam.exp()
    ll = lam.log()
    if track == 'RH':
        half = (lam + ll + c) / 2
        g = (2 * PI * N * (lam + ll + c)).sqrt()
    else:
        half = lam + ll / 2 + c
        g = (4 * PI * N * (lam + ll / 2 + c)).sqrt()
    T = PI * N + g
    th = g / (2 * PI * N)
    if count == 'GWU':
        R = R_upper_U(T)
    elif count == 'GW':
        check(track == 'RH', 'N_0', 'Lemma C2 (the Guinand-Weil mass bound) needs RH')
        R = M.R_upper_GW(T)
    else:
        R = M.R_upper_frozen(T) if count == 'frozen' else M.R_upper(T)
    CT = (1 + 1 / (T * T)).sqrt() if track == 'U' else arb(1)
    W = T * T + (arb(1) / 4 if track == 'RH' else arb(3) / 4)
    nlo, nhi = 46 * lam, 46 * lam + 1
    co, si = th.cos(), th.sin()
    br = 1 / ((co - si).sqrt() * (2 * th).cos().sqrt()) + M.SQRT2 / (PI * nlo.sqrt() * (co - si).sqrt() * (co + si))
    ex = (-half * (1 - 3 * th)).exp()
    if track == 'RH':
        Mw = R * W * M.SQRT2 * br / (PI * N * si) * ex
    else:
        Mw = R * CT * W * M.SQRT2 * br / (PI * N.sqrt() * si * (co - si).sqrt()) * ex
    u = 2 * lam.sqrt()
    P = M.trunc_poly(1 / nlo, (PI / nlo).sqrt(), 1 / (PI * nlo).sqrt())
    kap = 1 / (PI * nlo).sqrt()
    if track == 'RH':
        Ew = R * 2 / PI.sqrt() * N * N * M.gauss_moment(M.pmul(P, [arb(1), kap / 2]), u)
    else:
        Ew = R * CT * 2 / PI.sqrt() * N ** arb(2.5) * M.gauss_moment(M.pmul(P, [arb(1), kap]), u)
    beta = 2 * (2 * lam.sqrt() + 1)
    t1 = arb(1) / 10
    s1, c1_, c2_ = t1.sin(), t1.cos(), (2 * t1).cos()
    Emax = ((2 * beta) ** 2 * s1 ** 2 + PI * (2 * t1).sin() * nhi + PI ** 2 * s1 ** 2 * (nhi / 6) ** 2) / (2 * c2_)
    Ap = M.narrow_prefactor(arb(2) if track == 'RH' else nhi, track)
    Mn = nhi * R * CT * W * (-t1 * T).exp() * Ap * Emax.exp()
    P2 = M.trunc_poly(arb(1) / 2, beta, 1 / beta)
    if track == 'RH':
        En = R * 2 * nhi ** arb(2.5) / beta * M.gauss_moment(M.pmul(P2, [arb(1), 1 / (2 * beta)]), u)
    else:
        En = R * CT * 2 * nhi ** 3 / beta * M.gauss_moment(M.pmul(P2, [arb(1), 1 / beta]), u)
    cond = ((lam > 1) and (th < arb(1) / 10) and (T > 2 / th) and (T > 20) and (nhi < N)
            and ((N / nlo).log() < g / 2 * (1 - nhi / N)))
    return Mw + Ew + Mn + En, dict(Mw=Mw, Ew=Ew, Mn=Mn, En=En, T=T, R=R), cond


def lambda0(c, track, count, step_den=500, top=60):
    """Copy of the archived lambda0 (calls the Phi above)."""
    m = top * step_den - 1
    ca = arb(c)
    while m > step_den:
        ball = (arb(m) / step_den).union(arb(m + 1) / step_den)
        ph, _, pre = Phi(ball, ca, track, count)
        M.finite(ph, 'N_0', f'Phi on [{m}, {m + 1}]/{step_den} ({track} c={c} {count})')
        if not (pre and ph < M.H0):
            why = (f'Phi on [{m}, {m + 1}]/{step_den} is {ph.str(6)}, not entirely below h0' if pre
                   else f'a precondition is not established on [{m}, {m + 1}]/{step_den}')
            return m + 1, why
        m -= 1
    return None, None


def phi_tail_bound(c, track, count):
    """Copy of the archived phi_tail_bound with the extra count 'GWU'.  Lemma U with delta = TAIL_DELTA:
    log(s0/2pi) + 1 <= num = lam + 1 - log 2 + 2 th, 1/s0 <= (1 + 2 delta/T)/T (T >= 2 delta), log(T + 2) <=
    lam + log 2pi + 2 th <= 2 num, so NEG log(s0 + 2) w(s0) <= rhoN num/(pi T) with
    rhoN = 2 pi NEG (1 + 2 delta/T)^2/T, and tau_delta(T) <= tau_delta(T_60).  Hence
    R_upper_U(T) <= main num (1 + rho)/(pi T), main = (Mbar/m)(1 + eta)/(1 - tau_delta(T_60)),
    rho = 2 delta/T + rhoN; rho and tau decrease in lam."""
    lam = arb(60)
    N = lam.exp()
    ll = lam.log()
    c = arb(c)
    if track == 'RH':
        Lam = lam + ll + c
        th = (Lam / (2 * PI * N)).sqrt()
        g = (2 * PI * N * Lam).sqrt()
    else:
        Lam = lam + ll / 2 + c
        th = (Lam / (PI * N)).sqrt()
        g = (4 * PI * N * Lam).sqrt()
    T = PI * N + g
    pre = ((th < arb(1) / 10) and (PI * N * th > 2) and (46 * lam + 1 < N)
           and ((N / (46 * lam)).log() < g / 2 * (1 - (46 * lam + 1) / N)))
    brh = 1 / ((1 - 2 * th).sqrt() * (1 - 2 * th * th).sqrt()) + M.SQRT2 / (PI * (46 * lam).sqrt() * (1 - 2 * th).sqrt())
    if count == 'GWU':
        setup_U()
        d = TAIL_DELTA
        s0 = T - d
        num = lam + 1 - arb(2).log() + 2 * th
        rhoN = 2 * PI * UC['NEGC'] * (1 + 2 * arb(d) / T) ** 2 / T
        rho = 2 * arb(d) / T + rhoN
        Br = num / (lam * Lam).sqrt()
        tau = tau_U(T, d)
        pre = (pre and (Br < 1) and (rho < arb(10) ** -10) and (s0 > SMIN) and (tau < arb(10) ** -6)
               and ((T + 2).log() < 2 * num))
        main = UC['Mbar'] / UC['m'] * (1 + M.GW_ETA) / (1 - tau)
        grow = 1 + rho
        Rfac = main * num * (1 + rho) / (PI * PI)        # R_upper_U(T) <= Rfac pi/T <= Rfac/N
    elif count == 'GW':
        check(track == 'RH', 'N_0 tail', 'Lemma C2 needs RH')
        M.gw_setup()
        d = M.GW_TAIL_DELTA
        s0 = T - d
        num = lam + 1 - arb(2).log() + 2 * th
        rho = 2 * arb(d) / T
        Br = num / (lam * Lam).sqrt()
        pre = pre and (Br < 1) and (rho < arb(10) ** -10) and (s0 > M.GW_SMIN)
        main = (1 + M.GW['eps'][d]) * (1 + M.GW_ETA)
        grow = 1 + rho
        Rfac = main * num * (1 + rho) / (PI * PI)
    elif count == 'H':
        Br = (lam + 1 - arb(2).log() + 2 * th) / (lam * Lam).sqrt()
        rho = arb('1.45') / N
        Ecap = M.E_count(arb('1.2') * PI * N)
        pre = pre and (Ecap < arb('1.45') * lam) and (Br < 1)
        grow, main = 1 + rho, arb(1)
        Rfac = (lam + 1 - arb(2).log() + 2 * th) * (1 + rho) / (PI * PI)
    else:
        Lf = (lam + PI.log() + 2 * th + 4 / (PI * N)) * (1 + 1 / (PI * N)) + 1
        pre = pre and (Lf / (lam * Lam).sqrt() < 1)
        grow, main = arb(1), 256 * PI
        Rfac = 256 * Lf / PI
    if track == 'RH':
        X = grow * (1 + 2 * th) * (1 + 1 / (4 * PI * PI * N * N)) * brh * (3 * th * Lam / 2).exp() / (1 - th * th / 6)
        Mw = 2 / PI.sqrt() * (-c / 2).exp() * main * X
    else:
        CT = (1 + 1 / (PI * PI * N * N)).sqrt()
        X = (grow * (1 + 2 * th) * (1 + 3 / (4 * PI * PI * N * N)) * CT * brh * (3 * th * Lam).exp()
             / ((1 - th * th / 6) * (1 - 2 * th).sqrt()))
        Mw = (2 / PI).sqrt() * (-c).exp() * main * X
    u = 2 * lam.sqrt()
    kap_k = lambda k: arb(1) if k <= 1 else (u * u) / (u * u - (k - 1))
    nlo = 46 * lam
    P = M.trunc_poly(1 / nlo, (PI / nlo).sqrt(), 1 / (PI * nlo).sqrt())
    kap = 1 / (PI * nlo).sqrt()
    if track == 'RH':
        poly = M.pmul(P, [arb(1), kap / 2])
        Ew = 2 / PI.sqrt() * Rfac * (-lam).exp() * sum((cf * kap_k(k) * u ** (k - 1) for k, cf in enumerate(poly)), arb(0))
    else:
        poly = M.pmul(P, [arb(1), kap])
        CT = (1 + 1 / (PI * PI * N * N)).sqrt()
        Ew = (2 / PI.sqrt() * Rfac * CT * (-lam / 2).exp()
              * sum((cf * kap_k(k) * u ** (k - 1) for k, cf in enumerate(poly)), arb(0)))
    beta = 2 * (2 * lam.sqrt() + 1)
    nhi = 46 * lam + 1
    t1 = arb(1) / 10
    s1, c2_ = t1.sin(), (2 * t1).cos()
    Emax = ((2 * beta) ** 2 * s1 ** 2 + PI * (2 * t1).sin() * nhi + PI ** 2 * s1 ** 2 * (nhi / 6) ** 2) / (2 * c2_)
    Ap = M.narrow_prefactor(arb(2) if track == 'RH' else nhi, track)
    CTn = (1 + 1 / (PI * PI * N * N)).sqrt() if track == 'U' else arb(1)
    Mn = (nhi * Rfac * PI * PI * N * (1 + 2 * th) * (1 + 3 / (4 * PI * PI * N * N)) * CTn * Ap
          * (Emax - t1 * PI * N).exp())
    P2 = M.trunc_poly(arb(1) / 2, beta, 1 / beta)
    if track == 'RH':
        poly2 = M.pmul(P2, [arb(1), 1 / (2 * beta)])
        En = Rfac * 2 * nhi ** arb(2.5) * beta * (-3 * lam).exp() * sum(
            (cf / (beta * beta) * kap_k(k) * u ** (k - 1) for k, cf in enumerate(poly2)), arb(0))
    else:
        poly2 = M.pmul(P2, [arb(1), 1 / beta])
        En = Rfac * CTn * 2 * nhi ** 3 * beta * (-3 * lam).exp() * sum(
            (cf / (beta * beta) * kap_k(k) * u ** (k - 1) for k, cf in enumerate(poly2)), arb(0))
    return Mw + Ew + Mn + En, dict(Mw=Mw, Ew=Ew, Mn=Mn, En=En, X=X), pre


def n0_table_U():
    res = {}
    for c in TABLE_U:
        m0, why = lambda0(c, 'U', 'GWU')
        check(m0 is not None, 'N_0', f'no lam_0 for U c={c}')
        lam0 = arb(m0) / 500
        fl = lam0.exp().floor().unique_fmpz()
        check(fl is not None, 'N_0', 'e^lam0 straddles an integer')
        N0 = int(fl) + 1
        ph, parts, _ = Phi(lam0, arb(c), 'U', 'GWU')
        tb, tparts, pre = phi_tail_bound(c, 'U', 'GWU')
        M.finite(tb, 'N_0 tail', f'majorant for U c={c}')
        check(pre, 'N_0 tail', f'preconditions at lam = 60 fail for U c={c}')
        check(tb < M.H0, 'N_0 tail', f'lam >= 60 majorant not below h0 for U c={c}')
        if EXPECT_N0_U:
            check(EXPECT_N0_U.get(c) == N0, 'N_0', f'U c={c}: N_0 = {N0}, expected {EXPECT_N0_U.get(c)}')
        T = parts['T']
        f = ((T / (2 * PI)).log() + 1) / (PI * T)
        ok(f"explicit N_0, Lemma U (no RH), U c={c}: lam_0 = {m0}/500, N_0 = ceil(e^lam_0) = {N0}; Phi(lam_0) = "
           f"{ph.str(6)} (Mw {parts['Mw'].str(3)}, Ew {parts['Ew'].str(3)}, Mn {parts['Mn'].str(3)}, "
           f"En {parts['En'].str(3)}); T_N0 = {T.str(8)}; Rbar_U/main there = {(parts['R'] / f).str(6)}; "
           f"lam >= 60 majorant {tb.str(6)} (factor X = {tparts['X'].str(8)}); below lam_0: {why}  ({elapsed()})")
        res[c] = N0
    tb, tparts, pre = phi_tail_bound(CMIN_U, 'U', 'GWU')
    M.finite(tb, 'N_0 tail', f'majorant for U c={CMIN_U}')
    check(pre and tb < M.H0, 'N_0 tail', f'lam >= 60 majorant not below h0 for U c={CMIN_U}')
    ok(f"explicit N_0, Lemma U, U: the lam >= 60 majorant at c = {CMIN_U} is {tb.str(8)} < h0 = {M.H0.str(8)} "
       f"(other three terms <= {M.fmt_up(tparts['Ew'] + tparts['Mn'] + tparts['En'])}); it decreases in c")
    return res


# ---------------------------------------------------------------------------------------------- report
def report_constants():
    G = M.GW
    ok(f"provenance: archived program SHA-256 {ORIG_SHA[:16]}...; python-flint {flint.__version__}, "
       f"{flint.ctx.prec}-bit working precision, grid at {GRID_PREC} bits  ({elapsed()})")
    ok(f"Lemma C2 constants reused (they use no RH): 2a = 69/100 < log 2; Mbar = {G['Mbar'].str(12)}; "
       f"m = m_400 = {UC['m'].str(12)} <= int_(-400)^400 K; Mbar/m - 1 <= {M.fmt_up(UC['epsbar'])}; Q <= "
       f"{M.fmt_up(UC['Q'])}; A + C' at s0 = 500 is {UC['rel'].str(4)} < eta = 2e-6  ({elapsed()})")
    rows = []
    for d in DELTAS:
        I0, I1, I2 = UC['I'][d]
        rows.append(f"delta {d}: I0 <= {M.fmt_up(I0, 4)}, I1 <= {M.fmt_up(I1, 3)}, I2 <= {M.fmt_up(I2, 3)}")
    ok(f"kernel grid on [0, {XTOP}] ({UC['cells']} cells of width 1/{NX}, boundary balls, {UC['gsecs']:.0f}s): "
       f"Re K > 0 on [0, {UC['xpos'].str(6)}] x [-1/2, 1/2]; " + "; ".join(rows))
    ok(f"negative part nu: G0 = int_0^inf nu <= {M.fmt_up(UC['G0'], 4)}, M1 = int_0^inf y nu <= "
       f"{M.fmt_up(UC['M1'], 4)}, largest cell bound {UC['numax'].str(4)} at x = {UC['xnumax'].str(6)}; "
       f"S_G = G0 + M1 + c_tail <= {M.fmt_up(UC['SG'], 4)}; NEG = 256 S_G/m <= {M.fmt_up(UC['NEGC'], 4)}")


def report_samples():
    rows = []
    for T in (1000, 2000, 5000, 20000, 10 ** 5, 10 ** 6):
        Ta = arb(T)
        b = R_upper_U(Ta)
        f = ((Ta / (2 * PI)).log() + 1) / (PI * Ta)
        d = u_pick_delta(float(T))
        bg = M.R_upper_GW(Ta)
        rows.append(f"T = {T}: delta {d}, tau = {M.fmt_up(tau_U(Ta, d), 3)}, Rbar_U/main = {(b / f).str(6)} "
                    f"(Lemma C2 under RH: {(bg / f).str(6)})")
    bf = M.R_upper_frozen(arb(5000))
    f5 = ((arb(5000) / (2 * PI)).log() + 1) / (PI * 5000)
    ok("Lemma U, values (main = (log(T/2pi) + 1)/(pi T)): " + "; ".join(rows)
       + f"; frozen unit-window count at T = 5000: {(bf / f5).str(5)} times main  ({elapsed()})")


def main():
    global M, PI
    args = sys.argv[1:]
    path = os.path.join(HERE, 'explicit-truncation-per-zero-and-n0-certificate.py')
    if '--orig' in args:
        path = args[args.index('--orig') + 1]
    M = load_orig(path)
    PI = M.PI
    setup_U()
    report_constants()
    rhs = positivity_claim()
    ok(f"claim P (zeros with s0 <= |Im rho| <= T contribute >= 0): m = {UC['m'].str(8)} > "
       f"(1 + 3/(4 s0^2)) [I0(0) + 4 I1(0)/s0 + 4 I2(0)/s0^2 + J(s0)] at s0 = 500, which is <= {rhs.str(6)}")
    report_samples()
    rows = []
    for d, cap in ((20, '1.0031'), (30, '1.0006')):
        C, negrel, tau = corollary(d)
        check(C < arb(cap), 'corollary', f'delta = {d}: C = {C.str(8)} not below {cap}')
        rows.append(f"T >= {d + 500}: R(T) <= {cap} (log(T/2pi) + 1)/(pi (T - {d})) (C <= {C.str(7)}; "
                    f"tau_{d}({d + 500}) <= {M.fmt_up(tau, 3)}, NEG part <= {M.fmt_up(negrel, 3)})")
    ok("corollaries of Lemma U (no RH): " + "; ".join(rows))
    if '--constants' in args:
        finish()
    if '--quick' not in args:
        n = convexity_check()
        ok(f"convexity (proved in the companion note; consistency only): Re w''(z) > 0 on {n} balls "
           f"covering sample points of "
           f"[10, 10^4] x [-1/2, 1/2]  ({elapsed()})")
        lhs, rhs_, W, diff = contour_identity_check()
        ok(f"contour shift (consistency only), gamma = 40 + 0.3 i: int w(r) K(gamma - r) dr = {lhs.real.str(10)} "
           f"+ ({lhs.imag.str(3)}) i and int w(s + 0.3 i) K(40 - s) ds = {rhs_.real.str(10)} + ({rhs_.imag.str(3)}) i "
           f"(difference {abs(diff).upper().str(2)}); the real part exceeds m_400 Re w(gamma) = {(UC['m'] * W).str(8)}  "
           f"({elapsed()})")
        lowest, onemtau, lneg = per_zero_samples()
        ok(f"per-zero inequalities of Lemma U at sample points (consistency only; s0 = 500, delta = 30): "
           f"H/Re w >= {lowest:.7f} > 1 - tau = {onemtau:.7f} at 6 points with |t| > T; H > 0 at 2 points with "
           f"s0 <= |t| <= T; H above the nu bound at 8 points with 475 <= |t| < s0, where in fact "
           f"m H/w(s0) >= {lneg:.4f}  ({elapsed()})")
        n, worst, at, top = zeros_consistency(1200)
        ok(f"zeros (consistency only): R(gamma_K) < Rbar_U(gamma_(K+1)) for the {n} indices K < 1200 with "
           f"gamma_(K+1) >= 521 (gamma_1200 = {top.str(10)}); smallest ratio Rbar_U/R = {worst.str(5)} at K = {at}  "
           f"({elapsed()})")
    n0_table_U()
    finish()


if __name__ == '__main__':
    main()
