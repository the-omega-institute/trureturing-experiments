"""Wide-kernel certificate for the truncated smooth explicit formula (Appendix M, "Kernels for the truncated
explicit formula").

Task.  For every integer node n in [2, N] decide from the first K zeta zeros whether n is a prime power, by proving
|Lambda(n) - Lambda_K(n)| <= B(n; K) < (1/2) log 2.  The inputs are the first K ordinates and the total spectral
mass 2 lambda_1 = 2 + gamma - log(4 pi) of the nontrivial zeros.

Kernel (node n; parameters sigma, L, Delta with n - L - Delta > 1):
    Q(z)   = (z/n)^2 exp(-(z-n)^2/(2 sigma^2)) sin(pi(z-n))/(pi(z-n))          (entire)
    phi(x) = chi(x) Q(x),  chi = 1 on [nl, nr], 0 off (a, b), a C^2 quintic step on the two transition intervals;
             a, nl, nr, b are the doubles nearest to n-L-Delta, n-L, n+L, n+L+Delta and enter exactly.
phi(n) = 1 and phi vanishes at every other integer, so the smooth explicit formula gives
    Lambda(n)/n = int (1/x - 1/(x^2(x^2-1))) phi dx - sum_rho Z(rho),     Z(rho) = int x^(rho-2) phi(x) dx.

Tail bound for one zero rho = beta + i gamma, gamma >= T > 0.  Write Z = M - E with
    M = int_0^inf x^(rho-2) Q dx,     E = int_0^inf x^(rho-2) (1-chi) Q dx.
  (i)  Two integrations by parts: rho(rho-1) E = int_0^inf x^rho ((1-chi)Q)'' dx, hence
       |rho(1-rho)| |E| <= eps_E := int_0^inf w(x) |((1-chi)Q)''(x)| dx,
       w(x) = x^(1/2) on the critical line, max(1, x) for 0 < beta < 1.
  (ii) Rotating (0, inf) to the ray arg z = theta, 0 < theta < pi/4:  |M| <= e^(-gamma theta) A(theta),
       A = n^-2 e^(Emax) r0^b min(1, 1/(pi n sin theta)) (sqrt(pi/a) + 1/(a r0)),
       a = cos(2 theta)/(2 sigma^2),  r0 = (n cos theta + pi sigma^2 sin theta)/cos(2 theta),
       Emax = a r0^2 - n^2/(2 sigma^2),  r0^b = r0^(1/2) on the critical line, max(1, r0) otherwise.
  So |rho(1-rho)| |Z| <= W(gamma) e^(-gamma theta) A(theta) + eps_E for every theta, with W = 1/4 + gamma^2 on the
  critical line and W = gamma^2 + 3/4 >= |rho(1-rho)| in the critical strip.
Certificate, with T = gamma_K, R(T) = 2 lambda_1 - 2 sum_{j<=K} 1/(1/4 + gamma_j^2), C(T) = sqrt(1 + T^-2):
    track RH (zeros beyond gamma_K on the critical line):  B(n; K) = n Smax R(T),
    track U  (only 0 < beta < 1 is used beyond gamma_K):   B(n; K) = n Smax C(T) R(T),
    Smax = sup_{gamma >= T} W(gamma) e^(-gamma theta(gamma)) A(theta(gamma)) + eps_E.
Both tracks use that the first K zeros are simple, on the critical line and exhaust 0 < Im rho <= gamma_K; the
ordinates come from acb.zeta_zeros.

Rigour.  eps_E: Arb enclosures of |((1-chi)Q)''| on cells covering the support of 1-chi up to n + t1, plus a
closed-form Gaussian tail beyond.  The supremum over gamma >= T: a geometric grid in gamma; on a cell [g, g'] with
the cell's theta the bound is W(g') e^(-g theta) A(theta); the grid stops at a point g >= 2/theta whose value is
below the running maximum, because W(gamma) e^(-gamma theta) decreases for gamma >= 2/theta.  The kernel parameters
are searched in floating point on a small grid; only the Arb values decide.  The thresholds below are values that
suffice for this family and this grid, not minima.

What is asserted.
  N = 10:    K = 13 (RH) and 15 (U) pass at every node, K - 1 fails at node 10 with the same parameters; the
             node-by-node thresholds on the grid are 4,4,5,6,7,9,10,12,13 (RH) and 5,5,6,7,9,10,12,13,15 (U).
  N = 100:   K = 199 (RH) and 213 (U).           N = 1000:  K = 2880 (RH) and 2954 (U).
  Lower bound for kernels supported in [n-1, n+1].  For such a kernel every bound of the form
  "supremum over all real gamma >= T, times R(T)" is at least 2 pi sqrt(n) R(T)/D (RH) and
  2 pi n C(T) R(T)/D (U), D = e^(dT) sqrt(2 pi T/d)/(1/4 + T^2) + 2/T, d = (1/2) log((n+1)/(n-1)).
  At node N this stays >= (1/2) log 2 for K <= 5 / 10 (N = 10), K <= 320 / 511 (N = 100), and for N = 1000 for
  K <= 7121 (RH) and for every K <= 9000 (U; no more zeros are computed).

Run with Python and python-flint 0.9.0:
    python explicit-truncation-wide-kernel-certificate.py N        (N = 10, 100 or 1000)
N = 10 takes about a minute, N = 100 a few seconds, N = 1000 about five minutes."""
import math, sys, time
import flint
from flint import arb, acb

flint.ctx.prec = 128
PI = arb.pi()
TWO_LAMBDA1 = 2 + arb.const_euler() - (4*PI).log()
HALF_GAP = arb(2).log()/2

# ------------------------------------------------------------------ zeros
def zeta_ordinates(K, log=None):
    old = flint.ctx.prec
    flint.ctx.prec = 200
    zs = []
    i = 1
    while i <= K:
        m = min(250, K - i + 1)
        zs.extend(z.imag for z in acb.zeta_zeros(i, m))
        i += m
        if log: log(f"  zeros {i-1}/{K}")
    flint.ctx.prec = old
    return [arb(g) for g in zs]

def tail_masses(GAM):
    """R_K for K = 0..len(GAM) as Arb balls."""
    out = [TWO_LAMBDA1]
    s = arb(0)
    for g in GAM:
        s += 2/(arb(1)/4 + g*g)
        out.append(TWO_LAMBDA1 - s)
    return out

# ------------------------------------------------------------------ main term (float for search)
def logA_f(n, s, th, track):
    c2 = math.cos(2*th)
    a = c2/(2*s*s)
    r0 = (n*math.cos(th) + math.pi*s*s*math.sin(th))/c2
    Em = a*r0*r0 - n*n/(2*s*s)
    J = math.sqrt(math.pi/a) + 1/(a*r0)
    rb = math.sqrt(r0) if track == 'RH' else max(1.0, r0)
    return Em + math.log(rb*J*min(1.0, 1/(math.pi*n*math.sin(th)))) - 2*math.log(n)

def W_f(g, track):
    return 0.25 + g*g if track == 'RH' else g*g + 0.75

def theta_opt(n, s, g, track):
    f = lambda th: -g*th + logA_f(n, s, th, track)
    lo, hi = 1e-6, 0.7
    for _ in range(60):
        m1 = lo + (hi - lo)*0.381966; m2 = hi - (hi - lo)*0.381966
        if f(m1) < f(m2): hi = m2
        else: lo = m1
    th = 0.5*(lo + hi)
    return th, f(th)

GRID = 0.003

def log_smax_f(n, s, T, track):
    best = -1e300; g = T
    while True:
        th, v = theta_opt(n, s, g, track)
        g2 = g*(1 + GRID)
        best = max(best, math.log(W_f(g2, track)) + v)
        if g >= 2/th and math.log(W_f(g, track)) + v < best:
            return best
        g = g2

# ------------------------------------------------------------------ main term (Arb, rigorous)
def A_arb(n, s, th, track):
    th = arb(th); n_ = arb(n); s = arb(s)
    c2 = (2*th).cos()
    a = c2/(2*s*s)
    r0 = (n_*th.cos() + PI*s*s*th.sin())/c2
    Em = a*r0*r0 - n_*n_/(2*s*s)
    J = (PI/a).sqrt() + 1/(a*r0)
    if track == 'RH':
        rb = r0.sqrt()
    else:
        rb = r0 if r0 > 1 else (arb(1) if r0 < 1 else arb(r0.upper()) + 1)
    mn = 1/(PI*n_*th.sin())
    if not (mn < 1):
        mn = arb(1)
    return Em.exp()*rb*J*mn/(n_*n_)

def W_arb(g, track):
    g = arb(g)
    return arb(1)/4 + g*g if track == 'RH' else g*g + arb(3)/4

def smax_arb(n, s, T, track):
    """Rigorous upper bound for sup_{g >= T} W(g) e^{-g theta(g)} A(theta(g)); T a float <= gamma_K."""
    best = arb(0); g = T
    while True:
        th, _ = theta_opt(n, s, g, track)
        th = float(th)
        A = A_arb(n, s, th, track)
        g2 = g*(1 + GRID)
        cell = W_arb(g2, track)*(-arb(g)*th).exp()*A
        if cell.upper() > best.upper():
            best = arb(cell.upper())
        here = W_arb(g, track)*(-arb(g)*th).exp()*A
        if g >= 2/th and here.upper() < best.upper():
            return best
        g = g2

# ------------------------------------------------------------------ truncation term eps_E (Arb)
def _S(u): return u**3*(10 - 15*u + 6*u*u)
def _S1(u): return 30*u*u*(1 - u)**2
def _S2(u): return 60*u - 180*u*u + 120*u**3

def f2_abs(x, n, s, a, nl, nr, b, region):
    """|((1-chi)Q)''(x)| enclosure, x an arb ball inside one region.
    The cut-off chi is defined by the exact doubles a < nl < nr < b:
    chi = S((x-a)/(nl-a)) on [a, nl], 1 on [nl, nr], S((b-x)/(b-nr)) on [nr, b], 0 elsewhere."""
    n_ = arb(n); t = x - n_
    p, p1, p2 = x*x/(n_*n_), 2*x/(n_*n_), 2/(n_*n_)
    G = (-t*t/(2*s*s)).exp(); G1 = -t/(s*s)*G; G2 = (t*t/s**4 - 1/(s*s))*G
    pt = PI*t
    sn, cs = pt.sin(), pt.cos()
    sc = sn/pt; s1 = (pt*cs - sn)/(PI*t*t); s2 = -PI*sn/t - 2*cs/(t*t) + 2*sn/(PI*t*t*t)
    Q = p*G*sc; Q1 = p1*G*sc + p*G1*sc + p*G*s1
    Q2 = p2*G*sc + p*G2*sc + p*G*s2 + 2*p1*G1*sc + 2*p1*G*s1 + 2*p*G1*s1
    if region == 'out':
        return arb(Q2.abs_upper())
    if region == 'left':
        D = arb(nl) - arb(a)
        u = (x - arb(a))/D; c, c1, c2 = _S(u), _S1(u)/D, _S2(u)/(D*D)
    else:
        D = arb(b) - arb(nr)
        u = (arb(b) - x)/D; c, c1, c2 = _S(u), -_S1(u)/D, _S2(u)/(D*D)
    val = (1 - c)*Q2 - 2*c1*Q1 - c2*Q
    return arb(val.abs_upper())

def cut_points(n, L, D):
    """Exact doubles a < nl < nr < b defining chi (see f2_abs)."""
    return float(n - L - D), float(n - L), float(n + L), float(n + L + D)

def eps_E_arb(n, s, L, D, track):
    """Rigorous upper bound of int_0^inf w(x) |((1-chi)Q)''(x)| dx."""
    a, nl, nr, b = cut_points(n, L, D)
    assert 1 < a < nl < n < nr < b
    sf = s; s = arb(s)
    t1 = (b - n) + 30*sf
    assert t1 >= 1
    xend = n + t1
    h_out = min(0.25, sf/10)
    h_tr = (nl - a)/100
    def integrate(lo, hi, region):
        tot = arb(0)
        hh = h_out if region == 'out' else h_tr
        k = max(1, int(math.ceil((hi - lo)/hh)))
        xs = [lo + (hi - lo)*i/k for i in range(k)] + [hi]
        for x0, x1 in zip(xs[:-1], xs[1:]):
            x = arb(x0).union(arb(x1))          # ball containing [x0, x1]
            f = f2_abs(x, n, s, a, nl, nr, b, region)
            wt = arb(x1).sqrt() if track == 'RH' else arb(max(1.0, x1))
            tot += f*wt*(arb(x1) - arb(x0))
        return tot
    tot = arb(0)
    tot += integrate(1e-9, a, 'out')       # chi = 0
    tot += integrate(a, nl, 'left')
    tot += integrate(nr, b, 'right')
    tot += integrate(b, xend, 'out')       # chi = 0
    # [0, 1e-9]: |Q''| <= 10 there (Q'' = O(1/n^2) + Gaussian-small terms), weight <= 1
    tot += arb(10)*arb(1e-9)
    # tail x >= xend (t >= t1 >= 1): w(x)|Q''| <= (1+n/t1)^3/n^2 (c0+c1+c2) t^5 e^{-t^2/(2 s^2)},
    # c0 = 2 + 1/s^2 + pi^2/3 + 2 pi, c1 = (4+pi)/s^2, c2 = 1/s^4;  int_{t1}^inf t^5 e^{-t^2/2s^2} = 4 s^6 e^{-u1}(u1^2+2u1+2)
    c0 = 2 + 1/(s*s) + PI*PI/3 + 2*PI; c1 = (4 + PI)/(s*s); c2 = 1/s**4
    u1 = arb(t1)**2/(2*s*s)
    tail = (1 + arb(n)/arb(t1))**3/arb(n)**2*(c0 + c1 + c2)*4*s**6*(-u1).exp()*(u1*u1 + 2*u1 + 2)
    tot += tail
    return arb(tot.upper())

# ------------------------------------------------------------------ parameters
def params(n, kap, ell, dl):
    s = kap*math.sqrt(n/math.pi)
    if (ell + dl)*s > (n - 1)*0.98:
        s = (n - 1)*0.98/(ell + dl)
    return s, ell*s, dl*s

def node_K_float(n, track, Rf, GAMf, prm):
    """Smallest K (float estimate) with B < half gap for these parameters."""
    s, L, D = prm
    eps = None
    def B(K):
        nonlocal eps
        T = GAMf[K-1]
        sm = math.exp(log_smax_f(n, s, T, track))
        if eps is None:
            eps = float(eps_E_arb(n, s, L, D, track).mid())
        v = n*(sm + eps)*Rf[K]
        if track == 'U':
            v *= math.sqrt(1 + T**-2)
        return v
    lo, hi = 1, len(GAMf)
    if B(hi) >= 0.3465735:
        return None
    while hi - lo > 1:
        m = (lo + hi)//2
        if B(m) < 0.3465735: hi = m
        else: lo = m
    return hi

def B_arb(n, track, K, GAM, RK, prm):
    s, L, D = prm
    T = math.nextafter(float(GAM[K-1].lower()), 0.0)
    assert arb(T) < GAM[K-1]
    sm = smax_arb(n, s, T, track)
    e = eps_E_arb(n, s, L, D, track)
    B = arb(n)*(sm + e)*RK[K]
    if track == 'U':
        B *= (1 + 1/(GAM[K-1]*GAM[K-1])).sqrt()
    return B, sm, e

GRIDS = [(k, l, d) for k in (0.8, 0.9, 1.0, 1.1, 1.2) for l in (3.0, 3.5, 4.0, 4.5) for d in (1.0, 1.5, 2.0)]
DEFAULT = (1.0, 4.0, 1.5)

def run(N, track, Kmax, GAM, RK, log):
    GAMf = [float(g.mid()) for g in GAM]
    Rf = [float(r.mid()) for r in RK]
    t0 = time.time()
    # 1. right end node: full parameter search
    best = None
    for (k, l, d) in GRIDS:
        prm = params(N, k, l, d)
        Kn = node_K_float(N, track, Rf, GAMf, prm)
        if Kn is not None and (best is None or Kn < best[0]):
            best = (Kn, (k, l, d), prm)
    Kn, kld, prm = best
    log(f"[{track} N={N}] float search at n=N: K={Kn} params(kappa,ell,delta)={kld} sigma,L,Delta={tuple(round(x,4) for x in prm)}")
    # rigorous: find K with B_arb < half gap (start at the float K, step up if needed)
    K = Kn
    while True:
        B, sm, e = B_arb(N, track, K, GAM, RK, prm)
        if B < HALF_GAP:
            break
        log(f"  arb B(N;{K}) = {B.str(8)} not below half gap, K+1")
        K += 1
    Bm, _, _ = B_arb(N, track, K-1, GAM, RK, prm)
    log(f"  arb at n=N: B(K-1={K-1}) = {Bm.upper().str(8)}  B(K={K}) = {B.upper().str(8)}  (Smax={sm.str(5)}, eps_E={e.str(5)})")
    # 2. all nodes at this K
    worst = (0, None)
    fails = []
    for n in range(2, N + 1):
        prm_n = params(n, *DEFAULT) if n != N else prm
        Bn, smn, en = B_arb(n, track, K, GAM, RK, prm_n)
        if not (Bn < HALF_GAP):
            ok = False
            for (k, l, d) in GRIDS:
                prm2 = params(n, k, l, d)
                Bn, smn, en = B_arb(n, track, K, GAM, RK, prm2)
                if Bn < HALF_GAP:
                    ok = True; break
            if not ok:
                fails.append(n)
        if Bn.upper() > worst[0]:
            worst = (float(Bn.upper()), n)
    log(f"  all nodes 2..{N} at K={K}: fails={fails}; largest B = {worst[0]:.6f} at n={worst[1]}; time {time.time()-t0:.0f}s")
    return K, fails

EXPECT = {(10, 'RH'): 13, (10, 'U'): 15, (100, 'RH'): 199, (100, 'U'): 213, (1000, 'RH'): 2880, (1000, 'U'): 2954}
NODES10 = {'RH': [4, 4, 5, 6, 7, 9, 10, 12, 13], 'U': [5, 5, 6, 7, 9, 10, 12, 13, 15]}
LOWER = {(10, 'RH'): 5, (10, 'U'): 10, (100, 'RH'): 320, (100, 'U'): 511, (1000, 'RH'): 7121, (1000, 'U'): 9000}


def narrow_lower(n, K, GAM, RK, track):
    """Lower bound for every supremum-times-mass certificate whose kernel is supported in [n-1, n+1]."""
    T = GAM[K-1]
    d = ((arb(n) + 1)/(arb(n) - 1)).log()/2
    D = (d*T).exp()*(2*PI*T/d).sqrt()/(arb(1)/4 + T*T) + 2/T
    if track == 'RH':
        return 2*PI*arb(n).sqrt()*RK[K]/D
    return 2*PI*arb(n)*(1 + 1/(T*T)).sqrt()*RK[K]/D


def node_thresholds(track, GAM, RK):
    out = []
    for n in range(2, 11):
        K = 1
        while not any(B_arb(n, track, K, GAM, RK, params(n, *g))[0] < HALF_GAP for g in GRIDS):
            K += 1
        out.append(K)
    return out


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    assert N in (10, 100, 1000)
    Kwide = {10: 120, 100: 600, 1000: 4200}[N]
    Klow = {10: 120, 100: 600, 1000: 9000}[N]
    log = lambda msg: print(msg, flush=True)
    t0 = time.time()
    GAM = zeta_ordinates(max(Kwide, Klow))
    log(f"zeros: {len(GAM)} ordinates, the last is {GAM[-1].str(12)}, {time.time()-t0:.0f}s")
    RK = tail_masses(GAM)
    for tr in ('RH', 'U'):
        K, fails = run(N, tr, Kwide, GAM[:Kwide], RK[:Kwide+1], log)
        assert K == EXPECT[(N, tr)] and not fails
    for tr in ('RH', 'U'):
        K0 = LOWER[(N, tr)]
        assert all(narrow_lower(N, K, GAM, RK, tr) > HALF_GAP for K in range(1, K0 + 1))
        nxt = narrow_lower(N, K0 + 1, GAM, RK, tr) if K0 + 1 <= len(GAM) else None
        assert nxt is None or nxt < HALF_GAP
        log(f"[{tr} N={N}] narrow kernels: the lower bound is above the half gap for all K <= {K0}"
            f" (at K = {K0}: {narrow_lower(N, K0, GAM, RK, tr).str(6)}"
            + (f", at K = {K0+1}: {nxt.str(6)})" if nxt is not None else "; more zeros were not computed)"))
    if N == 10:
        for tr in ('RH', 'U'):
            th = node_thresholds(tr, GAM, RK)
            assert th == NODES10[tr]
            log(f"[{tr} N=10] node-by-node thresholds for n = 2..10: {th}")
    log(f"all assertions passed, total {time.time()-t0:.0f}s")
