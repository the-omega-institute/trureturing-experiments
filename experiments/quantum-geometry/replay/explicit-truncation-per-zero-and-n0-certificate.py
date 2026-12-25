#!/usr/bin/env python3
"""Per-zero truncation certificates and an explicit N_0 for the wide kernel of the smooth explicit formula.

Companion program of explicit-truncation-per-zero-and-n0-certificate.md and of guinand-weil-mass-bound-under-rh.md
(Lemma C2).  It uses python-flint 0.9.0 (Arb ball arithmetic) and the Python standard library, and imports no
other file.

Setting (appendix M of the book, wide kernel)
---------------------------------------------
For an admissible kernel phi supported in (1, inf) the smooth explicit formula reads
    sum_m Lambda(m) phi(m)/m = int (1/x - 1/(x^2 (x^2-1))) phi(x) dx - sum_rho Z(rho),
    Z(rho) = int x^(rho-2) phi(x) dx.
Wide kernel at node n >= 2 with parameters (kappa, ell, delta):
    sigma = kappa sqrt(n/pi), L = ell sigma, Delta = delta sigma; if (ell+delta) sigma > 0.98 (n-1),
    sigma is reduced to 0.98 (n-1)/(ell+delta), so that the support stays in (1, inf);
    break points a < nl < n < nr < b: the doubles nearest n-L-Delta, n-L, n+L, n+L+Delta;
    Q(x) = (x/n)^2 exp(-(x-n)^2/(2 sigma^2)) sinc(pi (x-n)),  sinc(y) = sin(y)/y;
    chi  = S((x-a)/(nl-a)) on [a,nl], 1 on [nl,nr], S((b-x)/(b-nr)) on [nr,b], 0 elsewhere,
    S(u) = 10u^3 - 15u^4 + 6u^5;   phi = chi Q.
So phi(n) = 1 and phi(k) = 0 at every other integer k (checked for every kernel used).
R(T) = 2 lambda_1 - 2 sum_{gamma_j <= T} (1/4 + gamma_j^2)^(-1), 2 lambda_1 = 2 + gamma - log(4 pi);
C(T) = sqrt(1 + T^-2);  h0 = (1/2) log 2.

Per-zero certificate (Proposition B of the note)
------------------------------------------------
Assume the first K' positive ordinates are simple zeros on the critical line and exhaust (0, gamma_K']
(the zeros come from acb.zeta_zeros; this is the same assumption the book makes for the first K zeros).
For 0 <= K <= K':
    |Lambda(n) - Lambda_K(n)| <= B(n;K) = n [ D(K) + tau(K') ],
    abs : D = 2 sum_{K<j<=K'} min(b_j, |Z_j|)
    re  : D = 2 sum_{K<j<=K'} min(b_j, |Re Z_j|)        (a pair rho, conj(rho) contributes 2 Re Z exactly)
    sum : D = | sum_{K<j<=K'} 2 Re Z_j |                 (a zero whose integral is skipped enters as [-2b_j, 2b_j])
    b_j = e^{-gamma_j theta_j} A(theta_j) + eps_E/(1/4 + gamma_j^2)   (wide-kernel tail bound of appendix M, RH-track A)
    tau = (S*(gamma_K') + eps_E) R(gamma_K')                         (RH track)
        = (S*_U(gamma_K') + eps_E^U) C(gamma_K') R(gamma_K')         (unconditional track)
Z_j = Z(1/2 + i gamma_j) is enclosed by acb.integral after the substitution x = exp(v), v affine in u in
[0, 1]; the integrand is an entire function of u on each of the three pieces of phi.  S* is the sup of the
tail bound over gamma >= gamma_K' (geometric grid with a monotonicity stop).  The certificate of the
book (sup times mass at gamma_K, no per-zero part) is also used at every node; a node passes at K when one of
the certificate values is < h0 for one of the eight parameter sets PLIST.

Threshold of a node: the smallest K0 such that one parameter set gives B(n;K) < h0 for every K in [K0, K']
(for 'abs' and 're' B is nonincreasing in K; 'sum' is not, so the whole range is checked).  Threshold of
[2,N]: the smallest K0 such that every node passes for every K >= K0 (book certificate at K0, or the
per-zero certificate on [K0, K'] and the book certificate at K'; every node must pass the book certificate
at K').  Minimality: at K0 - 1 the node N (in general some node that fails there) is certified at that very
K by no parameter set and by neither certificate.  The check uses lower end points (values_lower,
book_cert_lower: b_j, S* and eps_E fixed; |Z_j|, Re Z_j and R at their lower end points; a zero whose integral is
skipped contributes 0, or -2 b_j for 'sum'), and each must lie strictly above h0.  Then no choice of
certificate and parameter set per K certifies every K >= K0 - 1.  The per-node thresholds on [2,10] are
checked the same way.  For 'sum' the program also prints a lower bound of the true error at K0 - 1 (tail
beyond gamma_600 bounded on the RH track).

Explicit N_0 (Theorem C of the note)
------------------------------------
Phi(lam) = Mw + Ew + Mn + En bounds the book's certificate at every node of [2, N], N = e^lam, for every K with
gamma_K >= T_N = pi N + g_N (wide branch n >= 46 lam with sigma^2 = n/pi, theta0 = g_N/(2 pi N); narrow
branch n < 46 lam with sigma = (n-1)/(2(2 sqrt(lam)+1)), theta = 0.1; L = 2 sigma sqrt(lam), Delta = sigma).
g_N = sqrt(2 pi N (lam + log lam + c)) (RH) or sqrt(4 pi N (lam + (log lam)/2 + c)) (unconditional).
The exponent g^2/(4 pi N) is written as (lam + log lam + c)/2 (RH) or lam + (log lam)/2 + c (unconditional):
this identity removes the interval dependency between g^2 and N.  Phi needs an upper bound of the remaining
mass R(T) for T >= T_N; it enters Phi only through the function R_upper_* that Phi calls, and the program
evaluates the table with three of them:
  * frozen count.  The theorem D5/S3/Weil/ZeroData/ExplicitLargeHeightZeroCount.
    zetaZeroConfig_large_count_explicit of trureturing (commit ed7705139e2027b78d8804afbffca46c0d5c41bc)
    states that for every real t with |t| >= 4 the nontrivial zeros with t < Im rho <= t + 1, counted with
    multiplicity, number at most 128 log(|t| + 3).  Unit windows above T and below -T, the inequality
    Re(1/(rho(1-rho))) <= 1/(Im rho)^2 and the decrease of log(x+4)/x^2 give, without RH, for T >= 4
        R(T) <= 256 [log(T+4)/T + log(T+4)/T^2 + (1/4) log(1 + 4/T)]                    (R_upper_frozen);
  * assuming (H), which is not proved here: |Nz(t) - F(t)| <= 0.224 log t + 0.556 log log t + 5.020 for
    t >= 900, where Nz(t) counts the zeros with 0 < Im rho <= t with multiplicity and
    F(t) = (t/2pi) log(t/(2 pi e)) + 7/8.  Lemma C1 of the note turns (H) into R_upper (no RH needed) and,
    on the RH track, into the lower bound R_lower.  Every output line that uses (H) says so;
  * Lemma C2 (RH track; proved in guinand-weil-mass-bound-under-rh.md from the frozen explicit formula
    D5/S3/Weil/Separator/UnconditionalExplicitFormula.explicitFormula_unconditional, the frozen zero data
    D5/S3/Weil/ZeroData/UnconditionalCanonicalZeroData.nonempty_zeroData and the frozen D5/S3/Zeros/GRH.
    riemannHypothesis, trureturing commit 5a7ca257b9e2907b107478209e5a5c1c0c282ca5): for delta in GW_DELTAS
    and T - delta >= 500,
        R(T) <= (1 + eps_delta)(1 + 2e-6) (log((T - delta)/2pi) + 1)/(pi (T - delta))           (R_upper_GW),
    eps_delta = Mbar/m_delta - 1, where m_delta <= int_{-delta}^{delta} beta^2 and Mbar >= int beta^2 are computed
    here by acb.integral, beta(z) = prod_{j >= 1} sinc(69 z/(200 2^j)); the default delta minimizes the bound.
For each of the three bounds, lam_0 is the smallest point of the grid lam = m/500 such that every ball
[m/500, (m+1)/500] up to 60 gives Phi < h0 with every precondition; lam >= 60 is covered by monotone majorants
evaluated at lam = 60.  N_0 = ceil(e^{lam_0}).

Suprema, infima and non-finite enclosures
-----------------------------------------
Every running supremum is the exact maximum of upper end points (up_max) and every running infimum the
exact minimum of lower end points (lo_min); no Python max/min or float key is applied to balls.  Every
enclosure that enters a supremum, an infimum, a sum of bounds or a comparison is checked with
is_finite() first (finite): a non-finite enclosure is a failed check, never a skipped cell.  A
comparison of balls that is not decided counts against the claim it would support: a node passes only
if its ball lies below h0, and a minimality claim needs a lower end point strictly above h0.

What is asserted (default run: about 2 minutes of CPU time on one core)
-------------------------------------------------------------------------
The default run prints one line "[ok] ..." per item below and ends with the line "RESULT: as stated".  A
failed check prints "FAIL [step] ..." and "RESULT: failed" and exits with code 1.  --verbose adds detail lines.
  * zeros: the first 620 ordinates from acb.zeta_zeros are strictly increasing;
  * consistency only: R(gamma_K) lies below the frozen-count bound for K <= 620, and the counting bound of
    (H) agrees with the first 620 zeros;
  * soundness at the nodes 10 and 100: an independent Gauss-Legendre enclosure of Z_j overlaps the
    acb.integral enclosure (three zeros), the sup bound dominates (1/4 + gamma^2)|Z| at the 20 zeros above
    gamma_K', the mass factor R(gamma_K') of tau(K') recomputed directly, and B(n;K) >= a rigorous lower
    bound of the true error; the explicit formula residual at n = 9, 10, 97, 100 meets [-n tau(600), n tau(600)]
    (an intersection test); the interpolation property of every kernel and b_j >= |Z_j| for every computed
    integral are checked wherever they are used;
  * Theorem A' and Corollary A4: spot checks of Sigma and of Lemma A3; min_{K <= 600} gamma_K R(gamma_K),
    attained at K = 1 only; n_0(eps) and the nodes that the first 600 zeros cover without a counting bound;
    the lower bound K >= 91 at the node 100; the eps_N factor and the N that the first 600 zeros cover;
    ||psi||_1 bounds; assuming (H), gamma_K R(gamma_K) >= 1.879 for every K > 600;
  * per-zero certificate: the per-node thresholds on [2,10] and the eleven thresholds of EXPECT_THRESHOLDS,
    with the true-error lower bound at K0 - 1 for the exact partial sum and, at K0, the consistency of the
    pass with that lower bound (E_low(K0) > h0 would expose a wrong pass criterion);
  * explicit N_0 with the frozen count (EXPECT_N0_FROZEN) and assuming (H) (EXPECT_N0), the lam >= 60
    majorant of every row, and the majorants at the smallest c quoted in the note;
  * Lemma C2 (the items of --gw below) and explicit N_0 with Lemma C2 (EXPECT_N0_GW).
The --gw mode uses the first 620 zeros: consistency checks of the digamma majorant (sample points), the constants
Mbar, m_delta, eps_delta, Q_delta and the bound eta = 2e-6 of the lower-order terms of Lemma C2, the frozen explicit
formula for one test function with the computed zeros (normalizations), the Jensen step at a window edge by an
independent quadrature, R(gamma_K) < R_upper_GW(gamma_{K+1}) at the computed zeros, and the N_0 table with Lemma C2.
The --gap mode uses the first GAP_KP = 5200 zeros: the threshold EXPECT_GAP of [2, GAP_N] = [2, 1546] on the RH
track ('abs'), with minimality at K0 - 1 and the book certificate at K' for every node.
The --n1000 mode uses the first 3200 zeros: the direct minimum of gamma_K R(gamma_K) over 600 < K <= 3200,
the nodes and the N that these zeros cover, the lower bound at the node 1000 and the thresholds on [2,1000].
It runs none of the soundness checks.

Usage
-----
  python3 explicit-truncation-per-zero-and-n0-certificate.py              # default run
  python3 explicit-truncation-per-zero-and-n0-certificate.py --n1000      # [2,1000], K' = 3200, about 6 minutes
  python3 explicit-truncation-per-zero-and-n0-certificate.py --n0         # the three N_0 tables only
  python3 explicit-truncation-per-zero-and-n0-certificate.py --gw         # Lemma C2 and its N_0 table, about 1 minute
  python3 explicit-truncation-per-zero-and-n0-certificate.py --gap        # [2,1546], K' = 5200, about 6 minutes of CPU
  python3 explicit-truncation-per-zero-and-n0-certificate.py --quick --mutate NAME [--keep-going]
                                                                          # control runs, see MUTATIONS
  python3 explicit-truncation-per-zero-and-n0-certificate.py --gw --mutate gw_NAME     # control runs of Lemma C2
Every mode accepts --verbose.
"""
import math
import sys
import time

import flint
from flint import arb, acb

flint.ctx.prec = 128
PI = arb.pi()
H0 = arb(2).log() / 2
TWO_L1 = 2 + arb.const_euler() - (4 * PI).log()
SQRT2 = arb(2).sqrt()

PLIST = [(1.0, 4.0, 1.5), (0.9, 3.5, 1.0), (1.0, 3.5, 1.0), (1.1, 4.0, 1.0),
         (0.9, 4.0, 1.5), (1.0, 4.5, 1.5), (0.8, 3.5, 1.0), (1.2, 4.0, 1.5)]
CUT = 1e-7          # integrate Z_j only when 2 n b_j exceeds this (affects tightness, not validity)

# expected thresholds: (N, variant, track, K') -> threshold of [2, N]
EXPECT_THRESHOLDS = {
    (10, 'abs', 'RH', 200): 5, (10, 'abs', 'U', 200): 5,
    (100, 'abs', 'RH', 214): 161, (100, 'abs', 'U', 214): 171,
    (100, 'abs', 'RH', 226): 161, (100, 'abs', 'U', 226): 161,
    (100, 're', 'RH', 226): 157, (100, 're', 'U', 226): 157,
    (100, 'sum', 'RH', 226): 154, (100, 'sum', 'U', 226): 155, (100, 'sum', 'U', 600): 154,
}
EXPECT_PERNODE10 = [1, 1, 1, 1, 2, 3, 4, 5, 5]          # nodes 2..10, 'abs', K' = 200, both tracks
EXPECT_A_N0 = {0.5: 467, 1.0: 88, 1.5: 32, 2.0: 15}          # n_0(eps) of Theorem A' with ||psi||_1 <= 1
EXPECT_CLASSC_100 = 91                                       # class-C lower bound at node 100 (eps = 0.95)
EXPECT_N1000 = {('abs', 'RH', 3200): 2693, ('abs', 'U', 3200): 2693}
GAP_N, GAP_KP = 1546, 5200                     # --gap: [2, GAP_N] on the RH track with K' = GAP_KP zeros
EXPECT_GAP = 4484                               # threshold of [2, GAP_N], RH track, 'abs', K' = GAP_KP
EXPECT_N0 = {('RH', 3): 5849, ('RH', 4): 2451, ('RH', 5): 1917, ('RH', 6): 1710, ('RH', 8): 1547,
             ('U', 1.5): 16286, ('U', 2): 8674, ('U', 3): 6223, ('U', 4): 5654, ('U', 6): 5389}
EXPECT_N0_FROZEN = {('RH', 16): 94278, ('RH', 17): 39498, ('RH', 18): 30947, ('RH', 20): 26161, ('RH', 24): 24392,
                    ('U', 8): 204483941, ('U', 9): 53650428, ('U', 10): 38339836, ('U', 12): 33065467,
                    ('U', 16): 32345971}
EXPECT_N0_GW = {('RH', 2.38): 113551, ('RH', 3): 5873, ('RH', 4): 2456, ('RH', 6): 1710, ('RH', 8): 1547,
                ('RH', 16): 1449, ('RH', 24): 1437}
TABLE_FROZEN = (('RH', (16, 17, 18, 20, 24)), ('U', (8, 9, 10, 12, 16)))
TABLE_H = (('RH', (3, 4, 5, 6, 8)), ('U', (1.5, 2, 3, 4, 6)))
TABLE_GW = (('RH', (2.38, 3, 4, 6, 8, 16, 24)),)
CMIN_FROZEN = (('RH', 15.76), ('U', 7.54))      # smallest c quoted in the note for the lam >= 60 majorant
CMIN_H = (('RH', 2.38), ('U', 0.85))
CMIN_GW = (('RH', 2.38),)
EXPECT_CLASSC_1000 = 2247                       # class-C lower bound at node 1000 (--n1000)
EXPECT_RANGE_600 = {0.5: 355, 1.0: 438, 1.5: 572, 2.0: 822}      # n_max(eps) covered by the first 600 zeros
EXPECT_RANGE_3200 = {0.5: 1412, 1.0: 1742, 1.5: 2272, 2.0: 3268}
EXPECT_EPSN = {600: 374, 3200: 1344}             # largest N with pi N - sqrt(8 pi N log N) < gamma_K

# control runs: each switch corrupts one input or one step (see the note, section "control runs")
MUTATIONS = {
    'mass_shift': 'tail mass of the per-zero certificate taken one zero too high (R(gamma_{K\'+1}))',
    'loose_criterion': 'a certificate value passes when it is < 1.05 h0 instead of < h0',
    'sigma_mismatch': 'the integrals Z_j use sigma * 0.97 while the analytic bounds use sigma',
    'sinc_freq': 'the kernel uses sinc(1.002 pi (x-n)) everywhere (no longer zero at other integers)',
    'drop_conj': 'the factor 2 of the conjugate pair is dropped in the abs/re sums',
    'theta_scale': 'b_j uses e^{-1.1 gamma theta} instead of e^{-gamma theta}',
    'drop_eps': 'b_j omits eps_E/(1/4 + gamma^2)',
    'index_slip': 'Z_j is integrated at gamma_{j+1} instead of gamma_j',
    'gw_wide_support': 'Lemma C2 uses a = 1.02 * 69/200, so that supp g = [-2a, 2a] meets log 2',
    'gw_mass_norm': 'Lemma C2 normalizes by the total mass Mbar instead of the central mass m_delta',
    'gw_two_sides': 'Lemma C2 drops the factor 2 of the two signs of r in the archimedean integral',
}
MUT = set()
KEEP_GOING = False
VERBOSE = False
FAILURES = []
T_START = time.time()


def out(msg):
    """Detail line, printed with --verbose."""
    if VERBOSE:
        print(msg, flush=True)


def ok(msg):
    """One line per asserted item, printed after all checks of the item.  After a failure (possible only with
    --keep-going) no item is reported as ok."""
    print(f"[ok] {msg}" if not FAILURES else f"[not asserted after a failure] {msg}", flush=True)


def check(cond, step, msg):
    """Record a check; stop with exit code 1 on the first failure unless --keep-going."""
    if cond:
        return True
    FAILURES.append((step, msg))
    print(f"FAIL [{step}] {msg}", flush=True)
    if not KEEP_GOING:
        print("RESULT: failed", flush=True)
        sys.exit(1)
    return False


def finish():
    out(f"total {elapsed()}")
    if FAILURES:
        print(f"RESULT: failed ({len(FAILURES)} checks)", flush=True)
        sys.exit(1)
    print("RESULT: as stated", flush=True)
    sys.exit(0)


def elapsed():
    return f"{time.time() - T_START:.0f}s"


def finite(x, step, msg):
    """An enclosure that enters a supremum, an infimum, a sum of bounds or a comparison must be finite."""
    check(x.is_finite(), step, f'non-finite enclosure: {msg}')
    return x


def up_max(a, b, step, msg):
    """Exact maximum of the upper end points of two finite balls (an exact point)."""
    finite(a, step, msg)
    finite(b, step, msg)
    au, bu = a.upper(), b.upper()
    return au if au >= bu else bu


def fmt_up(x, digits=2):
    """Decimal string with the given number of significant digits (default two) that is >= every point of the
    ball x (x > 0)."""
    u = arb(finite(x, 'print', 'fmt_up').upper())
    e = math.floor(math.log10(float(u)))
    m = int((u * arb(10) ** (digits - 1 - e)).upper().ceil().unique_fmpz())      # m 10^(e+1-digits) >= u
    while m >= 10 ** digits:
        m, e = -(-m // 10), e + 1
    if m < 10 ** (digits - 1):                       # float(u) rounded up across a power of 10
        return f"{m}e{e + 1 - digits}"
    s = str(m)
    return f"{s[0]}.{s[1:]}e{e}"


def fmt_down(x, places=3):
    """Decimal string with the given number of decimals that is <= every point of the ball x (x >= 0)."""
    lo = arb(finite(x, 'print', 'fmt_down').lower())
    k = int((lo * 10 ** places).lower().floor().unique_fmpz())          # k 10^-places <= lo
    return f"{k // 10 ** places}.{k % 10 ** places:0{places}d}"


def lo_min(xs, step, msg):
    """Exact minimum of the lower end points of finite balls, and the position of the first minimizer."""
    best, at = None, None
    for i, x in enumerate(xs):
        finite(x, step, msg)
        lo = x.lower()
        if best is None or lo < best:
            best, at = lo, i
    return best, at


# ---------------------------------------------------------------------------------------------- zeros
def zeta_ordinates(K):
    """First K ordinates as arb balls (computed at 200 bits, then rounded to the working precision)."""
    old = flint.ctx.prec
    flint.ctx.prec = 200
    out_ = []
    i = 1
    while i <= K:
        m = min(200, K + 1 - i)
        for z in acb.zeta_zeros(i, m):
            if not (z.real == arb(1) / 2):
                flint.ctx.prec = old
                check(False, 'zeros', f'zero {len(out_) + 1} is not returned on the critical line')
            out_.append(z.imag)
        i += m
    flint.ctx.prec = old
    G = [arb(g) for g in out_]
    for j in range(1, len(G)):
        check(G[j - 1] < G[j], 'zeros', f'ordinates not increasing at {j}')
    return G


def tail_masses(G):
    """R[K] = 2 lambda_1 - 2 sum_{j <= K} 1/(1/4 + gamma_j^2), K = 0..len(G)."""
    R = [TWO_L1]
    acc = arb(0)
    for g in G:
        acc += 2 / (arb(1) / 4 + g * g)
        R.append(TWO_L1 - acc)
    return R


# ---------------------------------------------------------------------------------------------- kernel
class Kernel:
    def __init__(self, n, kap, ell, dl, sigma_factor=1.0):
        s = kap * math.sqrt(n / math.pi)
        if (ell + dl) * s > 0.98 * (n - 1):
            s = 0.98 * (n - 1) / (ell + dl)
        L, D = ell * s, dl * s
        self.n, self.s = n, s
        self.a, self.nl, self.nr, self.b = float(n - L - D), float(n - L), float(n + L), float(n + L + D)
        check(1 < self.a < self.nl < n < self.nr < self.b, 'kernel', f'break points out of order at n={n}')
        self.n_, self.a_, self.nl_, self.nr_, self.b_ = arb(n), arb(self.a), arb(self.nl), arb(self.nr), arb(self.b)
        self.s_ = arb(s)
        self.s_int = arb(s * sigma_factor)        # sigma used inside the integrals (differs only under a mutation)
        self.freq = PI * arb('1.002') if 'sinc_freq' in MUT else PI


def S5(u):
    return u * u * u * (10 - 15 * u + 6 * u * u)


def phi_piece(z, ker, piece, s_=None):
    """phi on one piece ('L' = [a,nl], 'M' = [nl,nr], 'R' = [nr,b]) as an entire function of z."""
    s_ = ker.s_ if s_ is None else s_
    t = z - ker.n_
    Q = (z / ker.n_) ** 2 * (-(t * t) / (2 * s_ * s_)).exp() * (ker.freq * t).sinc()
    if piece == 'L':
        Q = Q * S5((z - ker.a_) / (ker.nl_ - ker.a_))
    elif piece == 'R':
        Q = Q * S5((ker.b_ - z) / (ker.b_ - ker.nr_))
    return Q


PIECES = (('a', 'nl', 'L'), ('nl', 'nr', 'M'), ('nr', 'b', 'R'))


def check_interpolation(ker):
    """phi(n) = 1 and |phi(k)| < 2^-90 at the other integers k in (a, b)."""
    def phi_at(x):
        piece = 'L' if x < ker.nl else ('R' if x > ker.nr else 'M')
        return phi_piece(arb(x), ker, piece)
    v = phi_at(ker.n)
    check(abs(v - 1) < arb(2) ** -90, 'interpolation', f'phi(n) != 1 at n={ker.n}')
    for k in range(math.floor(ker.a) + 1, math.ceil(ker.b)):
        if k != ker.n:
            check(abs(phi_at(k)) < arb(2) ** -90, 'interpolation', f'phi({k}) != 0 for the kernel at n={ker.n}')


def Z_int(ker, g, beta=None):
    """Enclosure of Z(beta + i g) = int x^(rho-2) phi(x) dx by acb.integral (u in [0,1] on each piece)."""
    bet = arb(1) / 2 if beta is None else arb(beta)
    w = acb(bet - 1, g)
    s_ = ker.s_int
    tot = acb(0)
    for lo, hi, pc in PIECES:
        A = getattr(ker, lo + '_').log()
        Bv = getattr(ker, hi + '_').log()
        h = Bv - A

        def f(u, analytic, A=A, h=h, pc=pc):
            v = A + h * u            # entire in u: the analytic flag needs no special handling
            return (w * v).exp() * phi_piece(v.exp(), ker, pc, s_)
        tot += h * acb.integral(f, 0, 1)
    return tot


_GL = {}


def Z_gauss_legendre(ker, g, m=30, rho=math.e):
    """Independent enclosure of Z(1/2 + i g): composite m-point Gauss-Legendre in x.  On a cell
    [c-h, c+h] the error is at most h * 8 M rho^(-2m) / (1 - 1/rho), M a bound of |f(c + h u)| on the
    Bernstein ellipse E_rho (Chebyshev coefficients |a_k| <= 2 M rho^-k; the rule is exact to degree
    2m-1; |E(T_k)| <= 4).  M is taken on the bounding box of the ellipse (one acb evaluation)."""
    if m not in _GL:
        _GL[m] = [arb.legendre_p_root(m, k, weight=True) for k in range(m)]
    rule = _GL[m]
    ea, eb = (rho + 1 / rho) / 2, (rho - 1 / rho) / 2
    s1 = acb(arb(-1.5), g)
    gf = float(g.mid())
    tot, err = acb(0), arb(0)
    for lo, hi, pc in PIECES:
        x0, x1 = getattr(ker, lo), getattr(ker, hi)
        hmax = 2.0 / (eb * (abs(gf) / x0 + math.pi + 1.0))
        k = max(1, int(math.ceil((x1 - x0) / (2 * hmax))))
        for i in range(k):
            ca = x0 + (x1 - x0) * i / k
            cb = x1 if i == k - 1 else x0 + (x1 - x0) * (i + 1) / k
            c = (arb(ca) + arb(cb)) / 2
            h = (arb(cb) - arb(ca)) / 2
            f = lambda x, pc=pc: (s1 * x.log()).exp() * phi_piece(x, ker, pc, ker.s_int)
            for (u, wgt) in rule:
                tot += h * wgt * f(acb(c + h * u))
            box = acb(arb(c.mid(), (h * ea).upper() + c.rad()), arb(0, (h * eb).upper()))
            M = f(box).abs_upper()
            finite(M, 'cross-quadrature', f'ellipse bound at n={ker.n}')
            err += h * 8 * arb(M) * arb(rho) ** (-2 * m) / (1 - 1 / arb(rho))
    e = arb(0, 1) * err.upper()
    return finite(acb(tot.real + e, tot.imag + e), 'cross-quadrature', f'Gauss-Legendre value at n={ker.n}')


# ---------------------------------------------------------------------------------------------- tail bound
def A_bound(ker, th, track):
    """A(theta) of the wide-kernel tail bound (appendix M): e^{Emax} r0^b min(1, 1/(pi n sin th)) (sqrt(pi/al) + 1/(al r0)) / n^2."""
    n_, s_ = ker.n_, ker.s_
    th = arb(th)
    c2 = (2 * th).cos()
    al = c2 / (2 * s_ * s_)
    r0 = (n_ * th.cos() + PI * s_ * s_ * th.sin()) / c2
    Em = al * r0 * r0 - n_ * n_ / (2 * s_ * s_)
    J = (PI / al).sqrt() + 1 / (al * r0)
    check(r0 > 1, 'tail bound', 'r0 <= 1')            # r0 >= n >= 2, so max(1, r0) = r0
    rb = r0.sqrt() if track == 'RH' else r0
    mn = 1 / (PI * n_ * th.sin())
    if not (mn < 1):
        mn = arb(1)            # min(1, x) <= 1 whatever the ball x
    return finite(Em.exp() * rb * J * mn / (n_ * n_), 'tail bound', f'A(theta) at n={ker.n} theta={th}')


def logA_float(ker, th, track):
    n, s = ker.n, ker.s
    c2 = math.cos(2 * th)
    al = c2 / (2 * s * s)
    r0 = (n * math.cos(th) + math.pi * s * s * math.sin(th)) / c2
    Em = al * r0 * r0 - n * n / (2 * s * s)
    J = math.sqrt(math.pi / al) + 1 / (al * r0)
    rb = math.sqrt(r0) if track == 'RH' else max(1.0, r0)
    return Em + math.log(rb * J * min(1.0, 1 / (math.pi * n * math.sin(th)))) - 2 * math.log(n)


def best_theta(ker, g, track):
    """argmin over theta in (0, 0.78) of -g theta + log A(theta), golden section in floats (any theta is valid)."""
    f = lambda t: -g * t + logA_float(ker, t, track)
    lo, hi = 1e-7, 0.78
    for _ in range(80):
        m1 = lo + (hi - lo) * 0.38196601125
        m2 = hi - (hi - lo) * 0.38196601125
        if f(m1) < f(m2):
            hi = m2
        else:
            lo = m1
    return 0.5 * (lo + hi)


def Wfun(g, track):
    g = arb(g)
    return arb(1) / 4 + g * g if track == 'RH' else g * g + arb(3) / 4


def sup_tail(ker, T, track, ratio=1.002):
    """Upper bound of sup_{gamma >= T} W(gamma) e^{-gamma theta} A(theta), theta chosen per cell.
    Cell [g, g ratio]: W(g ratio) e^{-g th} A(th) bounds the cell.  Stop at a cell start g >= 2/th once
    W(g) e^{-g th} A(th) is below the running maximum: for fixed th, W(gamma) e^{-gamma th} decreases
    on gamma >= 2/th, so the rest of the half-line is covered.  The running maximum is the exact maximum
    of the cells' upper end points; a non-finite cell or stop value is a failed check."""
    best = arb(0)
    g = float(T)
    while True:
        th = best_theta(ker, g, track)
        A = A_bound(ker, th, track)
        g2 = g * ratio
        cell = finite(Wfun(g2, track) * (-arb(g) * th).exp() * A, 'sup over gamma', f'cell at n={ker.n} g={g}')
        best = up_max(best, cell, 'sup over gamma', f'running maximum at n={ker.n} g={g}')
        here = finite(Wfun(g, track) * (-arb(g) * th).exp() * A, 'sup over gamma', f'stop value at n={ker.n} g={g}')
        if g >= 2 / th and here.upper() < best:
            return best
        g = g2


class Jet:
    """(f, f', f'') over arb balls (forward mode, second order)."""
    __slots__ = ('v', 'd', 'dd')

    def __init__(self, v, d=0, dd=0):
        self.v, self.d, self.dd = arb(v), arb(d), arb(dd)

    def __add__(self, o):
        o = o if isinstance(o, Jet) else Jet(o)
        return Jet(self.v + o.v, self.d + o.d, self.dd + o.dd)
    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.d, -self.dd)

    def __sub__(self, o):
        return self + (-(o if isinstance(o, Jet) else Jet(o)))

    def __rsub__(self, o):
        return Jet(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, Jet) else Jet(o)
        return Jet(self.v * o.v, self.d * o.v + self.v * o.d, self.dd * o.v + 2 * self.d * o.d + self.v * o.dd)
    __rmul__ = __mul__


def jet_exp(J):
    e = J.v.exp()
    return Jet(e, e * J.d, e * (J.dd + J.d * J.d))


def jet_sinc(J, freq):
    """sinc(freq u) for a jet u; near 0 the derivatives use |sinc'| <= 1/2, |sinc''| <= 1/3."""
    y = freq * J.v
    if y.contains(0) or float(abs(y).lower()) < 1.0:
        s0, s1, s2 = y.sinc(), arb(0, 0.5), arb(0, 1.0 / 3)
    else:
        sn, cs = y.sin(), y.cos()
        s0 = sn / y
        s1 = (y * cs - sn) / (y * y)
        s2 = -sn / y - 2 * cs / (y * y) + 2 * sn / (y * y * y)
    d, dd = freq * J.d, freq * J.dd
    return Jet(s0, s1 * d, s2 * d * d + s1 * dd)


def jet_trunc(x, ker, region):
    """Jet of (1 - chi) Q at the ball x; region 'out' (chi = 0), 'L' or 'R' (transition pieces)."""
    X = Jet(x, 1, 0)
    t = X - ker.n_
    Q = X * X * (1 / (ker.n_ * ker.n_)) * jet_exp(t * t * (-1 / (2 * ker.s_ * ker.s_))) * jet_sinc(t, ker.freq)
    if region == 'out':
        return Q
    if region == 'L':
        u = (X - ker.a_) * (1 / (ker.nl_ - ker.a_))
    else:
        u = (ker.b_ - X) * (1 / (ker.b_ - ker.nr_))
    return (1 - u * u * u * (10 - 15 * u + 6 * u * u)) * Q


def eps_E(ker, track, ntr=200):
    """Upper bound of int_0^inf w(x) |((1-chi)Q)''(x)| dx, w = sqrt(x) (RH) or max(1, x) (unconditional).
    Cells: Arb enclosure of the second derivative times w(right end) times the width; beyond
    X1 = b + 40 sigma a closed-form Gaussian-moment bound."""
    n, s = ker.n, ker.s
    hf = min(0.25, s / 8)

    def integ(lo, hi, region, h):
        k = max(1, int(math.ceil((hi - lo) / h)))
        tot = arb(0)
        for i in range(k):
            x0 = lo + (hi - lo) * i / k
            x1 = hi if i == k - 1 else lo + (hi - lo) * (i + 1) / k
            J = jet_trunc(arb(x0).union(arb(x1)), ker, region)
            finite(J.dd, 'eps_E', f'cell [{x0}, {x1}] at n={ker.n}')
            wt = arb(x1).sqrt() if track == 'RH' else arb(max(1.0, x1))
            tot += arb(J.dd.abs_upper()) * wt * (arb(x1) - arb(x0))
        return tot

    X1 = ker.b + 40 * s
    tot = (integ(0.0, ker.a, 'out', hf) + integ(ker.a, ker.nl, 'L', (ker.nl - ker.a) / ntr)
           + integ(ker.nr, ker.b, 'R', (ker.b - ker.nr) / ntr) + integ(ker.b, X1, 'out', hf))
    # x >= X1, t = x - n >= t1: |Q''| <= G(t) [p'' + 2p'(t/s^2 + pi/2) + p(t^2/s^4 + 1/s^2 + pi t/s^2 + pi^2/3)]
    # with p = (1+t/n)^2 <= cc^2 t^2, p' <= 2 cc t/n, p'' = 2/n^2 <= 2 t^2/(t1 n)^2, cc = 1/t1 + 1/n
    t1, n_, s_ = arb(X1 - n), ker.n_, ker.s_
    cc = 1 / t1 + 1 / n_
    c2 = (2 / (t1 * n_) ** 2 + 2 * (2 * cc / n_) * (PI / 2) / t1 + 2 * (2 * cc / n_) / s_ ** 2
          + cc * cc * (1 / s_ ** 2 + PI ** 2 / 3))
    c3 = cc * cc * PI / s_ ** 2
    c4 = cc * cc / s_ ** 4
    wfac = (n_ / (t1 * t1) + 1 / t1).sqrt() if track == 'RH' else (n_ / t1 + 1)
    u = t1 / s_
    tail = wfac * (c2 * s_ ** 4 * mills(3, u) + c3 * s_ ** 5 * mills(4, u) + c4 * s_ ** 6 * mills(5, u))
    return arb(finite(tot + tail, 'eps_E', f'total at n={ker.n}').upper())


def mills(k, u):
    """Upper bound of int_u^inf y^k e^{-y^2/2} dy, u > 0 (exact recursion, Mills bound for k = 0)."""
    e = (-u * u / 2).exp()
    if k == 0:
        return e / u
    if k == 1:
        return e
    return u ** (k - 1) * e + (k - 1) * mills(k - 2, u)


# ---------------------------------------------------------------------------------------------- certificates
class NodeCert:
    """All certificate pieces for one node n and one parameter set; integrals are cached."""

    def __init__(self, n, par, Z0):
        self.n, self.par = n, par
        self.G, self.R = Z0
        self.ker = Kernel(n, *par, sigma_factor=0.97 if 'sigma_mismatch' in MUT else 1.0)
        check_interpolation(self.ker)
        self._eps, self._tail, self._book_cert, self._ban, self._Z = {}, {}, {}, {}, {}
        self._tail_lo, self._book_cert_lo = {}, {}

    def eps(self, tr):
        if tr not in self._eps:
            self._eps[tr] = eps_E(self.ker, tr)
        return self._eps[tr]

    def tail(self, tr, Kp):
        if (tr, Kp) not in self._tail:
            T1 = float(self.G[Kp - 1].lower()) - 1e-9
            check(arb(T1) < self.G[Kp - 1], 'sup over gamma', 'start of the sup range above gamma_K\'')
            Rk = self.R[Kp + (1 if 'mass_shift' in MUT else 0)]
            t = (sup_tail(self.ker, T1, tr) + self.eps(tr)) * Rk
            if tr == 'U':
                t = t * (1 + 1 / (arb(T1) * arb(T1))).sqrt()
            finite(t, 'tail', f'tau at n={self.n}')
            self._tail[(tr, Kp)] = arb(t.upper())
            self._tail_lo[(tr, Kp)] = arb(t.lower())
        return self._tail[(tr, Kp)]

    def tail_lower(self, tr, Kp):
        """Lower end point of the same tau(K') (S* and eps_E fixed; R and C at their lower end points)."""
        self.tail(tr, Kp)
        return self._tail_lo[(tr, Kp)]

    def book_cert(self, K, tr):
        """Book certificate at T = gamma_K: n (S*(gamma_K) + eps_E) R(gamma_K) [C(gamma_K)]."""
        if (tr, K) not in self._book_cert:
            T = float(self.G[K - 1].lower()) - 1e-9
            check(arb(T) < self.G[K - 1], 'sup over gamma', 'start of the sup range above gamma_K')
            t = (sup_tail(self.ker, T, tr) + self.eps(tr)) * self.R[K]
            if tr == 'U':
                t = t * (1 + 1 / (arb(T) * arb(T))).sqrt()
            t = finite(arb(self.n) * t, 'book certificate', f'n={self.n} K={K}')
            self._book_cert[(tr, K)] = arb(t.upper())
            self._book_cert_lo[(tr, K)] = arb(t.lower())
        return self._book_cert[(tr, K)]

    def book_cert_lower(self, K, tr):
        """Lower end point of the same book certificate (S* and eps_E fixed; R and C at their lower end points)."""
        self.book_cert(K, tr)
        return self._book_cert_lo[(tr, K)]

    def ban(self, j):
        if j not in self._ban:
            g = self.G[j - 1]
            th = best_theta(self.ker, float(g.mid()), 'RH')
            A = A_bound(self.ker, th, 'RH')
            e = arb(0) if 'drop_eps' in MUT else self.eps('RH') / (arb(1) / 4 + g * g)
            sc = arb('1.1') if 'theta_scale' in MUT else arb(1)
            self._ban[j] = arb(finite((-(g * th * sc)).exp() * A + e, 'b_j', f'n={self.n} j={j}').upper())
        return self._ban[j]

    def integrated(self, j):
        return 2 * self.n * float(self.ban(j).upper()) > CUT

    def Z(self, j):
        if j not in self._Z:
            jj = j + (1 if 'index_slip' in MUT else 0)
            z = finite(Z_int(self.ker, self.G[jj - 1]), 'integral', f'Z_j at n={self.n} j={j}')
            check(abs(z).lower() <= self.ban(j).upper(), 'b_j >= |Z_j|',
                  f'analytic bound below the integral at n={self.n} {self.par} j={j}')
            self._Z[j] = z
        return self._Z[j]

    def term(self, j, variant):
        """Contribution of zero j to D: an arb upper bound (abs, re) or an enclosure of 2 Re Z_j (sum)."""
        an = self.ban(j)
        if variant == 'sum':
            return 2 * self.Z(j).real if self.integrated(j) else arb(0, 1) * (2 * an)   # [-2 b_j, 2 b_j]
        if not self.integrated(j):
            return an
        z = self.Z(j)
        v = arb(abs(z).upper()) if variant == 'abs' else arb(abs(z.real).upper())
        return v if v < an else an

    def values(self, tr, variant, Kp, Kstop):
        """B(n;K) for K = Kp, Kp-1, ..., stopping after the first K >= Kstop with B(K) >= h0 (or at Kstop)."""
        conj = 1 if 'drop_conj' in MUT else 2
        n_ = arb(self.n)
        tau = self.tail(tr, Kp)
        acc = arb(0)
        res = {}
        K = Kp
        while True:
            if variant == 'sum':
                B = arb((n_ * (arb(abs(acc).upper()) + tau)).upper())
            else:
                B = arb((n_ * (conj * acc + tau)).upper())
            res[K] = finite(B, 'per-zero certificate', f'n={self.n} K={K}')
            if not passes(B) or K == Kstop:
                return res
            acc += self.term(K, variant)
            K -= 1

    def values_lower(self, tr, variant, Kp, Kstop):
        """Lower end points of n [D(K) + tau(K')] for K = Kp, ..., Kstop, for the exact D of Proposition B:
        b_j, S* and eps_E are the numbers used by values(); |Z_j|, |Re Z_j|, Re Z_j and R(gamma_K') enter at their
        lower end points, and a zero that is not integrated contributes 0 (abs, re) or at least -2 b_j (sum).
        A value above h0 here shows that the certificate fails at that K whatever the rounding."""
        conj = 1 if 'drop_conj' in MUT else 2
        n_ = arb(self.n)
        tau = self.tail_lower(tr, Kp)
        acc, skip = arb(0), arb(0)
        res = {}
        for K in range(Kp, Kstop - 1, -1):
            D = (arb(abs(acc).lower()) - skip) if variant == 'sum' else conj * acc
            res[K] = finite(n_ * (D + tau), 'per-zero certificate', f'lower end at n={self.n} K={K}').lower()
            if K > Kstop:
                if self.integrated(K):
                    z = self.Z(K)
                    acc += (2 * z.real if variant == 'sum' else
                            arb(abs(z).lower()) if variant == 'abs' else arb(abs(z.real).lower()))
                elif variant == 'sum':
                    skip += 2 * self.ban(K)
        return res

    def value_at(self, tr, variant, Kp, K):
        """B(n;K) at exactly this K (no early stop)."""
        conj = 1 if 'drop_conj' in MUT else 2
        acc = sum((self.term(j, variant) for j in range(K + 1, Kp + 1)), arb(0))
        D = arb(abs(acc).upper()) if variant == 'sum' else conj * acc
        return arb(finite(arb(self.n) * (D + self.tail(tr, Kp)), 'per-zero certificate', f'n={self.n} K={K}').upper())


def passes(B):
    return B < (H0 * arb('1.05') if 'loose_criterion' in MUT else H0)


class Run:
    """Cache of NodeCert objects for one list of zeros."""

    def __init__(self, Z0):
        self.Z0 = Z0
        self.cache = {}

    def cert(self, n, par):
        if (n, par) not in self.cache:
            self.cache[(n, par)] = NodeCert(n, par, self.Z0)
        return self.cache[(n, par)]

    def node_threshold(self, n, tr, variant, Kp):
        """min over PLIST of the smallest K0 with B(n;K) < h0 for all K in [K0, Kp]; also the best row."""
        best = None
        rows = []
        for par in PLIST:
            c = self.cert(n, par)
            vals = c.values(tr, variant, Kp, 0)
            K = min(vals)
            thr = (K if passes(vals[K]) else K + 1)
            thr = None if thr > Kp else thr
            rows.append((par, thr, vals))
            if thr is not None and (best is None or thr < best[1]):
                best = (par, thr, vals)
        return best, rows

    def strict_fail_at(self, n, tr, variant, Kp, K):
        """Node n is certified at this K by no parameter set and by neither certificate: for every set the
        lower end points of the per-zero value at K and (K >= 1) of the book certificate at K are strictly above
        h0. Any undecided comparison returns False."""
        for par in PLIST:
            c = self.cert(n, par)
            if K >= 1 and not (c.book_cert_lower(K, tr) > H0):
                return False
            if not (c.values_lower(tr, variant, Kp, K)[K] > H0):
                return False
        return True

    def node_passes_from(self, n, tr, variant, Kp, K0):
        """Does some parameter set certify every K in [K0, Kp] at node n (book certificate or per-zero)?"""
        for par in PLIST:
            c = self.cert(n, par)
            if K0 >= 1 and passes(c.book_cert(K0, tr)):
                return 'book'
            vals = c.values(tr, variant, Kp, K0)
            if min(vals) == K0 and passes(vals[K0]):
                return 'per-zero'
        return None

    def uniform(self, N, tr, variant, Kp, label, expected):
        t0 = time.time()
        te = ''
        best, rows = self.node_threshold(N, tr, variant, Kp)
        for par, thr, vals in rows:
            if thr is None:
                out(f"    node {N} {par}: no K <= K'={Kp} passes")
            else:
                prev = vals.get(thr - 1)
                out(f"    node {N} {par}: threshold {thr}, B({thr}) = {vals[thr].str(8)}, "
                    f"B({thr - 1}) = {'-' if prev is None else prev.str(8)}")
        check(best is not None, label, f'node {N} never passes')
        Ku = best[1]
        witness = [N]
        while True:
            fails, nper = [], 0
            for n in range(2, N):
                how = self.node_passes_from(n, tr, variant, Kp, Ku)
                if how is None:
                    fails.append(n)
                elif how == 'per-zero':
                    nper += 1
            if not fails:
                break
            out(f"    K={Ku}: nodes {fails} fail, trying K={Ku + 1}")
            witness = fails
            Ku += 1
        # minimality: at K0 - 1 some witness node is certified at that very K by no parameter set and by
        # neither certificate, with lower end points strictly above h0 (an undecided comparison counts against
        # minimality); then no choice of certificates per K can certify every K >= K0 - 1.
        check(any(self.strict_fail_at(w, tr, variant, Kp, Ku - 1) for w in witness), label,
              f'no node of {witness} fails strictly at K = {Ku - 1}: threshold {Ku} not shown minimal')
        smallest = smallest_lo = None
        if witness == [N]:
            for par in PLIST:
                b = self.cert(N, par).value_at(tr, variant, Kp, Ku - 1)
                smallest = b if smallest is None or b < smallest else smallest     # exact points
                bl = self.cert(N, par).values_lower(tr, variant, Kp, Ku - 1)[Ku - 1]
                smallest_lo = bl if smallest_lo is None or bl < smallest_lo else smallest_lo
        # every K > K': the book certificate at K' bounds the error for every K >= K' (S*, R and C do not
        # increase with the height); check that every node passes it at K' for some parameter set
        if variant == 'sum' and witness == [N]:
            # the true error itself at K0 - 1: E_low = N (|sum_{K0-1<j<=Kfar} 2 Re Z_j| - tau(Kfar)) is a lower
            # bound of |Lambda(N) - Lambda_{K0-1}(N)| for each kernel (RH, a frozen theorem, places every zero)
            Kfar = min(600, len(self.Z0[0]) - 1)
            lows = []
            for par in PLIST:
                c = self.cert(N, par)
                S = sum((c.term(j, 'sum') for j in range(Ku, Kfar + 1)), arb(0))
                lows.append(arb(N) * (abs(S).lower() - c.tail('RH', Kfar)))
            lo, _ = lo_min(lows, 'true error', f'node {N}')
            exact = all(x > H0 for x in lows)
            # the same lower bound at K0 for the parameter set that passes at node N: a pass at K0 means
            # E_low(K0) <= true error <= B(K0) < h0, so E_low(K0) > h0 would expose a wrong pass criterion
            cb = self.cert(N, best[0])
            S0 = sum((cb.term(j, 'sum') for j in range(Ku + 1, Kfar + 1)), arb(0))
            low0 = finite(arb(N) * (abs(S0).lower() - cb.tail('RH', Kfar)), 'true error', f'node {N} K={Ku}')
            check(not (low0 > H0), label, f'the certificate passes at K={Ku} although the true error at node {N} '
                                          f'is above h0 (E_low = {low0.str(6)})')
            te = (f"; true error at K = {Ku - 1}, node {N}: lower bound {lo.str(6)}"
                  + (" > h0 for all eight parameter sets, so the threshold is the true one for these kernels" if exact
                     else " (not above h0 for every parameter set)"))
            out("   " + te[1:])
        ext = [n for n in range(2, N + 1)
               if not any(passes(self.cert(n, par).book_cert(Kp, tr)) for par in PLIST)]
        check(not ext, label, f"nodes {ext} fail the book certificate at K' = {Kp}: K > K' not covered")
        check(Ku == expected, 'threshold', f"{label}: threshold {Ku}, expected {expected}")
        reach = "every node passes the book certificate at K', so the bound holds for every K >= threshold"
        out(f"  RESULT [2,{N}] {variant:3s} {tr:2s} K'={Kp}: threshold {Ku}; best parameter set at node {N}: "
            f"{best[0]}; nodes using the per-zero part at K={Ku}: {nper}; K={Ku - 1} fails at nodes {witness}"
            + ('' if smallest is None else f" (min over the parameter sets of B({Ku - 1}) at node {N}: {smallest.str(8)}, "
                                           f"lower end point {smallest_lo.str(8)})")
            + f"; {reach}  ({time.time() - t0:.0f}s, total {elapsed()})")
        who = f"node {witness[0]}" if len(witness) == 1 else f"some node of {witness}"
        ok(f"per-zero certificate {label}: threshold {Ku}; at K = {Ku - 1} {who} fails for all eight parameter "
           f"sets and both certificates (lower end points above h0){te}; every node passes the book certificate "
           f"at K' = {Kp}  ({time.time() - t0:.0f}s)")
        return Ku


# ---------------------------------------------------------------------------------------------- soundness
def von_mangoldt(n):
    for p in range(2, n + 1):
        if n % p == 0:
            m = n
            while m % p == 0:
                m //= p
            return arb(p).log() if m == 1 else arb(0)
    return arb(0)


def main_term(ker):
    """int (1/x - 1/(x^2 (x^2-1))) phi(x) dx, in v = log x on each piece (the poles 0, +-1 lie outside)."""
    tot = acb(0)
    for lo, hi, pc in PIECES:
        A = getattr(ker, lo + '_').log()
        h = getattr(ker, hi + '_').log() - A

        def f(u, analytic, A=A, h=h, pc=pc):
            x = (A + h * u).exp()
            return (1 - 1 / (x * (x * x - 1))) * phi_piece(x, ker, pc, ker.s_int)
        tot += h * acb.integral(f, 0, 1)
    return finite(tot, 'explicit formula', f'main term at n={ker.n}')


def soundness_checks(run, Kp=214, nodes=(10, 100), ef_nodes=(9, 10, 97, 100), par=(1.0, 4.0, 1.5), Kfar=600):
    """Checks that do not depend on the thresholds:
    (a) acb.integral and an independent Gauss-Legendre enclosure of Z_j overlap (three zeros per node);
    (b) W(gamma_j) |Z_j| <= S*(gamma_K') + eps_E for the 20 zeros above gamma_K' (both tracks);
    (c) B(n;K) >= E_low(K) := n (|sum_{K<j<=600} 2 Re Z_j| - tau(600)), a lower bound of the true error;
    (d) the explicit formula itself: |Lambda(n) - n (I(phi) - sum_{j<=600} 2 Re Z_j)| <= n tau(600);
    (e) the mass factor of tau(K'): R(gamma_K') recomputed directly from the frozen pair-weight sum and the first
        K' ordinates (a second implementation of the index used in NodeCert.tail)."""
    G, R = run.Z0
    for n in nodes:
        c = run.cert(n, par)
        js = [j for j in range(1, Kfar + 1) if c.integrated(j)]
        sample = sorted({js[0], js[len(js) // 2], js[-1]})
        gl_rad = arb(0)
        for j in sample:
            z1 = c.Z(j)
            jj = j + (1 if 'index_slip' in MUT else 0)
            z2 = Z_gauss_legendre(c.ker, G[jj - 1])
            gl_rad = up_max(gl_rad, arb(z2.real.rad()), 'cross-quadrature', f'radius at n={n} j={j}')
            check(arb(z2.real.rad()) < arb(10) ** -20, 'cross-quadrature', f'Gauss-Legendre enclosure too wide at n={n} j={j}')
            check(z1.overlaps(z2), 'cross-quadrature', f'acb.integral and Gauss-Legendre disagree at n={n} j={j}')
        T1 = float(G[Kp - 1].lower()) - 1e-9
        check(arb(T1) < G[Kp - 1], 'sup bound', 'start of the sup range above gamma_K\'')
        Rk = TWO_L1 - 2 * sum((1 / (arb(1) / 4 + G[j] ** 2) for j in range(Kp)), arb(0))
        for tr in ('RH', 'U'):
            sup = sup_tail(c.ker, T1, tr) + c.eps(tr)
            need = sup * Rk * ((1 + 1 / (arb(T1) * arb(T1))).sqrt() if tr == 'U' else 1)
            check(not (c.tail(tr, Kp) < finite(need, 'tail mass', f'n={n}')), 'tail mass',
                  f"tau({Kp}) at n={n} ({tr}) is below (S* + eps_E) R(gamma_K') recomputed from the zeros")
            for j in range(Kp + 1, Kp + 21):
                lhs = finite(Wfun(G[j - 1], tr) * abs(Z_int(c.ker, G[j - 1])).lower(), 'sup bound', f'n={n} j={j}')
                check(lhs <= sup.upper(), 'sup bound', f'(W|Z|) above the sup bound at n={n} j={j} ({tr})')
        tau_far = c.tail('RH', Kfar)
        S = arb(0)
        low = {}
        for j in range(Kfar, 0, -1):
            S += c.term(j, 'sum')
            if j - 1 <= Kp:
                low[j - 1] = finite(arb(n) * (abs(S).lower() - tau_far), 'true error', f'E_low at n={n} K={j - 1}')
        conj = 1 if 'drop_conj' in MUT else 2
        acc, ratio = arb(0), None
        for K in range(Kp, -1, -1):
            B = finite(arb((arb(n) * (conj * acc + c.tail('RH', Kp))).upper()), 'true error', f'B at n={n} K={K}')
            check(not (B < low[K]), 'true error', f'B({K}) below the true error at n={n}')
            if low[K] > 0:
                r = (B / low[K]).lower()
                ratio = r if ratio is None or r < ratio else ratio
            if K > 0:
                acc += c.term(K, 'abs')
        ok(f"soundness at n = {n}, parameters {par}: Gauss-Legendre overlaps acb.integral at zeros {sample} "
           f"(radius <= {fmt_up(gl_rad)}); sup bound holds at zeros {Kp + 1}..{Kp + 20}; tail mass R(gamma_{Kp}) "
           f"rechecked; B(n;K) >= the true-error lower bound for K <= {Kp} (smallest ratio {fmt_down(ratio)})  "
           f"({elapsed()})")
    for n in ef_nodes:
        c = run.cert(n, par)
        S = sum((c.term(j, 'sum') for j in range(1, Kfar + 1)), arb(0))
        tau = arb(n) * c.tail('RH', Kfar)
        resid = finite(von_mangoldt(n) - arb(n) * (main_term(c.ker).real - S), 'explicit formula', f'n={n}')
        finite(tau, 'explicit formula', f'n tau(600) at n={n}')
        check(not (abs(resid).lower() > tau.upper()), 'explicit formula',
              f'Lambda({n}) - n (I - sum 2 Re Z_j) = {resid.str(5)} exceeds n tau(600) = {tau.str(5)}')
        ok(f"explicit formula at n = {n}: Lambda(n) - n (I(phi) - sum_(j<=600) 2 Re Z_j) = {resid.str(5)} meets "
           f"[-n tau(600), n tau(600)], n tau(600) = {tau.str(3)}  ({elapsed()})")


def counting_consistency(G, R):
    """Consistency checks, not proofs, against the first len(G) zeros: R(gamma_K) < R_upper_frozen(gamma_K); and
    for (H): Nz within F +- q on both sides of the jump at gamma_K, and
    R_lower(gamma_K) < R(gamma_K) < R_upper(gamma_K)."""
    worst = worst_f = None
    for K in range(1, len(G) + 1):
        T = G[K - 1]
        check(R[K] < R_upper_frozen(T), 'frozen count', f'R(gamma_K) above the frozen-count bound at K={K}')
        rf = finite(R_upper_frozen(T) / R[K], 'frozen count', f'K={K}').lower()
        worst_f = rf if worst_f is None or rf < worst_f else worst_f
        F = T / (2 * PI) * (T / (2 * PI * arb(1).exp())).log() + arb(7) / 8
        q = qcount(T)
        check(abs(F - K) < q and abs(F - (K - 1)) < q, 'counting', f'N(T) outside F +- q at K={K}')
        check(R[K] < R_upper(T), 'counting', f'R(gamma_K) above the upper bound at K={K}')
        check(R_lower(T) < R[K], 'counting', f'R(gamma_K) below the lower bound at K={K}')
        r = finite(R_upper(T) / R[K], 'counting', f'K={K}').lower()
        worst = r if worst is None or r < worst else worst
    ok(f"frozen count, consistency only: R(gamma_K) < R_upper_frozen(gamma_K) for K = 1..{len(G)} "
       f"(smallest ratio {worst_f.str(5)})")
    ok(f"(H), consistency only: the counting bound of (H) agrees with zeros 1..{len(G)}, and "
       f"R_lower < R(gamma_K) < R_upper (smallest R_upper/R {worst.str(5)})  ({elapsed()})")


# ---------------------------------------------------------------------------------------------- Corollary A4
def corollary_A4(G, R, Kmax=600):
    """Constants of Corollary A4: min over K <= Kmax of gamma_K R(gamma_K) (Arb); with more zeros, the direct
    minimum over Kmax < K <= len(G); and, assuming (H), the lower bound T R(T) >= (log(T/2pi)+1)/(pi (1 +
    1/(4T^2))) - E(T)/T, increasing in T, for every K > Kmax."""
    vals = [G[K - 1] * R[K] for K in range(1, Kmax + 1)]
    lo, at = lo_min(vals, 'A4', 'gamma_K R(gamma_K)')
    check(at == 0 and all(v > vals[0] for v in vals[1:]), 'A4', 'the minimum is not attained only at K = 1')
    check(lo > arb('0.5115'), 'A4', 'minimum below 0.5115')
    c = PI / SQRT2 * lo
    ok(f"min over 1 <= K <= {Kmax} of gamma_K R(gamma_K) = {vals[0].str(10)}, attained at K = 1 only (every other "
       f"K is strictly larger); (pi/sqrt 2) times its lower end point = {c.str(8)} = {(c / H0).str(6)} h0")
    T = arb(G[Kmax - 1].lower())
    lowb = T * R_lower(T)
    check(lowb > arb('1.87'), 'A4', 'counting lower bound at gamma_Kmax below 1.87')
    if len(G) > Kmax + 100:
        vs = [G[K - 1] * R[K] for K in range(Kmax + 1, len(G) + 1)]
        lo2, at2 = lo_min(vs, 'A4', 'direct minimum')
        check(lo2 > vals[0].upper(), 'A4', f'the minimum over K <= {len(G)} is not attained at K = 1 only')
        check(lo2 > lowb, 'A4', 'direct minimum below the counting lower bound')
        ok(f"direct: min over {Kmax} < K <= {len(G)} of gamma_K R(gamma_K) = {vs[at2].str(8)} at K = "
           f"{Kmax + 1 + at2}, so over K <= {len(G)} the minimum is still attained at K = 1 only")
    ok(f"assuming (H): gamma_K R(gamma_K) >= {lowb.str(6)} for every K > {Kmax} (T R_lower(T) at T = "
       f"gamma_{Kmax}, increasing in T), so under (H) the minimum over all K is attained at K = 1")
    return lo, 1


def lemma_A3_checks(nodes=(20, 100), fracs=(0, 0.25, 0.5, 0.75, 0.9, 0.97)):
    """Spot checks of the hand-derived constants (exact sums in 400-bit balls):
    Sigma = sum_k sqrt(k) e^{-(k-n)^2/(2 s^2)} <= sqrt2 n (1 + 3 e^{-2 pi n}) for n = 2..200;
    |ell(gamma)| <= 2 P(tau) e^{-(pi n - gamma)^2/(4 pi n)} and P(tau) <= 1.924 n + 1.373 sqrt(n) + 0.824/tau."""
    old = flint.ctx.prec
    flint.ctx.prec = 400
    pi = arb.pi()
    worst_sigma = 0.0
    for n in range(2, 201):
        s2 = arb(n) / pi
        kmax = n + 40 + 12 * math.isqrt(n)
        Sg = sum((arb(k).sqrt() * (-(arb(k - n) ** 2) / (2 * s2)).exp() for k in range(1, kmax)), arb(0))
        Sg += arb(0, 1e-30)                       # terms beyond kmax are below 1e-30 in total
        bound = arb(2).sqrt() * n * (1 + 3 * (-2 * pi * n).exp())
        check(Sg < bound, 'Sigma bound', f'n={n}')
        worst_sigma = up_max(arb(worst_sigma), Sg / (arb(2).sqrt() * n), 'Sigma bound', f'n={n}')
    worst = arb(0)
    for n in nodes:
        s2 = arb(n) / pi
        kmax = n + 40 + 12 * math.isqrt(n)
        for fr in fracs:
            g = arb(fr) * pi * n
            ell = sum((acb(arb(k)) ** acb(arb(1) / 2, -g) * ((-1) ** ((k - n) % 2)) * (-(arb(k - n) ** 2) / (2 * s2)).exp()
                       for k in range(1, kmax)), acb(0)) + acb(arb(0, 1e-160), arb(0, 1e-160))   # terms k >= kmax
            tau = (pi * n - g) / (2 * pi * n)
            r0 = n / (tau.cos() + tau.sin())
            al = pi * (2 * tau).cos() / (2 * n)
            P = (r0.sqrt() * ((pi / al).sqrt() + 1 / (al * r0))
                 + ((2 / r0).sqrt() * (pi / al).sqrt() + (2 * r0).sqrt() * (-al * r0 * r0 / 4).exp()) / (2 * pi * tau.sin()))
            check(P < arb('1.924') * n + arb('1.373') * arb(n).sqrt() + arb('0.824') / tau, 'Lemma A3', f'P bound n={n}')
            rhs = 2 * P * (-(pi * n - g) ** 2 / (4 * pi * n)).exp()
            check(abs(ell) < rhs, 'Lemma A3', f'|ell| above the bound at n={n}, gamma={fr} pi n')
            worst = up_max(worst, abs(ell) / rhs, 'Lemma A3', f'n={n} gamma={fr} pi n')
    flint.ctx.prec = old
    ok(f"spot checks: Sigma <= sqrt2 n (1 + 3 e^(-2 pi n)) for n = 2..200 (largest Sigma/(sqrt2 n) <= "
       f"{worst_sigma.str(6)}); Lemma A3 at n = {nodes}, gamma/(pi n) = {fracs}: largest |ell|/bound <= {worst.str(3)}")


def psi_l1_upper(ker):
    """||psi||_1 = int x^(-3/2) |phi| dx <= int_a^b x^(1/2) n^(-2) e^{-(x-n)^2/(2 sigma^2)} dx (chi <= 1, |sinc| <= 1)."""
    f = lambda x, analytic: x.sqrt() * (-(x - ker.n_) ** 2 / (2 * ker.s_ * ker.s_)).exp() / (ker.n_ * ker.n_)
    return finite(acb.integral(f, ker.a_, ker.b_).real, 'A4', f'||psi||_1 at n={ker.n}')


def fA(n, e):
    """Factor of Theorem A' with kappa' = 0: [1 - (4 P_max/eps) e^{-eps^2 n/(4 pi)}]/(1 + 3 e^{-2 pi n})."""
    n, e = arb(n), arb(e)
    P = arb('1.924') * n + arb('1.373') * n.sqrt() + arb('5.18') / e
    return finite((1 - 4 * P / e * (-e * e * n / (4 * PI)).exp()) / (1 + 3 * (-2 * PI * n).exp()), 'A4', 'factor of A\'')


def theorem_A_prime_n0(mA4, eps_list=(0.5, 1.0, 1.5, 2.0)):
    """Smallest n_0(eps) such that for every n >= n_0, kappa' = 0 (||psi||_1 <= 1):
    f(n) = [1 - (4 P_max/eps) e^{-eps^2 n/(4 pi)}]/(1 + 3 e^{-2 pi n}) > r* = h0/((pi/sqrt2) mA4),
    P_max = 1.924 n + 1.373 sqrt(n) + 5.18/eps.  The subtracted term decreases for n >= 4 pi/eps^2."""
    rstar = H0 / (PI / SQRT2 * mA4)
    res = {}
    for eps in eps_list:
        f = lambda n: fA(n, eps)
        nmono = math.ceil(4 * math.pi / eps ** 2)
        last_fail = 1
        n = 2
        while n <= max(nmono, last_fail + 1) + 1:
            if not (f(n) > rstar):
                last_fail = n
            n += 1
        # n_0 is the smallest such n: the factor is strictly below r* at n_0 - 1
        check(last_fail < 2 or f(last_fail) < rstar, 'A4', f'eps={eps}: the factor at n_0 - 1 is not strictly below r*')
        res[eps] = last_fail + 1
    return rstar, res


def class_C_lower(G, rstar, N):
    """Lower bound for sup-times-mass certificates at the node N (kernel zero at the other integers,
    ||psi||_1 <= 1): with the smallest eps on the grid 0.01 Z for which fA(N, eps) > r*, every K with
    gamma_K <= (pi - eps) N fails, so K >= 1 + #{j : gamma_j <= (pi - eps) N}."""
    k = 1
    while not (fA(N, k / 100) > rstar):
        k += 1
        check(k < 314, 'A4', f'no eps at N={N}')
    eps = k / 100
    H = (PI - arb(eps)) * N
    check(G[-1] > H, 'A4', f'not enough zeros for the lower bound at N={N}')
    cnt = sum(1 for g in G if finite(g, 'A4', 'zero ordinate') < H)
    check(not any(g.overlaps(H) for g in G), 'A4', 'a zero overlaps the height')
    return eps, H, cnt + 1


def asymptotic_A_check(rstar, N1=100):
    """eps_N = sqrt(8 pi log N/N): (4 P_max/eps_N) e^{-eps_N^2 N/(4 pi)} = 4 N^-2 P_max/eps_N decreases in N for
    N >= 3 (each of its three terms does), so fA(N, eps_N) >= fA(N1, eps_N1) > r* for every N >= N1."""
    e = (8 * PI * arb(N1).log() / N1).sqrt()
    v = fA(N1, e)
    check(v > rstar, 'A4', f'fA({N1}, eps_N) = {v.str(5)} not above r*')
    return e, v


def direct_node_range(gK, eps):
    """Largest n with (pi - eps) n <= gK.  For such n every K with gamma_K <= (pi - eps) n is among the
    computed zeros, so the conclusion of Corollary A4 at the node n needs no counting bound."""
    q = arb(gK) / (PI - arb(eps))
    n = int(q.lower().floor().unique_fmpz())            # n <= q
    check(n + 1 > q, 'A4', f'n_max for eps={eps} not decided')
    return n


def node_ranges(n0s, rng):
    """The nodes n_0(eps) <= n <= n_max(eps) covered by the computed zeros, one entry per eps."""
    return ", ".join(f"{n0s[e]} <= n <= {rng[e]} (eps = {e})" if n0s[e] <= rng[e]
                     else f"no n (eps = {e}: n_max = {rng[e]} < n_0 = {n0s[e]})" for e in n0s)


def direct_epsN_range(gK, N1=100):
    """Largest N >= N1 with pi N - sqrt(8 pi N log N) < gK.  The left side increases in N for N >= 100: its
    derivative is pi - sqrt(8 pi) (log N + 1)/(2 sqrt(N log N)), and (u + 1) e^(-u/2) u^(-1/2) decreases for
    u = log N >= 1, so the subtracted term is largest at N = 100, where it is checked to be below pi."""
    d100 = (8 * PI).sqrt() * (arb(N1).log() + 1) / (2 * (arb(N1) * arb(N1).log()).sqrt())
    check(d100 < PI, 'A4', 'pi N - sqrt(8 pi N log N) not shown increasing for N >= 100')
    h = lambda N: PI * N - (8 * PI * N * arb(N).log()).sqrt()
    check(h(N1) < gK, 'A4', f'the zeros do not reach N = {N1}')
    lo, hi = N1, 2 * N1
    while h(hi) < gK:
        lo, hi = hi, 2 * hi
    while hi - lo > 1:                     # h(lo) < gK; h(hi) < gK is not established
        mid = (lo + hi) // 2
        if h(mid) < gK:
            lo = mid
        else:
            hi = mid
    check(h(hi) > gK, 'A4', f'pi N - sqrt(8 pi N log N) and gamma_K not separated at N = {hi}')
    return lo


# ---------------------------------------------------------------------------------------------- explicit N_0
QA, QB, QC = arb('0.224'), arb('0.556'), arb('5.020')            # the constants of (H)


def qcount(T):
    return QA * T.log() + QB * T.log().log() + QC


def E_count(T):
    """2 q(T) + a (2 log T + 1) + 2 b loglog T + b/log T + 2 c0: the q-part of Lemma C1 times T^2."""
    L = T.log()
    return 2 * qcount(T) + QA * (2 * L + 1) + QB * (2 * L.log() + 1 / L) + 2 * QC


def R_upper(T):
    """Lemma C1: R(T) <= (log(T/2pi)+1)/(pi T) + E(T)/T^2 (T >= e)."""
    return ((T / (2 * PI)).log() + 1) / (PI * T) + E_count(T) / (T * T)


def R_upper_frozen(T):
    """Frozen unit-window count (zetaZeroConfig_large_count_explicit, |t| >= 4): the zeros with
    t < Im rho <= t + 1 number at most 128 log(|t| + 3).  For T >= 4, with windows (T+k, T+k+1] and
    (-T-k-1, -T-k], k >= 0, the bound Re(1/(rho(1-rho))) <= 1/(Im rho)^2 (no RH) and the decrease of
    f(x) = log(x+4)/x^2 on x >= 1:  R(T) <= 256 sum_k f(T+k) <= 256 [f(T) + int_T^inf f]
      = 256 [log(T+4)/T^2 + log(T+4)/T + (1/4) log(1 + 4/T)]."""
    check(T > 4, 'frozen count', 'the unit-window count needs T >= 4')
    L = (T + 4).log()
    return 256 * (L / (T * T) + L / T + (1 + 4 / T).log() / 4)


def R_lower(T):
    """R(T) >= (log(T/2pi)+1)/(pi T (1 + 1/(4T^2))) - E(T)/T^2 (T >= 2 pi)."""
    return ((T / (2 * PI)).log() + 1) / (PI * T * (1 + 1 / (4 * T * T))) - E_count(T) / (T * T)


def K_upper(T):
    return T / (2 * PI) * (T / (2 * PI * arb(1).exp())).log() + arb(7) / 8 + qcount(T) + 1


# ---------------------------------------------------------------------------------------------- Guinand-Weil mass bound
# Lemma C2 of the note guinand-weil-mass-bound-under-rh.md (RH track).  Test functions of the frozen explicit
# formula D5/S3/Weil/Separator/UnconditionalExplicitFormula.explicitFormula_unconditional:
#   g_k(x) = W_k(x) (b * b)(x) / m,  W_k(x) = int w_k(r) cos(r x) dr,  w_k(r) = 1/(1/4 + r^2) on
#   t_k - delta <= |r| <= t_{k+1} + delta (0 elsewhere),  t_k = T GW_MW^k,
# where b is the infinite convolution of the normalized boxes on [-a/2^j, a/2^j] (C^infinity, even,
# supported in [-a, a]); its Fourier transform is beta(z) = prod_{j >= 1} sinc(a z / 2^j), and
# hat g_k = (w_k * K) / m with K = beta^2.  supp g_k is in [-2a, 2a] with 2a < log 2, so the prime term vanishes.
GW_A = arb(69) / 200                      # a
GW_MW = 1024                              # t_{k+1} / t_k
GW_DELTAS = (20, 25, 30, 35, 40, 50, 60, 80, 100, 150)
GW_TAIL_DELTA = 150                       # delta used by the lam >= 60 majorant
GW_SMIN = 500                             # the bound is stated for s0 = T - delta >= 500
GW_QUAD_TOP = 400                         # K is integrated by acb.integral on [0, 400]; crude bound beyond
GW_ETA = arb(2) / 10 ** 6                 # the three lower-order terms of Lemma C2, relative to its main term
GW = {}                                   # constants filled by gw_setup()


def gw_beta(z):
    """Enclosure of beta(z) = prod_{j>=1} sinc(a z / 2^j) for a complex ball z: the first J factors exactly, the
    rest through |sinc(w) - 1| <= 0.18 |w|^2 (|w| <= 1), i.e. |prod_{j>J} - 1| <= exp(0.06 |a z|^2 / 4^J) - 1."""
    w = GW_A * acb(z)
    r = abs(w).upper()
    J = 40
    while not (arb(2) ** (J + 1) > r and arb('0.06') * r * r / arb(4) ** J < arb(2) ** (-flint.ctx.prec - 10)):
        J += 1
    p = acb(1)
    for j in range(1, J + 1):
        p *= (w / 2 ** j).sinc()
    e = arb(((arb('0.06') * r * r / arb(4) ** J).exp() - 1).upper())
    return p * acb(arb(1, e), arb(0, e))


def gw_K_int(lo, hi):
    """Enclosure of int_lo^hi beta(u)^2 du (an entire integrand)."""
    v = acb.integral(lambda x, _: gw_beta(x) ** 2, lo, hi)
    check(v.imag.contains(0), 'GW', 'the integral of beta^2 is not real')
    return finite(v.real, 'GW', f'int beta^2 on [{lo}, {hi}]')


def gw_P(u):
    """Upper bound of |beta(u)| on [u, inf) for real u > 0: prod over 2^j < a u of 2^j/(a u).  Every factor bounds
    |sinc(a u/2^j)| (by 1/|x|), so any set of factors gives a valid bound; the bound decreases in u."""
    u = arb(u)
    p, j = arb(1), 1
    while arb(2) ** j < GW_A * u:
        p *= arb(2) ** j / (GW_A * u)
        j += 1
    return p


def gw_crude(X, k=0):
    """Upper bound of int_X^inf u^k P(u)^2 du (k = 0, 1; X > 2/a): on [2^m/a, 2^(m+1)/a) use
    P(u) <= 2^(m(m+1)/2) (a u)^-m, and the exponent of the last piece beyond it."""
    X = arb(X)
    m = 1
    while not (arb(2) ** (m + 1) / GW_A > X):
        m += 1
    tot, lo = arb(0), X
    for mm in range(m, m + 40):
        hi = arb(2) ** (mm + 1) / GW_A
        e = 2 * mm - k
        tot += arb(2) ** (mm * (mm + 1)) / GW_A ** (2 * mm) * (lo ** (1 - e) - hi ** (1 - e)) / (e - 1)
        lo = hi
    M = m + 40
    e = 2 * M - k
    return tot + arb(2) ** (M * (M + 1)) / GW_A ** (2 * M) * lo ** (1 - e) / (e - 1)


def gw_Q(m, S):
    """Q with pole + archimedean tail terms <= Q / s0 for every s0 >= S (both decrease in s0)."""
    geo = 1 / (1 - arb(1) / GW_MW)
    pole = 4 / m * (GW_A * GW_A / 12).exp() * gw_P(S) ** 2 * geo
    etail = 2 * gw_crude(S, 1) + arb(4) / 3 * gw_crude(arb(S) / 2)
    return pole + etail * geo / (PI * m)


def gw_setup():
    """m_delta <= int_{-delta}^{delta} K, Mbar >= int K, eps_delta >= Mbar/m_delta - 1, Q_delta."""
    if GW:
        return GW
    t0 = time.time()
    a = GW_A * (arb('1.02') if 'gw_wide_support' in MUT else 1)
    check(2 * a < arb(2).log(), 'GW', 'supp g = [-2a, 2a] meets log 2: the prime term would not vanish')
    check(arb(1).sinh() - 1 < arb('0.18'), 'GW', 'sinc tail constant')
    pts = [0] + list(GW_DELTAS) + [GW_QUAD_TOP]
    pieces = [gw_K_int(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
    Mbar = arb((2 * sum(pieces, arb(0)) + 2 * gw_crude(GW_QUAD_TOP)).upper())
    ms, eps, Q = {}, {}, {}
    acc = arb(0)
    for i, d in enumerate(GW_DELTAS):
        acc += pieces[i]
        ms[d] = arb((2 * acc).lower())
        if 'gw_mass_norm' in MUT:
            ms[d] = Mbar
        eps[d] = arb((Mbar / ms[d] - 1).upper())
        Q[d] = arb(gw_Q(ms[d], GW_SMIN).upper())
    # Lemma C2 in the form used below: with s0 = T - delta and L0 = log(s0/2pi) + 1, the lemma reads
    # R(T) <= (Mbar/m)/pi (L0/s0) [1 + A + B] + Q/s0 with A = (19/72)/(s0^2 L0) and B = s0 Ov(T)/L0; A, B and
    # pi Q/L0 decrease in s0 (the note), so their sum at s0 = 500 bounds them and the lemma gives
    # R(T) <= (1 + eps_delta)(1 + eta) L0/(pi s0) once that sum is <= eta
    rel = {}
    s = arb(GW_SMIN)
    L0 = (s / (2 * PI)).log() + 1
    for d in GW_DELTAS:
        r = arb(19) / 72 / (s * s * L0) + s * gw_Ov(s + d, d) / L0 + PI * Q[d] / L0
        check(r < GW_ETA, 'GW', f'lower-order terms of Lemma C2 at delta = {d}: {r.str(5)} not below eta')
        rel[d] = r
    GW.update(Mbar=Mbar, m=ms, eps=eps, Q=Q, rel=rel, secs=time.time() - t0)
    return GW


def gw_Ov(T, d):
    """Overlap terms of the windows at t_k, k >= 1 (upper bound)."""
    x = arb(1) / (GW_MW * GW_MW)
    return 2 * d / ((T - d) ** 2) * (arb(GW_MW).log() * x / (1 - x) ** 2 + (((T + d) / (2 * PI)).log() + 1) * x / (1 - x))


def gw_pick_delta(Tf):
    """The delta of GW_DELTAS that minimizes a float model of the bound at Tf (only tightness depends on it)."""
    best = None
    for d in GW_DELTAS:
        if Tf - d < GW_SMIN:
            continue
        s0 = Tf - d
        v = (1 + float(GW['eps'][d].upper())) * (math.log(s0 / (2 * math.pi)) + 1) / s0
        if best is None or v < best[0]:
            best = (v, d)
    check(best is not None, 'GW', f'T = {Tf} is below the range of the bound')
    return best[1]


def R_upper_GW(T, d=None):
    """Lemma C2 (RH): R(T) <= (1 + eps_delta)(1 + eta)(log(s0/2pi) + 1)/(pi s0), s0 = T - delta >= 500, for
    delta in GW_DELTAS (the default delta minimizes the bound at T)."""
    gw_setup()
    if d is None:
        d = gw_pick_delta(float(T.mid()) if isinstance(T, arb) else float(T))
    T = arb(T)
    s0 = T - d
    check(s0 > GW_SMIN, 'GW', f'T - delta = {s0.str(6)} below {GW_SMIN}')
    sides = 2 if 'gw_two_sides' in MUT else 1
    return (1 + GW['eps'][d]) * (1 + GW_ETA) * ((s0 / (2 * PI)).log() + 1) / (sides * PI * s0)


def gw_digamma_checks():
    """Consistency only (the inequality is proved in the note): Omega(r) <= U(r) at sample points, where
    Omega(r) = Re psi(1/4 + i r/2) - log pi and U(r) = (1/2) log(r^2 + 1/4) - log 2 pi + 1/(6 (r^2 + 1/4));
    q''(t) < 0 at sample points, q(t) = 1/(e^t - 1) - 1/t + 1/2; the coefficient inequality of Lemma D."""
    worst = None
    rs = [arb(k) / 8 for k in range(0, 80)] + [arb(10) ** (arb(e) / 4) for e in range(4, 25)]
    for r in rs:
        om = acb(arb(1) / 4, r / 2).digamma().real - PI.log()
        U = (r * r + arb(1) / 4).log() / 2 - (2 * PI).log() + 1 / (6 * (r * r + arb(1) / 4))
        diff = finite(U - om, 'digamma', f'r = {r.str(5)}')
        check(diff > 0, 'digamma', f'Omega(r) <= U(r) fails at r = {r.str(8)}')
        v = diff * (r * r + arb(1) / 4)
        worst = v if worst is None or v.lower() < worst.lower() else worst
    for t in [arb(k) / 10 for k in range(1, 400)]:
        e = t.exp()
        q2 = -2 / t ** 3 + e * (e + 1) / (e - 1) ** 3
        check(q2 < 0, 'digamma', f"q''({t.str(4)}) is not negative")
    for mm in range(1, 400):
        check(3 ** (2 * mm + 1) - 3 >= 4 * (2 * mm + 1) * (2 * mm) * (2 * mm - 1), 'digamma', f'Lemma D at m = {mm}')
    ok(f"digamma majorant, consistency only: U(r) - Omega(r) > 0 at {len(rs)} points of [0, 10^6] (smallest value of "
       f"(U - Omega)(r^2 + 1/4): {worst.str(5)}); q'' < 0 at 399 points of (0, 40]; 3^(2m+1) - 3 >= "
       f"4(2m+1)(2m)(2m-1) for m < 400")


def gw_identity_check(G, t0=50):
    """Consistency of the normalizations: the frozen explicit formula for hat g(r) = K(r - t0) + K(r + t0), i.e.
    g(x) = 2 cos(t0 x) (b*b)(x), whose support [-2a, 2a] removes the prime term:
        2 sum_{gamma > 0} [K(gamma - t0) + K(gamma + t0)] = 4 Re beta(t0 + i/2)^2 + (1/pi) int K(r - t0) Omega(r) dr.
    The zero side uses the computed zeros (all positive ordinates up to gamma_len(G)); the zeros above and the
    integral beyond |r - t0| > 400 enter through crude bounds."""
    t0a = arb(t0)
    lhs = 2 * sum(((gw_beta(g - t0a) ** 2).real + (gw_beta(g + t0a) ** 2).real for g in G), arb(0))
    # zeros above gamma_len(G): at most 128 log(t + 3) per unit window (frozen count), each K <= P(t - t0)^2
    top = G[-1]
    rest = arb(0)
    for k in range(0, 2000):
        t = top + k
        rest += 128 * (t + 4).log() * 2 * gw_P(t - t0a) ** 2
    rest += arb(10) ** -40
    lhs = lhs + arb(0, rest.upper())
    pole = 4 * (gw_beta(acb(t0a, arb(1) / 2)) ** 2).real

    def f(r, analytic):
        om = (acb(arb(1) / 4) + acb(0, 1) * r / 2).digamma()        # meromorphic: poles give non-finite balls
        om2 = (acb(arb(1) / 4) - acb(0, 1) * r / 2).digamma()
        return gw_beta(r - t0) ** 2 * ((om + om2) / 2 - PI.log())
    tot = arb(0)
    lo = t0 - GW_QUAD_TOP
    step = 50
    while lo < t0 + GW_QUAD_TOP:
        v = acb.integral(f, lo, lo + step)
        tot += finite(v.real, 'GW identity', f'piece at {lo}')
        lo += step
    # |Omega(r)| <= |r| + 2 for |r| >= 350, so the rest is at most 2 int_400^inf (u + t0 + 2) P(u)^2 du
    tail = 2 * (gw_crude(GW_QUAD_TOP, 1) + (t0 + 2) * gw_crude(GW_QUAD_TOP))
    rhs = pole + (tot + arb(0, tail.upper())) / PI
    diff = lhs - rhs
    check(diff.contains(0), 'GW identity', f'explicit formula residual {diff.str(6)} does not contain 0')
    ok(f"explicit formula, consistency of the normalizations: for hat g(r) = K(r - {t0}) + K(r + {t0}) the zero side "
       f"{lhs.str(12)} and the pole plus archimedean side {rhs.str(12)} overlap (residual {diff.str(3)}; "
       f"{len(G)} computed zeros)  ({elapsed()})")


def gw_jensen_check():
    """Independent check of the normalization m_delta (Jensen step of Lemma C2): at the lower edge r = T of the first
    window, h_0(T) = (1/m) int w_0(T - u) K(u) du >= (1/m) int_{-400}^{delta} K(u)/(1/4 + (T - u)^2) du must be at
    least w(T) = 1/(1/4 + T^2).  With m = Mbar in place of m_delta the left side drops below w(T) for large T."""
    rows = []
    for T, d in ((5000, 20), (5000, 30), (20000, 50)):
        Ta = arb(T)
        v = acb.integral(lambda u, _: gw_beta(u) ** 2 / (acb(arb(1) / 4) + (Ta - u) ** 2), -GW_QUAD_TOP, d)
        check(v.imag.contains(0), 'GW Jensen', 'the integral is not real')
        low = finite(v.real, 'GW Jensen', f'T = {T}') / GW['m'][d]
        ratio = low * (arb(1) / 4 + Ta * Ta)
        check(ratio > 1, 'GW Jensen', f'h_0(T) < w(T) at T = {T}, delta = {d} (ratio {ratio.str(8)})')
        rows.append(f"T = {T}, delta = {d}: h_0(T)/w(T) >= {ratio.str(8)}")
    ok("Lemma C2, Jensen step at the window edge (independent quadrature): " + "; ".join(rows) + f"  ({elapsed()})")


def gw_mass_checks(G, R):
    """Consistency only: R(gamma_K) <= Rbar_GW(gamma_{K+1}) wherever the bound applies (R is constant on
    [gamma_K, gamma_{K+1}) and Rbar_GW decreases, so this is the sharpest comparison at the computed zeros)."""
    gw_setup()
    worst, at, n = None, None, 0
    for K in range(1, len(G)):
        T = G[K]                                  # gamma_{K+1}
        if not (T - GW_DELTAS[0] > GW_SMIN + 1):
            continue
        ub = R_upper_GW(T)
        check(R[K] < ub, 'GW', f'R(gamma_K) above Rbar_GW(gamma_(K+1)) at K = {K}')
        v = (ub - R[K]) * T * T
        if worst is None or v.lower() < worst.lower():
            worst, at = v, K
        n += 1
    ok(f"Lemma C2, consistency only: R(gamma_K) < Rbar_GW(gamma_(K+1)) for the {n} indices K <= {len(G) - 1} with "
       f"gamma_(K+1) >= {GW_SMIN + GW_DELTAS[0]}; smallest margin (Rbar_GW(gamma_(K+1)) - R(gamma_K)) gamma_(K+1)^2 = "
       f"{worst.str(4)} at K = {at}  ({elapsed()})")


def gw_lemma_checks(G, R):
    """Everything about Lemma C2 that the default run and --gw assert."""
    gw_digamma_checks()
    gw_setup()
    gw_report()
    gw_identity_check(G)
    gw_jensen_check()
    gw_mass_checks(G, R)


def gw_report():
    """The constants of Lemma C2 and the bound at sample heights."""
    gw_setup()
    out(f"[GW] a = 69/200, windows t_(k+1) = {GW_MW} t_k; Mbar = {GW['Mbar'].str(12)} ({GW['secs']:.1f}s)")
    rows = []
    for d in GW_DELTAS:
        e = GW['eps'][d]
        rows.append(f"delta {d}: eps <= {fmt_up(e, 5) if e > 0 else e.str(3)}")
        out(f"    delta {d}: m = {GW['m'][d].str(12)}, eps_delta <= {GW['eps'][d].str(6)}, Q <= {fmt_up(GW['Q'][d])}")
    samples = []
    for T in (1000, 2000, 5000, 20000, 10 ** 5, 10 ** 6):
        b = R_upper_GW(arb(T))
        f = ((arb(T) / (2 * PI)).log() + 1) / (PI * T)
        samples.append(f"T = {T}: Rbar/main = {(b / f).str(6)}")
    qmax = arb(0)
    rmax = arb(0)
    for d in GW_DELTAS:
        qmax = arb(up_max(qmax, GW['Q'][d], 'GW', 'Q_delta'))
        rmax = arb(up_max(rmax, GW['rel'][d], 'GW', 'lower-order terms'))
    ok(f"Lemma C2 constants (RH): 2a = 69/100 < log 2; Mbar = {GW['Mbar'].str(10)}; " + "; ".join(rows)
       + "; Q_delta <= " + fmt_up(qmax) + f"; lower-order terms at s0 = 500 <= {fmt_up(rmax)} <= eta = 2e-6; "
       + "; ".join(samples) + f"  ({elapsed()})")


def pmul(a, b):
    r = [arb(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def padd(*ps):
    r = [arb(0)] * max(len(p) for p in ps)
    for p in ps:
        for i, c in enumerate(p):
            r[i] += c
    return r


def pscale(c, p):
    return [c * x for x in p]


def trunc_poly(in_, is_, k_):
    """Coefficients (in s = t/sigma, |t| >= L) of a polynomial P with |((1-chi)Q)''| <= e^{-s^2/2} P(|s|),
    Delta = sigma, given in_ >= 1/n, is_ >= 1/sigma, k_ >= sigma/n:
      |((1-chi)Q)''| <= |Q''| + 2|chi'||Q'| + |chi''||Q|, |chi'| <= 15/(8 Delta), |chi''| <= 10/(sqrt3 Delta^2),
      |Q''| <= G [p'' + 2p'(|t|/s^2 + pi/2) + p(t^2/s^4 + 1/s^2 + pi|t|/s^2 + pi^2/3)],
      |Q'| <= G [p' + p|t|/s^2 + p pi/2],  p <= (1 + k_ s)^2, |p'| <= 2 in_ (1 + k_ s), p'' = 2/n^2."""
    one = [arb(1), k_]
    p = pmul(one, one)
    p1 = pscale(2 * in_, one)
    p2 = [2 * in_ * in_]
    g1 = [arb(0), is_]
    g2 = [is_ * is_, arb(0), is_ * is_]
    Q2 = padd(p2, pscale(2, pmul(p1, padd(g1, [PI / 2]))), pmul(p, padd(g2, pscale(PI, g1), [PI ** 2 / 3])))
    Q1 = padd(p1, pmul(p, g1), pscale(PI / 2, p))
    return padd(Q2, pscale(2 * arb(15) / 8 * is_, Q1), pscale(arb(10) / arb(3).sqrt() * is_ * is_, p))


def gauss_moment(poly, u):
    return sum((c * mills(k, u) for k, c in enumerate(poly)), arb(0))


def Phi(lam, c, track, count):
    """Upper bound of max_n B(n;K) over [2, e^lam] for every K with gamma_K >= T_N, and the preconditions.
    count = 'frozen' bounds R(T) by the frozen unit-window count, count = 'H' by Lemma C1 under (H), count = 'GW'
    by Lemma C2 (RH)."""
    N = lam.exp()
    ll = lam.log()
    if track == 'RH':
        half = (lam + ll + c) / 2                     # = g^2/(4 pi N)
        g = (2 * PI * N * (lam + ll + c)).sqrt()
    else:
        half = lam + ll / 2 + c
        g = (4 * PI * N * (lam + ll / 2 + c)).sqrt()
    T = PI * N + g
    th = g / (2 * PI * N)
    if count == 'GW':
        check(track == 'RH', 'N_0', 'Lemma C2 (the Guinand-Weil mass bound) needs RH')
        R = R_upper_GW(T)
    else:
        R = R_upper_frozen(T) if count == 'frozen' else R_upper(T)
    CT = (1 + 1 / (T * T)).sqrt() if track == 'U' else arb(1)
    W = T * T + (arb(1) / 4 if track == 'RH' else arb(3) / 4)
    nlo, nhi = 46 * lam, 46 * lam + 1
    co, si = th.cos(), th.sin()
    # Mw: wide-branch main term, br(n, theta0) is decreasing in n, n >= 46 lam
    br = 1 / ((co - si).sqrt() * (2 * th).cos().sqrt()) + SQRT2 / (PI * nlo.sqrt() * (co - si).sqrt() * (co + si))
    ex = (-half * (1 - 3 * th)).exp()
    if track == 'RH':
        Mw = R * W * SQRT2 * br / (PI * N * si) * ex
    else:
        Mw = R * CT * W * SQRT2 * br / (PI * N.sqrt() * si * (co - si).sqrt()) * ex
    # Ew: wide-branch truncation term
    u = 2 * lam.sqrt()
    P = trunc_poly(1 / nlo, (PI / nlo).sqrt(), 1 / (PI * nlo).sqrt())
    kap = 1 / (PI * nlo).sqrt()
    if track == 'RH':
        Ew = R * 2 / PI.sqrt() * N * N * gauss_moment(pmul(P, [arb(1), kap / 2]), u)
    else:
        Ew = R * CT * 2 / PI.sqrt() * N ** arb(2.5) * gauss_moment(pmul(P, [arb(1), kap]), u)
    # Mn: narrow-branch main term, theta = 1/10, sigma = (n-1)/beta <= n/6, n/sigma <= 2 beta, n <= nhi
    beta = 2 * (2 * lam.sqrt() + 1)
    t1 = arb(1) / 10
    s1, c1_, c2_ = t1.sin(), t1.cos(), (2 * t1).cos()
    Emax = ((2 * beta) ** 2 * s1 ** 2 + PI * (2 * t1).sin() * nhi + PI ** 2 * s1 ** 2 * (nhi / 6) ** 2) / (2 * c2_)
    Ap = narrow_prefactor(arb(2) if track == 'RH' else nhi, track)
    Mn = nhi * R * CT * W * (-t1 * T).exp() * Ap * Emax.exp()
    # En: narrow-branch truncation term, 1/sigma <= beta, sigma/n <= 1/beta, 1/n <= 1/2
    P2 = trunc_poly(arb(1) / 2, beta, 1 / beta)
    if track == 'RH':
        En = R * 2 * nhi ** arb(2.5) / beta * gauss_moment(pmul(P2, [arb(1), 1 / (2 * beta)]), u)
    else:
        En = R * CT * 2 * nhi ** 3 / beta * gauss_moment(pmul(P2, [arb(1), 1 / beta]), u)
    cond = ((lam > 1) and (th < arb(1) / 10) and (T > 2 / th) and (T > 20) and (nhi < N)
            and ((N / nlo).log() < g / 2 * (1 - nhi / N)))
    return Mw + Ew + Mn + En, dict(Mw=Mw, Ew=Ew, Mn=Mn, En=En, T=T), cond


def narrow_prefactor(nn, track):
    """r0^b (sqrt(pi/al) + 1/(al r0)) / n^2 at theta = 0.1 with sigma <= n/6: decreasing in n (RH, use n = 2),
    nondecreasing in n (unconditional, use n = nhi)."""
    t1 = arb(1) / 10
    s1, c1_, c2_ = t1.sin(), t1.cos(), (2 * t1).cos()
    r0 = (nn * c1_ + PI * (nn / 6) ** 2 * s1) / c2_
    J = nn * (2 * PI / c2_).sqrt() / 6 + nn / (18 * c1_)
    rb = r0.sqrt() if track == 'RH' else r0
    return rb * J / (nn * nn)


def lambda0(c, track, count, step_den=500, top=60):
    """Smallest grid point m/step_den such that every ball [m', m'+1]/step_den, m <= m' < top*step_den, passes.
    Also returns why the ball just below fails: its enclosure of Phi is not entirely below h0, or a
    precondition is not established on it.  Every enclosure of Phi on the way must be finite."""
    m = top * step_den - 1
    ca = arb(c)
    while m > step_den:
        ball = (arb(m) / step_den).union(arb(m + 1) / step_den)
        ph, _, pre = Phi(ball, ca, track, count)
        finite(ph, 'N_0', f'Phi on [{m}, {m + 1}]/{step_den} ({track} c={c} {count})')
        if not (pre and ph < H0):
            why = (f'Phi on [{m}, {m + 1}]/{step_den} is {ph.str(6)}, not entirely below h0' if pre
                   else f'a precondition is not established on [{m}, {m + 1}]/{step_den}')
            return m + 1, why
        m -= 1
    return None, None


def phi_tail_bound(c, track, count):
    """Upper bound of Phi(lam) valid for every lam >= 60: each factor below is a monotone majorant on
    [60, inf) (see the note), evaluated at lam = 60.  Both mass bounds have the form R(T) <= Rfac pi/T with
    Rfac increasing at most linearly in lam; the main term carries the constant of the mass bound."""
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
    # preconditions at lam = 60; each margin increases with lam
    pre = ((th < arb(1) / 10) and (PI * N * th > 2) and (46 * lam + 1 < N)
           and ((N / (46 * lam)).log() < g / 2 * (1 - (46 * lam + 1) / N)))
    brh = 1 / ((1 - 2 * th).sqrt() * (1 - 2 * th * th).sqrt()) + SQRT2 / (PI * (46 * lam).sqrt() * (1 - 2 * th).sqrt())
    if count == 'H':
        # Br <= 1 on lam >= 60 (shown in the note); check the defining inequality at 60 as a sanity check
        Br = (lam + 1 - arb(2).log() + 2 * th) / (lam * Lam).sqrt()
        rho = arb('1.45') / N                           # pi E(T)/T <= E(T)/N <= 1.45 lam/N for lam >= 60
        Ecap = E_count(arb('1.2') * PI * N)             # T < 1.2 pi N; E increasing in T, E(1.2 pi N)/lam decreasing
        pre = pre and (Ecap < arb('1.45') * lam) and (Br < 1)
        grow, main = 1 + rho, arb(1)
        Rfac = (lam + 1 - arb(2).log() + 2 * th) * (1 + rho) / (PI * PI)  # R_upper(T) <= Rfac pi/T <= Rfac/N
    elif count == 'GW':
        # Lemma C2 with delta = GW_TAIL_DELTA: log(s0/2pi) + 1 <= log(T/2pi) + 1 <= lam + 1 - log 2 + 2 th and
        # 1/s0 <= (1 + 2 delta/T)/T (T >= 2 delta), so R_upper_GW(T) <= main (lam + 1 - log 2 + 2 th)(1 + rho)/(pi T)
        # with main = (1 + eps_delta)(1 + eta) and rho = 2 delta/T, which decreases in lam
        check(track == 'RH', 'N_0 tail', 'Lemma C2 needs RH')
        gw_setup()
        d = GW_TAIL_DELTA
        s0 = T - d
        num = lam + 1 - arb(2).log() + 2 * th
        rho = 2 * arb(d) / T
        Br = num / (lam * Lam).sqrt()
        pre = pre and (Br < 1) and (rho < arb(10) ** -10) and (s0 > GW_SMIN)
        main = (1 + GW['eps'][d]) * (1 + GW_ETA) / (2 if 'gw_two_sides' in MUT else 1)
        grow = 1 + rho
        Rfac = main * num * (1 + rho) / (PI * PI)        # R_upper_GW(T) <= Rfac pi/T <= Rfac/N
    else:
        # T R_upper_frozen(T)/256 <= log(T+4)(1 + 1/T) + 1 <= Lf, since T = pi N (1 + 2 th) >= pi N and
        # log(T+4) <= lam + log pi + 2 th + 4/(pi N); Br_F = Lf/sqrt(lam Lam) <= 1 on lam >= 60 (see the note)
        Lf = (lam + PI.log() + 2 * th + 4 / (PI * N)) * (1 + 1 / (PI * N)) + 1
        pre = pre and (Lf / (lam * Lam).sqrt() < 1)
        grow, main = arb(1), 256 * PI
        Rfac = 256 * Lf / PI                            # R_upper_frozen(T) <= Rfac pi/T <= Rfac/N
    if track == 'RH':
        X = grow * (1 + 2 * th) * (1 + 1 / (4 * PI * PI * N * N)) * brh * (3 * th * Lam / 2).exp() / (1 - th * th / 6)
        Mw = 2 / PI.sqrt() * (-c / 2).exp() * main * X
    else:
        CT = (1 + 1 / (PI * PI * N * N)).sqrt()
        X = (grow * (1 + 2 * th) * (1 + 3 / (4 * PI * PI * N * N)) * CT * brh * (3 * th * Lam).exp()
             / ((1 - th * th / 6) * (1 - 2 * th).sqrt()))
        Mw = (2 / PI).sqrt() * (-c).exp() * main * X
    u = 2 * lam.sqrt()
    kap_k = lambda k: arb(1) if k <= 1 else (u * u) / (u * u - (k - 1))  # N^2 M_k(u) <= kap_k u^(k-1)
    # Ew: coefficients at lam = 60 bound those at larger lam; Rfac <= (lam + b) times a constant with b fixed,
    # and (lam + b) lam^a e^{-lam} or e^{-lam/2} decrease
    nlo = 46 * lam
    P = trunc_poly(1 / nlo, (PI / nlo).sqrt(), 1 / (PI * nlo).sqrt())
    kap = 1 / (PI * nlo).sqrt()
    if track == 'RH':
        poly = pmul(P, [arb(1), kap / 2])
        Ew = 2 / PI.sqrt() * Rfac * (-lam).exp() * sum((cf * kap_k(k) * u ** (k - 1) for k, cf in enumerate(poly)), arb(0))
    else:
        poly = pmul(P, [arb(1), kap])
        CT = (1 + 1 / (PI * PI * N * N)).sqrt()
        Ew = (2 / PI.sqrt() * Rfac * CT * (-lam / 2).exp()
              * sum((cf * kap_k(k) * u ** (k - 1) for k, cf in enumerate(poly)), arb(0)))
    # Mn: (46 lam+1) R W e^{-T/10} Ap e^{Emax} with R W <= T Rfac N^-1 pi (1 + 1/T^2), T <= pi N (1 + 2 th)
    beta = 2 * (2 * lam.sqrt() + 1)
    nhi = 46 * lam + 1
    t1 = arb(1) / 10
    s1, c2_ = t1.sin(), (2 * t1).cos()
    Emax = ((2 * beta) ** 2 * s1 ** 2 + PI * (2 * t1).sin() * nhi + PI ** 2 * s1 ** 2 * (nhi / 6) ** 2) / (2 * c2_)
    Ap = narrow_prefactor(arb(2) if track == 'RH' else nhi, track)
    CTn = (1 + 1 / (PI * PI * N * N)).sqrt() if track == 'U' else arb(1)
    # R W <= Rfac pi T (1 + 3/(4T^2)) <= Rfac pi^2 N (1 + 2 th) (1 + 3/(4 pi^2 N^2)), e^{-T/10} <= e^{-pi N/10}
    Mn = (nhi * Rfac * PI * PI * N * (1 + 2 * th) * (1 + 3 / (4 * PI * PI * N * N)) * CTn * Ap
          * (Emax - t1 * PI * N).exp())
    # En: c_k(beta) <= (c_k(beta_60)/beta_60^2) beta^2 (all s-coefficients have beta-degree <= 2)
    P2 = trunc_poly(arb(1) / 2, beta, 1 / beta)
    if track == 'RH':
        poly2 = pmul(P2, [arb(1), 1 / (2 * beta)])
        En = Rfac * 2 * nhi ** arb(2.5) * beta * (-3 * lam).exp() * sum(
            (cf / (beta * beta) * kap_k(k) * u ** (k - 1) for k, cf in enumerate(poly2)), arb(0))
    else:
        poly2 = pmul(P2, [arb(1), 1 / beta])
        En = Rfac * CTn * 2 * nhi ** 3 * beta * (-3 * lam).exp() * sum(
            (cf / (beta * beta) * kap_k(k) * u ** (k - 1) for k, cf in enumerate(poly2)), arb(0))
    return Mw + Ew + Mn + En, dict(Mw=Mw, Ew=Ew, Mn=Mn, En=En, X=X), pre


def n0_table(count):
    """The explicit N_0 table with one of the three mass bounds (count = 'frozen', 'H' or 'GW')."""
    tag = {'frozen': 'frozen count', 'H': 'assuming (H)', 'GW': 'Lemma C2 (RH)'}[count]
    table, expect, cmins = {'frozen': (TABLE_FROZEN, EXPECT_N0_FROZEN, CMIN_FROZEN),
                            'H': (TABLE_H, EXPECT_N0, CMIN_H),
                            'GW': (TABLE_GW, EXPECT_N0_GW, CMIN_GW)}[count]
    out(f"[explicit N_0, {tag}] grid lam = m/500 on [lam_0, 60]; lam >= 60 by monotone majorants")
    res = {}
    for track, cs in table:
        for c in cs:
            m0, why = lambda0(c, track, count)
            check(m0 is not None, 'N_0', f'no lam_0 for {track} c={c} ({tag})')
            lam0 = arb(m0) / 500
            fl = lam0.exp().floor().unique_fmpz()          # exact floor of e^lam0 (None if not unique)
            check(fl is not None, 'N_0', 'e^lam0 straddles an integer')
            N0 = int(fl) + 1
            ph, parts, _ = Phi(lam0, arb(c), track, count)
            tb, tparts, pre = phi_tail_bound(c, track, count)
            finite(tb, 'N_0 tail', f'majorant for {track} c={c} ({tag})')
            check(pre, 'N_0 tail', f'preconditions at lam = 60 fail for {track} c={c} ({tag})')
            check(tb < H0, 'N_0 tail', f'lam >= 60 majorant not below h0 for {track} c={c} ({tag})')
            check(expect.get((track, c)) == N0, 'N_0', f'{track} c={c} ({tag}): N_0 = {N0}, expected {expect.get((track, c))}')
            kup = f"; K <= {K_upper(parts['T']).str(8)}" if count == 'H' else ''
            ok(f"explicit N_0, {tag}, {track} c={c}: lam_0 = {m0}/500, N_0 = ceil(e^lam_0) = {N0}; Phi(lam_0) = "
               f"{ph.str(6)} (Mw {parts['Mw'].str(3)}, Ew {parts['Ew'].str(3)}, En {parts['En'].str(3)}); "
               f"T_N0 = {parts['T'].str(8)}{kup}; lam >= 60 majorant {tb.str(6)} (factor X = {tparts['X'].str(8)}, "
               f"other three terms <= {fmt_up(tparts['Ew'] + tparts['Mn'] + tparts['En'])}); below lam_0: {why}  "
               f"({elapsed()})")
            res[(track, c)] = N0
    # the lam >= 60 majorant at the smallest c quoted in the note (it decreases in c: the factor e^{-c/2} or
    # e^{-c} of the main term dominates the O(theta) growth of X and of the other three terms)
    for track, cmin in cmins:
        tb, tparts, pre = phi_tail_bound(cmin, track, count)
        finite(tb, 'N_0 tail', f'majorant for {track} c={cmin} ({tag})')
        check(pre and tb < H0, 'N_0 tail', f'lam >= 60 majorant not below h0 for {track} c={cmin} ({tag})')
        ok(f"explicit N_0, {tag}, {track}: the lam >= 60 majorant at c = {cmin} is {tb.str(8)} < h0 = {H0.str(8)} "
           f"(other three terms <= {fmt_up(tparts['Ew'] + tparts['Mn'] + tparts['En'])}); it decreases in c")
    return res


# ---------------------------------------------------------------------------------------------- main
def main():
    global KEEP_GOING, VERBOSE
    args = sys.argv[1:]
    KEEP_GOING = '--keep-going' in args
    VERBOSE = '--verbose' in args
    quick = '--quick' in args
    if '--mutate' in args:
        name = args[args.index('--mutate') + 1]
        check(name in MUTATIONS, 'usage', f'unknown mutation {name}')
        MUT.add(name)
        print(f"MUTATION {name}: {MUTATIONS[name]}", flush=True)
    env = f"python-flint {flint.__version__}, {flint.ctx.prec}-bit working precision"

    if '--n0' in args:
        out(env)
        n0_table('frozen')
        n0_table('H')
        n0_table('GW')
        finish()

    if '--gw' in args:
        G = zeta_ordinates(620)
        R = tail_masses(G)
        ok(f"zeros: the first 620 ordinates from acb.zeta_zeros are strictly increasing ({env})  ({elapsed()})")
        gw_lemma_checks(G, R)
        n0_table('GW')
        finish()

    if '--gap' in args:
        G = zeta_ordinates(GAP_KP)
        R = tail_masses(G)
        ok(f"zeros: the first {GAP_KP} ordinates from acb.zeta_zeros are strictly increasing ({env}); "
           f"gamma_{GAP_KP} = {G[-1].str(15)}  ({elapsed()})")
        gw_setup()
        gw_mass_checks(G, R)
        run = Run((G, R))
        run.uniform(GAP_N, 'RH', 'abs', GAP_KP, f"[2,{GAP_N}] abs RH K'={GAP_KP}", EXPECT_GAP)
        finish()

    if '--n1000' in args:
        G = zeta_ordinates(3200)
        R = tail_masses(G)
        ok(f"zeros: the first 3200 ordinates from acb.zeta_zeros are strictly increasing ({env}); "
           f"gamma_600 = {G[599].str(12)}, gamma_3200 = {G[-1].str(15)}  ({elapsed()})")
        mA4, _ = corollary_A4(G, R, 600)
        rstar, n0s = theorem_A_prime_n0(arb(mA4.lower()))
        rng = {e: direct_node_range(G[-1], e) for e in n0s}
        check(n0s == EXPECT_A_N0 and rng == EXPECT_RANGE_3200, 'A4', f"n_0(eps) = {n0s}, n_max(eps) = {rng}")
        ok("Theorem A': with the first 3200 zeros and no counting bound, a sup-times-mass certificate at the node n "
           "fails for every K with gamma_K <= (pi - eps) n when " + node_ranges(n0s, rng))
        eps, H, Klb = class_C_lower(G, rstar, 1000)
        check(Klb == EXPECT_CLASSC_1000, 'A4', f'class C lower bound at node 1000: K >= {Klb}')
        ok(f"node 1000: eps = {eps} gives the factor > r*, so a sup-times-mass certificate needs gamma_K > "
           f"(pi - {eps}) 1000 = {H.str(7)}, i.e. K >= {Klb}")
        e1, v1 = asymptotic_A_check(rstar)
        Nmax = direct_epsN_range(G[-1])
        check(Nmax == EXPECT_EPSN[3200], 'A4', f'eps_N range: N <= {Nmax}')
        ok(f"eps_N = sqrt(8 pi log N/N): the factor is >= {v1.str(5)} > r* for every N >= 100, and pi N - "
           f"sqrt(8 pi N log N) < gamma_3200 for 100 <= N <= {Nmax}; for these N a sup-times-mass certificate at the "
           f"node N needs gamma_K > pi N - sqrt(8 pi N log N), with no counting bound")
        run = Run((G, R))
        for tr in ('RH', 'U'):
            run.uniform(1000, tr, 'abs', 3200, f'[2,1000] abs {tr} K\'=3200', EXPECT_N1000[('abs', tr, 3200)])
        finish()

    G = zeta_ordinates(620)          # 600 for the checks, a few more so that every index used stays in range
    R = tail_masses(G)
    ok(f"zeros: the first 620 ordinates from acb.zeta_zeros are strictly increasing ({env}); gamma_1 = "
       f"{G[0].str(12)}, gamma_200 = {G[199].str(12)}, gamma_214 = {G[213].str(12)}, gamma_226 = {G[225].str(12)}, "
       f"gamma_600 = {G[599].str(12)}  ({elapsed()})")
    run = Run((G, R))

    counting_consistency(G, R)
    gw_lemma_checks(G, R)
    soundness_checks(run)

    lemma_A3_checks()
    mA4, _ = corollary_A4(G, R, 600)
    rstar, n0s = theorem_A_prime_n0(arb(mA4.lower()))
    rng = {e: direct_node_range(G[599], e) for e in n0s}
    check(n0s == EXPECT_A_N0 and rng == EXPECT_RANGE_600, 'A4', f"n_0(eps) = {n0s}, n_max(eps) = {rng}")
    ok(f"Theorem A' with ||psi||_1 <= 1: [1 - (4 P_max/eps) e^(-eps^2 n/(4 pi))]/(1 + 3 e^(-2 pi n)) > r* = "
       f"{rstar.str(6)} for every n >= n_0(eps): " + ", ".join(f"n_0 = {v} (eps = {e})" for e, v in n0s.items())
       + "; with the first 600 zeros and no counting bound, a sup-times-mass certificate at the node n then fails "
       "for every K with gamma_K <= (pi - eps) n when " + node_ranges(n0s, rng) +
       "; assuming (H), for every n >= n_0(eps)")
    eps, H, Klb = class_C_lower(G, rstar, 100)
    check(Klb == EXPECT_CLASSC_100, 'A4', f'class C lower bound at node 100: K >= {Klb}')
    ok(f"node 100: eps = {eps} gives the factor > r*, so a sup-times-mass certificate needs gamma_K > "
       f"(pi - {eps}) 100 = {H.str(6)}, i.e. K >= {Klb}")
    e1, v1 = asymptotic_A_check(rstar)
    Nmax = direct_epsN_range(G[599])
    check(Nmax == EXPECT_EPSN[600], 'A4', f'eps_N range: N <= {Nmax}')
    ok(f"eps_N = sqrt(8 pi log N/N): at N = 100 eps = {e1.str(5)} and the factor is {v1.str(5)} > r*, and the factor "
       f"does not decrease for N >= 100; pi N - sqrt(8 pi N log N) < gamma_600 for 100 <= N <= {Nmax}, so for these N "
       f"a certificate at the node N needs gamma_K > pi N - sqrt(8 pi N log N) (the --n1000 mode extends the "
       f"range with 3200 zeros; assuming (H), every N >= 100)")
    l1 = []
    for n in (10, 100, 1000):
        b = psi_l1_upper(run.cert(n, (1.0, 4.0, 1.5)).ker) if n <= 100 else psi_l1_upper(Kernel(n, 1.0, 4.0, 1.5))
        check(b < 1, 'A4', f'||psi||_1 bound not below 1 at n={n}')
        l1.append(f"n = {n}: {b.upper().str(4)}")
    ok("||psi||_1 of the wide kernel (1.0, 4.0, 1.5) is at most " + ", ".join(l1))

    for tr in ('RH', 'U'):
        per = []
        for n in range(2, 11):
            best, _ = run.node_threshold(n, tr, 'abs', 200)
            per.append(None if best is None else best[1])
            if best is not None and best[1] >= 1:      # minimality: K0 - 1 fails strictly for every set
                check(run.strict_fail_at(n, tr, 'abs', 200, best[1] - 1), 'per-node',
                      f'{tr} node {n}: K = {best[1] - 1} not shown to fail strictly')
            check(any(passes(run.cert(n, par).book_cert(200, tr)) for par in PLIST), 'per-node',
                  f"{tr} node {n}: the book certificate fails at K' = 200, so K > K' is not covered")
        check(per == EXPECT_PERNODE10, 'per-node', f'{tr}: {per}')
        ok(f"per-zero certificate, per-node thresholds on [2,10], abs {tr} K'=200: {per} for n = 2..10 (each K0 - 1 "
           f"fails for every parameter set with lower end points above h0; every node passes the book certificate "
           f"at K' = 200)")
    jobs = [(10, 'abs', 'RH', 200), (10, 'abs', 'U', 200)]
    if quick:
        jobs += [(100, 'abs', 'RH', 214)]
    else:
        jobs += [(100, 'abs', 'RH', 214), (100, 'abs', 'U', 214), (100, 'abs', 'RH', 226), (100, 'abs', 'U', 226),
                 (100, 're', 'RH', 226), (100, 're', 'U', 226),
                 (100, 'sum', 'RH', 226), (100, 'sum', 'U', 226), (100, 'sum', 'U', 600)]
    for (N, var, tr, Kp) in jobs:
        run.uniform(N, tr, var, Kp, f'[2,{N}] {var} {tr} K\'={Kp}', EXPECT_THRESHOLDS[(N, var, tr, Kp)])
    out(f"  integrals computed: {sum(len(c._Z) for c in run.cache.values())}, kernels: {len(run.cache)}  ({elapsed()})")

    if not quick:
        n0_table('frozen')
        n0_table('H')
        n0_table('GW')
    finish()


if __name__ == '__main__':
    main()
