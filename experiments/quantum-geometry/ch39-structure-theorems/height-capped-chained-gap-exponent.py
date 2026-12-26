#!/usr/bin/env python3
"""Finite replay for height-capped-chained-gap-exponent.md.

A ray is a pair (s,t) of coprime integers s,t >= 0 with angle theta = 2 arctan(t/s) and height max(s,t).
Delta_N(M) is the least value of N cos(theta0) - sum cos(theta_i) over N rays of height at most M with
sum theta_i >= N theta0.  Here theta0 = pi/6, tau = 2 - sqrt(3) and G_3 = Delta_6/2.

  Part A   every numerical constant used in Lemma 4 and Theorem 2
  Part B   exact minima of G_3(M), the bound 0.0419 M^(-24/7) and the norm identity of Theorem 1
  Part C   exact minima of Delta_2(M), with the family of rays behind the upper bound
  Part D   exact minima of Delta_3(M)
  Part E   the construction of Theorem 3 at M = 10^12 and 10^16, exactly
  Part F   two polynomial identities on a grid that proves them

The searches order the choices in floating point with tolerances 1e-11 and 1e-12.  Everything within a
tolerance is decided exactly: angle sums by an integer quadrant count, cosine sums as fractions.  Standard
library, no input, nothing random.

Run:
    python3 experiments/quantum-geometry/ch39-structure-theorems/height-capped-chained-gap-exponent.py
"""

import itertools
import math
import sys
from bisect import bisect_left
from decimal import Decimal, getcontext
from fractions import Fraction
from math import gcd, isqrt

CHECKS = 0
FAILURES = 0
CASES = {}


def check(cond, label, where=""):
    """collect one case of a claim; report() prints one line per claim."""
    entry = CASES.setdefault(label, [0, 0, ""])
    entry[0] += 1
    if not cond:
        entry[1] += 1
        entry[2] = entry[2] or str(where)


def report():
    global CHECKS, FAILURES
    for label, (cases, bad, where) in CASES.items():
        CHECKS += 1
        if bad:
            FAILURES += 1
            print("FAIL %s: got %d failing cases, expected 0 (first: %s)" % (label, bad, where))
        else:
            print("ok   %s%s" % (label, "" if cases == 1 else " (%d cases)" % cases))
    CASES.clear()


R3 = math.sqrt(3.0)
TH0 = math.pi / 6
TAU = 2 - R3
A_ = -(3 + 2 * R3) / 2          # a
B_ = (2 + R3) / 2                # b
EPS = 2 + R3                     # fundamental unit of Z[sqrt3]

# ---------------------------------------------------------------- Q(sqrt3) arithmetic
class K:
    """x + y*sqrt(3) with rational x, y."""
    __slots__ = ("x", "y")
    def __init__(self, x, y=0):
        self.x = Fraction(x); self.y = Fraction(y)
    def __add__(s, o): return K(s.x + o.x, s.y + o.y)
    def __sub__(s, o): return K(s.x - o.x, s.y - o.y)
    def __mul__(s, o): return K(s.x * o.x + 3 * s.y * o.y, s.x * o.y + s.y * o.x)
    def conj(s): return K(s.x, -s.y)
    def norm(s): return s.x * s.x - 3 * s.y * s.y
    def inv(s):
        n = s.norm(); return K(s.x / n, -s.y / n)
    def __truediv__(s, o): return s * o.inv()
    def __eq__(s, o): return s.x == o.x and s.y == o.y
    def __hash__(s): return hash((s.x, s.y))
    def dec(s):
        return Decimal(s.x.numerator) / Decimal(s.x.denominator) + \
               Decimal(s.y.numerator) / Decimal(s.y.denominator) * SQ3D
    def sign(s):
        # exact sign of x + y sqrt3
        x, y = s.x, s.y
        if y == 0: return (x > 0) - (x < 0)
        if x == 0: return (y > 0) - (y < 0)
        if (x > 0) == (y > 0): return 1 if x > 0 else -1
        # opposite signs: compare x^2 with 3 y^2
        if x * x > 3 * y * y: return 1 if x > 0 else -1
        return 1 if y > 0 else -1

getcontext().prec = 120
SQ3D = Decimal(3).sqrt()

def alpha(s, t):      # alpha = t - s*tau = (t - 2s) + s sqrt3
    return K(t - 2 * s, s)

# ---------------------------------------------------------------- exact angle test
def quad(X, Y):
    if X > 0 and Y >= 0: return 0
    if X <= 0 and Y > 0: return 1
    if X < 0 and Y <= 0: return 2
    return 3

def admissible(rays, N):
    """exact test of sum theta_i >= N*pi/6 where theta = 2 arg(s + i t)."""
    X, Y, q = 1, 0, 0
    for (s, t) in rays:
        X, Y = X * s - Y * t, X * t + Y * s
        qq = quad(X, Y)
        if qq != q % 4:
            assert qq == (q + 1) % 4
            q += 1
    # total arg = q*pi/2 + arg(X+iY) reduced into quadrant q mod 4
    if N == 6: return q >= 1
    if q >= 1: return True
    if N == 2: return 3 * Y * Y >= X * X          # arg >= pi/6
    if N == 3: return Y >= X                       # arg >= pi/4
    if N == 4: return Y * Y >= 3 * X * X           # arg >= pi/3
    raise ValueError

def cosr(s, t): return Fraction(s * s - t * t, s * s + t * t)

def ufl(s, t): return 2 * math.atan2(t, s) - TH0
def cost_fl(s, t):
    u = ufl(s, t); return 2 * math.sin(TH0 + u / 2) * math.sin(u / 2)
def gfl(u):
    # g(u) = cos(th0)(1 - cos u) - sin(th0)(u - sin u), evaluated without cancellation
    if abs(u) < 0.01:
        u2 = u * u
        ums = u * u2 / 6 * (1 - u2 / 20 * (1 - u2 / 42 * (1 - u2 / 72)))
    else:
        ums = u - math.sin(u)
    return math.cos(TH0) * 2 * math.sin(u / 2) ** 2 - math.sin(TH0) * ums

def kpow(x, k):
    r = K(1)
    for _ in range(k): r = r * x
    return r

def ray_of(al):
    """(s,t) of a primitive alpha = x + y sqrt3 in Z[sqrt3] with alpha' < 0."""
    x, y = al.x, al.y
    assert x.denominator == 1 and y.denominator == 1
    x, y = int(x), int(y)
    return (y, x + 2 * y)


# ---------------------------------------------------------------- Part A: constants
print("== A. constants")
check(abs(A_ * B_ + 6.031088913) < 1e-8, "ab")
t05 = math.tan(0.05)
check(t05 < 0.05005 and t05 / 0.05 < 1.000835, "tan(0.05)")
den = abs(A_) - B_ * 0.05005
check(den > 3.13865, "|a|-b*0.05005")
check(0.05005 / den < 0.015947, "rho bound 0.015947")
check(1.000835 / (2 * den) < 0.159437, "rho <= 0.159437 |u|")
q = 1 - B_ * 0.015947
check(q > 0.970144, "1 - b rho")
check(2 * abs(A_) * B_ * B_ / 0.970144 < 23.202 and (2 / 3) * (abs(A_) / 0.970144) ** 3 < 24.652, "cubic remainder pieces")
check(23.202 + 24.652 < 48 and 48 * 0.015947 < 0.7655, "E <= 48 rho^3")
check(2 * abs(A_ * B_) > 12.0621 and 12.0622 + 0.7655 < 12.828, "2|ab| +- 0.7655")
check(12.828 * 0.159437 ** 2 < 0.32634 and 2 * 0.4243 > 0.32634, "0.32634 <= 2 kappa")
check(math.sqrt(3) / 4 - math.sqrt(3) / 48 * 0.01 - 0.1 / 12 > 0.4243, "kappa = 0.4243")
check(math.tan((TH0 - 0.1) / 2) > 0.21502 and (2 + R3) - 0.21502 < 3.5171, "lambda = 3.5171")
Rc = 0.159437 / math.sqrt(0.4243)
check(Rc < 0.244767, "R <= 0.244767 sqrt V")
def Kconst(N):
    return (abs(A_) / (N * 3.5171 ** (2 * N) * 0.244767 ** (N - 1))) ** (2 / (N + 1))
K6, K3 = Kconst(6), Kconst(3)
check(K6 > 0.0838 and K3 > 0.0974, "K_6 > 0.0838, K_3 > 0.0974  (%.5f, %.5f)" % (K6, K3))
check(2 * abs(A_) / 3.5171 ** 2 > 0.5225, "K_2 = 2|a|/lambda^2 > 0.5225")
gmin = min(gfl(0.1), gfl(-0.1), gfl(5 * math.pi / 6))
check(gmin > 0.00424, "g_min > 0.00424")
# dense grids (sanity for the analytic lemmas, which are proved in the text)
def grid_points(lo, hi, n=20001):
    return (lo + (hi - lo) * i / (n - 1) for i in range(n))

def g_plain(u): return math.cos(TH0) * (1 - math.cos(u)) - math.sin(TH0) * (u - math.sin(u))
def u_of_rho(r): return 2 * math.atan(A_ * r / (1 - B_ * r))
def rho_of_u(u):
    x = math.tan(u / 2); return x / (A_ + B_ * x)
check(all(g_plain(u) >= 0.4243 * u * u - 1e-15 for u in grid_points(-0.1, 0.1)), "grid: g >= 0.4243 u^2")
check(all(g_plain(u) >= 0.00424 for u in grid_points(-math.pi / 6, 5 * math.pi / 6) if abs(u) >= 0.1),
      "grid: g >= 0.00424 for |u| >= 0.1")
check(all(abs(u_of_rho(r) - 2 * A_ * r - 2 * A_ * B_ * r * r) <= 48 * abs(r) ** 3 + 1e-15
          for r in grid_points(-0.015947, 0.015947)), "grid: |E| <= 48|rho|^3")
check(all(abs(rho_of_u(u)) <= 0.159437 * abs(u) + 1e-15 for u in grid_points(-0.1, 0.1)),
      "grid: |rho| <= 0.159437|u|")
# identity tan(u/2) = a rho/(1 - b rho) exactly in Q(sqrt3) for sample rays
aK = K(Fraction(-3, 2), -1); bK = K(1, Fraction(1, 2)); tauK = K(2, -1); taupK = K(2, 1)
for (s, t) in [(4, 1), (15, 4), (153, 41), (7, 3), (1, 0), (2, 1), (5, 1), (933, 250)]:
    al = alpha(s, t); alp = al.conj(); rho = al / alp
    lhs = (K(t) - K(s) * tauK) / (K(s) + K(t) * tauK)
    rhs = (aK * rho) / (K(1) - bK * rho)
    check(lhs == rhs, "identity (a) of Lemma 2 on sample rays", (s, t))
    check(alp == K(t) - K(s) * taupK, "alpha' = t - s tau' on sample rays", (s, t))

# ---------------------------------------------------------------- generic exact search
def near_rays(M, K_):
    c = []
    for s in range(1, M + 1):
        t0 = int(TAU * s)
        for t in range(max(0, t0 - 2), min(M, t0 + 3) + 1):
            if gcd(s, t) == 1:
                c.append((abs(ufl(s, t)), s, t))
    c.sort()
    return [(s, t) for _, s, t in c[:K_]]

def window_rays(M, V0):
    """all rays of height <= M with g(u) <= V0 (superset filter, exact afterwards)."""
    lim = V0 * (1 + 1e-6) + 1e-300
    out = []
    if V0 >= 0.004 or M <= 40:
        for s in range(0, M + 1):
            for t in range(0, M + 1):
                if gcd(s, t) == 1 and gfl(ufl(s, t)) <= lim:
                    out.append((s, t))
        return out
    umax = math.sqrt(V0 / 0.4243) * (1 + 1e-6)
    lo_sl, hi_sl = math.tan((TH0 - umax) / 2), math.tan((TH0 + umax) / 2)
    for s in range(1, M + 1):
        for t in range(max(0, int(s * lo_sl) - 1), min(M, int(s * hi_sl) + 2) + 1):
            if gcd(s, t) == 1 and gfl(ufl(s, t)) <= lim:
                out.append((s, t))
    return out

def exact_S(cfg): return sum((cosr(s, t) for s, t in cfg), Fraction(0))

def search_mitm(W, N, h1):
    """exact max of S over admissible N-multisets of W; split N = h1 + (N - h1)."""
    u = [ufl(s, t) for s, t in W]; c = [cost_fl(s, t) for s, t in W]
    def sums(h):
        return [(sum(u[k] for k in T), sum(c[k] for k in T), T)
                for T in itertools.combinations_with_replacement(range(len(W)), h)]
    first = sums(h1)
    second = sorted(first if N == 2 * h1 else sums(N - h1), key=lambda z: z[0])
    if not first or not second: return None
    keys = [z[0] for z in second]
    suf = [math.inf] * (len(second) + 1)            # least cost from a position to the end
    for j in range(len(second) - 1, -1, -1): suf[j] = min(suf[j + 1], second[j][1])
    DEL, TOL = 1e-11, 1e-12
    lo = [bisect_left(keys, DEL - z[0]) for z in first]
    blo = [bisect_left(keys, -DEL - z[0]) for z in first]
    vmin = min(z[1] + suf[l] for z, l in zip(first, lo))
    cand = []
    for i, (_, c1, _) in enumerate(first):
        # from blo to lo the angle sum is too close to the bound for floating point
        for j in range(blo[i], lo[i]):
            if c1 + second[j][1] <= vmin + TOL: cand.append((i, j))
        if c1 + suf[lo[i]] <= vmin + TOL:
            cand += [(i, j) for j in range(lo[i], len(second)) if c1 + second[j][1] <= vmin + TOL]
    best = None
    for i, j in cand:
        cfg = [W[k] for k in first[i][2]] + [W[k] for k in second[j][2]]
        if not admissible(cfg, N): continue
        S = exact_S(cfg)
        if best is None or S > best[0]: best = (S, sorted(cfg))
    return best

def exact_min(M, N, Kn, h1):
    W0 = near_rays(M, Kn)
    b0 = search_mitm(W0, N, h1)
    V0 = N * math.cos(TH0) - float(b0[0])
    W = window_rays(M, V0 + 1e-15)
    b = search_mitm(W, N, h1)
    assert b is not None
    check(b[0] >= b0[0], "N = %d: the exhaustive search is not worse than its seed" % N, M)
    return b, len(W)

def Vdec(S, N):  # exact V = N cos(pi/6) - S as Decimal
    return Decimal(N) * SQ3D / 2 - Decimal(S.numerator) / Decimal(S.denominator)

# ---------------------------------------------------------------- Part B: n = 3, N = 6
report()
print("== B. exact minima of G_3")
Ms = list(range(1, 41)) + [48, 64, 80, 100, 128, 160, 200, 256, 320, 448, 640, 896, 1280,
                            1800, 2048, 2560, 3600, 5120, 8800, 12000, 16000]
prevG = None
rows = []
for M in Ms:
    (S, cfg), w = exact_min(M, 6, 50, 3)
    V = Vdec(S, 6); G = V / 2
    I3 = 3 - S / 2
    if M == 4: check(I3 == Fraction(37, 85), "I_3(4) = 37/85", I3)
    if M == 5:
        check(I3 == Fraction(917, 2210), "I_3(5) = 917/2210", I3)
        check(sorted(cfg) == sorted([(3, 1), (3, 1), (4, 1), (4, 1), (4, 1), (5, 1)]), "the optimal rays at M = 5 are (3,1)^2 (4,1)^3 (5,1)")
    if prevG is not None: check(G <= prevG, "G_3 does not increase", M)
    if M in (1, 2): print("  M=%d: optimum %s, S=%s, G_3=(3*sqrt3-S)/2=%.6f" % (M, cfg, S, float(G)))
    # Proposition 0: one-hinge realisation in R^3 needs, after sorting the angles,
    # sum_{i<6} th_i <= pi and sum_{i<=4} th_i - th_5 <= pi - th_6
    th = sorted(2 * math.atan2(t, s) for s, t in cfg)
    Phi = sum(th[:4])
    check(Phi + th[4] <= math.pi + 1e-12 and Phi - th[4] <= math.pi - th[5] + 1e-9
          and th[4] - Phi <= math.pi - th[5] + 1e-9, "Proposition 0: the optimum can be realised in space", M)
    prevG = G
    Mf = Decimal(M)
    check(G >= Decimal("0.0419") * Mf ** (Decimal(-24) / 7), "G_3(M) >= 0.0419 M^(-24/7)", M)
    # norm identity of Theorem 1 on the optimum: sum rho = A/B, |N(A)| >= 1
    if M >= 4:
        al = [alpha(s, t) for s, t in cfg]
        A = K(0)
        for i in range(6):
            term = al[i]
            for j in range(6):
                if j != i: term = term * al[j].conj()
            A = A + term
        B = K(1)
        for x in al: B = B * x.conj()
        srho = K(0)
        for x in al: srho = srho + x / x.conj()
        check(srho == A / B, "the sum of the rho_i is A/B at the optimum", M)
        nA = A.norm()
        check(nA.denominator == 1 and nA != 0, "the norm of A is a nonzero integer at the optimum", M)
        rows.append((M, float(G), float(G * Mf ** (Decimal(24) / 7)), int(nA), w))
    else:
        rows.append((M, float(G), float(G * Mf ** (Decimal(24) / 7)), None, w))
for r in rows:
    if r[0] in (4, 5, 10, 20, 40, 100, 320, 448, 1280, 2560, 3600, 5120, 8800, 12000, 16000):
        print("  M=%5d  G_3=%.4e  G_3*M^(24/7)=%7.3f  N(A)=%s  window=%d" % r)
prod = [r[2] for r in rows if r[0] >= 20]
print("  G_3*M^(24/7) over the computed caps 20<=M<=16000: min %.2f max %.2f" % (min(prod), max(prod)))
check(len(prod) == 42 and 9.5 <= min(prod) and max(prod) <= 45.4, "9.5 <= G_3(M) M^(24/7) <= 45.4 at 42 caps from 20 to 16000")

# ---------------------------------------------------------------- Part C: N = 2
report()
print("== C. exact minima of Delta_2 (sum >= 60 deg)")
mins = []
for M in list(range(1, 61)) + [100, 200, 400, 800]:
    (S, cfg), w = exact_min(M, 2, 200, 1)
    V = Vdec(S, 2); Mf = Decimal(M)
    check(V <= 17 / Mf ** 2, "Delta_2(M) <= 17 M^-2", M)
    check(V >= Decimal("0.5225") / Mf ** 2, "Delta_2(M) >= 0.5225 M^-2", M)
    mins.append(float(V * Mf ** 2))
    # trace formula: rho1 + rho2 = Tr(a1 a2')/(a1' a2'), Tr even
    if M >= 12:
        a1, a2 = alpha(*cfg[0]), alpha(*cfg[1])
        tr = a1 * a2.conj() + a1.conj() * a2
        check(tr.y == 0 and tr.x.denominator == 1 and tr.x % 2 == 0 and tr.x != 0, "the trace of alpha_1 alpha_2' is even and nonzero at the optimum", M)
print("  Delta_2*M^2: min %.6f max %.3f (M>=12: min %.6f)" % (min(mins), max(mins), min(mins[11:])))
check(0.58685 < min(mins) < 0.58686 and mins.index(min(mins)) == 48, "the least Delta_2(M) M^2 is 0.58685... at M = 49")
# upper-bound family of Section 4: rays of eps^-k (1 + sqrt3), two copies, valid for s_k <= M < s_{k+1}
fam2 = []
for k in range(2, 42):
    al = kpow(K(2, -1), k) * K(1, 1)
    fam2.append(ray_of(al))
worst = Decimal(0)
for k in range(len(fam2) - 1):
    (s, t), (s1, t1) = fam2[k], fam2[k + 1]
    check(gcd(s, t) == 1 and t < s and admissible([(s, t), (s, t)], 2), "family for Delta_2: coprime rays, two copies reach 60 degrees", k)
    V = Vdec(2 * cosr(s, t), 2)
    check(V > 0, "family for Delta_2: V > 0", k)
    worst = max(worst, V * Decimal(s1 - 1) ** 2)
check(worst <= 17, "family for Delta_2: V_k (s_(k+1) - 1)^2 <= 17 for 2 <= k <= 40")
lim2 = abs(A_) * EPS ** 3 / 6 * (R3 - 1) ** 2
check(lim2 < 15.01 and 15.006 * (1 + 2 * abs(A_) / EPS ** 5) * (1 + (1 + R3) / (R3 - 1) / EPS ** 8) ** 2 < 15.2,
      "family for Delta_2: constant for large k")
print("  family (3,1),(11,3),...: first rays %s, max V*(s_next-1)^2 = %.3f, limit %.3f" % (fam2[:4], float(worst), lim2))

# ---------------------------------------------------------------- Part D: N = 3
report()
print("== D. exact minima of Delta_3 (sum >= 90 deg)")
m3 = []
for M in list(range(1, 13)) + [20, 40, 80, 160, 320, 640]:
    (S, cfg), w = exact_min(M, 3, 120, 1)
    V = Vdec(S, 3); Mf = Decimal(M)
    check(V >= Decimal("0.0974") / Mf ** 3, "Delta_3(M) >= 0.0974 M^-3", M)
    if M >= 10: m3.append(float(V * Mf ** 3))
print("  Delta_3*M^3:", " ".join("%.2f" % x for x in m3))
check(3.28 <= min(m3) and max(m3) <= 23.8, "3.28 <= Delta_3(M) M^3 <= 23.8 at the computed caps from 10 to 640")

# ---------------------------------------------------------------- Part E: Theorem 3 construction
report()
print("== E. construction of Theorem 3")
def primes_upto(n):
    sv = bytearray([1]) * (n + 1); sv[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sv[i]: sv[i * i::i] = bytearray(len(sv[i * i::i]))
    return [i for i in range(n + 1) if sv[i]]

EPSK = K(2, 1); EPSKI = K(2, -1)
def family(X):
    fam = []
    for p in primes_upto(X):
        if p <= X // 2 or p % 12 != 1: continue
        sol = None
        for y in range(0, 10 * isqrt(p) + 10):
            x2 = p + 3 * y * y; x = isqrt(x2)
            if x * x == x2: sol = (x, y); break
        check(sol is not None, "every prime p = 1 mod 12 used is x^2 - 3y^2", p)
        beta = K(sol[0], sol[1])                       # norm p > 0, beta > 0, beta' > 0
        # normalise r = beta/beta' into [X, eps^2 X)
        for _ in range(400):
            r = (beta / beta.conj()).dec()
            if r < X: beta = beta * EPSK
            elif r >= Decimal(X) * EPSK.dec() ** 2: beta = beta * EPSKI
            else: break
        r = beta / beta.conj()
        check(beta.norm() == p and beta.sign() > 0 and beta.conj().sign() > 0, "beta has norm p and is totally positive", p)
        check(Decimal(X) <= r.dec() < Decimal(X) * EPSK.dec() ** 2, "beta/beta' lies in [X, eps^2 X)", p)
        fam.append((p, beta, r))
    return fam

def construct(M):
    # largest k with eps^k <= M
    k = int(math.floor(math.log(M) / math.log(EPS)))
    while kpow(EPSK, k + 1).dec() <= M: k += 1
    while kpow(EPSK, k).dec() > M: k -= 1
    Cp = 12.828 * 36 * EPS ** 11 / (2 * abs(A_))
    X = int((M * M / Cp) ** (1 / 7))
    while X ** 7 * Cp > M * M: X -= 1
    fam = family(X)
    m = len(fam)
    trip = list(itertools.combinations_with_replacement(range(m), 3))
    sums = {}
    for T in trip:
        sK = fam[T[0]][2] + fam[T[1]][2] + fam[T[2]][2]
        check(sK not in sums, "the sums of three ratios are distinct (Lemma 5)", M)
        sums[sK] = T
    vals = sorted(((v.dec(), v, T) for v, T in sums.items()), key=lambda z: z[0])
    # closest pair (pigeonhole guarantees one within (range)/(#-1))
    bi = min(range(len(vals) - 1), key=lambda i: vals[i + 1][0] - vals[i][0])
    lo, hi = vals[bi], vals[bi + 1]
    e = hi[0] - lo[0]
    span = vals[-1][0] - vals[0][0]
    check(e <= span / (len(vals) - 1), "two sums are as close as the pigeonhole principle says", M)
    liou = Decimal(1) / (Decimal(6) * EPSK.dec() ** 5 * Decimal(X) ** 5)
    check(e >= liou, "their difference is at least 1/(6 eps^5 X^5)", M)
    ek = kpow(EPSKI, k)
    rays = []
    rhos = []
    for idx in lo[2]:                                  # smaller sum: plain rays, rho > 0
        al = K(-1) * ek * fam[idx][1]
        check(al.conj().sign() < 0, "alpha' < 0 for the six rays", M)
        rays.append(ray_of(al)); rhos.append(al / al.conj())
    for idx in hi[2]:                                  # larger sum: companions, rho < 0
        al = K(-1) * ek * fam[idx][1]
        gm = K(0, 1) * al
        g = gcd(int(gm.x), int(gm.y))
        alt = K(-1) * K(gm.x / g, gm.y / g)
        check(alt.conj().sign() < 0, "alpha' < 0 for the six rays", M)
        check(alt / alt.conj() == K(-1) * (al / al.conj()), "the companion ray has the opposite rho", M)
        rays.append(ray_of(alt)); rhos.append(alt / alt.conj())
    for s, t in rays:
        check(s > 0 and t > 0 and gcd(s, t) == 1 and max(s, t) <= M, "the six rays are positive, coprime and of height at most M", (s, t))
    check(admissible(rays, 6), "the six angles have sum at least pi", M)
    S = exact_S(rays); V = Vdec(S, 6)
    Mf = Decimal(M)
    lowb = Decimal("0.0838") * Mf ** (Decimal(-24) / 7)
    L = Decimal(M).ln()
    upb = Mf ** (Decimal(-18) / 7) * L ** 3
    check(V >= lowb, "the deficit is at least 0.0838 M^(-24/7)", M)
    print("  M=%.0e X=%d |F|=%d k=%d  V=%.3e  V*M^(24/7)=%.3g  V/(M^(-18/7) log^3 M)=%.3g" %
          (M, X, m, k, V, V * Mf ** (Decimal(24) / 7), V / upb))
    return V / upb

for M in [10 ** 12, 10 ** 16]:
    construct(M)

# ---------------------------------------------------------------- Part F: identities
report()
print("== F. identities on a proving grid")
grid = range(-2, 3)   # 5 points per variable; both identities have degree <= 2 per variable
okT = okN = True
for s1, t1, s2, t2 in itertools.product(grid, repeat=4):
    a1, a2 = alpha(s1, t1), alpha(s2, t2)
    tr = a1 * a2.conj() + a1.conj() * a2
    okT &= (tr == K(2 * s1 * s2 - 4 * s1 * t2 - 4 * s2 * t1 + 2 * t1 * t2))
    F = lambda s, t: t * t - 4 * t * s + s * s
    Ft = lambda s, t: s * s + 4 * s * t + t * t
    Xp, Yp, dt = s1 * s2 - t1 * t2, s1 * t2 + s2 * t1, s1 * t2 - t1 * s2
    okN &= (2 * (3 * Yp * Yp - Xp * Xp) == 8 * dt * dt - (F(s1, t1) * Ft(s2, t2) + F(s2, t2) * Ft(s1, t1)))
check(okT, "trace formula Tr(a1 a2') = 2s1s2 - 4s1t2 - 4s2t1 + 2t1t2")
check(okN, "norm-form identity 3Y^2 - X^2 = 4det^2 - (F1~F2 + F2~F1)/2")

report()
print()
print(CHECKS, "checks,", FAILURES, "failures")
sys.exit(1 if FAILURES else 0)
