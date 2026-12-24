"""Zero-moment lower bound for the limiting width of a pair of staircase tables (Appendix C.13.4).

Notation of the text.  A table of length L >= 2 is a list of rationals rho_1, ..., rho_L with
sum_m m rho_m = L.  Its distribution sigma has mass rho_m at n = L/m, and
    G(y) = int {y/n} dsigma(n) = sum_m rho_m {m y / L}.
G has period L and G(y) = y for 0 <= y < 1.  A lower table has G >= 0 on [1, L), an upper table
G <= 0 there.  The distance of a lower table from the limit is log2(e) int_1^oo G y^-2 dy, that
of an upper table is 2/L minus this, and the limiting width W of a pair is their sum.

Claim.  Every lower or upper table of length L >= 2 is at distance at least 5/(41 sqrt(L)) from
the limit, so every pair of tables of length L >= 2 has W >= 10/(41 sqrt(L)).

Proof (written out in optimal-table-width-zero-moment.md).
  (a) For real n >= 1 and 0 < Re s < 1,
          int_1^oo {y/n} y^(-s-1) dy = 1/((s-1) n) - zeta(s)/(s n^s).
      At a zero rho of zeta with 0 < Re rho < 1 the second term vanishes, and the normalization
      int dsigma/n = 1 gives   int_1^oo G(y) y^(-rho-1) dy = 1/(rho-1)   for every table.
  (b) Periodicity folds both integrals onto one period (Hurwitz zeta(s, x) = sum_k (k+x)^-s):
          int_1^oo G y^(-s-1) dy = L^(-s-1) int_0^L G(u) zeta(s+1, x(u)) du,
      x(u) = u/L for 1 <= u < L and x(u) = 1 + u/L for 0 <= u < 1, so 0 < x(u) <= 3/2.
      With kappa = inf_{0<x<=3/2} zeta(2,x)/|zeta(rho+1,x)| the triangle inequality gives
          int_1^oo |G| y^-2 dy >= kappa L^(Re rho - 1) / |rho - 1|.
  (c) Both distances are at least log2(e) int_1^oo |G| y^-2 dy when L >= 2.
  For the first zero this program certifies Re rho = 1/2, |rho - 1| < 14.1437 and kappa > 1.198,
  which gives log2(e) kappa / |rho - 1| > 5/41.

Checks.
  Part 1 (zero).  Hardy's Z(t) = exp(i theta(t)) zeta(1/2 + i t) is real and continuous; its
  enclosures at t = 14.1347 and t = 14.1348 have opposite signs, so zeta has a zero
  rho0 = 1/2 + i g0 with 14.1347 < g0 < 14.1348.  Bisection narrows the interval for Part 2.
  Part 2 (identity, a numerical check of (a) and (b), not used by Part 3).  For two sample tables
  the folded integral is evaluated in closed form (antiderivatives of zeta(s+1,x) and
  x zeta(s+1,x) are -zeta(s,x)/s and -x zeta(s,x)/s - zeta(s-1,x)/(s(s-1))) and compared with
  1/(s-1) - zeta(s) P(s)/s, P(s) = sum_m rho_m (m/L)^s, at two points of the strip, and with
  1/(rho0-1) at the narrowed zero.
  Part 3 (constants).  On (0, 1/10]: zeta(2,x) >= x^-2 and |zeta(rho+1,x)| <= x^-3/2 + zeta(3/2),
  so the ratio is at least 1/(x^1/2 + zeta(3/2) x^2), which decreases in x.  On [1/10, 3/2], a
  grid of step h = 10^-4: on [a, a+h], zeta(2,x) >= zeta(2,a+h) and
  |zeta(s,x)| <= |zeta(s,a)| + h |s| zeta(5/2,a), since d/dx zeta(s,x) = -s zeta(s+1,x).  All
  quantities are Arb balls, and s = 3/2 + i g0 is evaluated on the whole interval of g0.

Run with Python 3 and python-flint 0.9.0:
    python3 optimal-table-width-zero-moment-certificate.py
It prints the enclosures and ends with "all checks passed"; any failed check stops it with an
assertion error.  It takes about two seconds.
"""
from fractions import Fraction as F
from math import gcd
import time

from flint import acb, arb, ctx


def hardy_Z(t):
    """Enclosure of Hardy's Z(t); the imaginary part is returned to show that it contains 0."""
    t = arb(t)
    theta = acb(arb(1) / 4, t / 2).lgamma().imag - t / 2 * arb.pi().log()
    val = acb(theta.cos(), theta.sin()) * acb(arb(1) / 2, t).zeta()
    return val.real, val.imag


def sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise AssertionError('sign of Z not determined: %s' % x)


# ---------------------------------------------------------------- Part 1: the zero
ctx.prec = 96
T1, T2 = '14.1347', '14.1348'
Z1, I1 = hardy_Z(T1)
Z2, I2 = hardy_Z(T2)
print('Part 1  Z(%s) = %s   imaginary part %s' % (T1, Z1.str(6), I1.str(3)))
print('        Z(%s) = %s   imaginary part %s' % (T2, Z2.str(6), I2.str(3)))
assert sign(Z1) != sign(Z2)
print('        Z changes sign: zeta has a zero 1/2 + i g0 with %s < g0 < %s' % (T1, T2))

ctx.prec = 200
lo, hi, s_lo = F(T1), F(T2), sign(hardy_Z(T1)[0])
for _ in range(90):
    mid = (lo + hi) / 2
    sm = sign(hardy_Z(arb(mid.numerator) / mid.denominator)[0])
    if sm == s_lo:
        lo = mid
    else:
        hi = mid
assert hi - lo < F(1, 10**26)
print('        bisection: g0 lies in an interval of width < 1e-26 starting at %.25f' % float(lo))


# ---------------------------------------------------------------- Part 2: the identity
def farey(L):
    return sorted({F(a, b) for b in range(2, L + 1) for a in range(1, b) if gcd(a, b) == 1})


def staircase(rho, z):
    return sum(r * ((m * z.numerator) // z.denominator) for m, r in enumerate(rho, 1))


def folded_integral(rho, s):
    """int_1^oo G(y) y^(-s-1) dy by the closed form of (b); rho is a list of Fractions."""
    L = len(rho)
    s = acb(s)
    F1 = lambda x: -acb(s).zeta(acb(x)) / s
    F2 = lambda x: -acb(x) * acb(s).zeta(acb(x)) / s - acb(s - 1).zeta(acb(x)) / (s * (s - 1))
    q = lambda x: arb(x.numerator) / x.denominator
    zs = farey(L) + [F(1)]
    total = acb(0)
    for z0, z1 in zip(zs[:-1], zs[1:]):          # G(Lx) = Lx - H(z0) on [z0, z1)
        h = staircase(rho, z0)
        a, b = q(z0), q(z1)
        total += L * (F2(b) - F2(a)) - q(h) * (F1(b) - F1(a))
    one, top = arb(1), 1 + arb(1) / L             # 0 <= u < 1: G = u, x = 1 + u/L
    total += L * (F2(top) - F2(one)) - L * (F1(top) - F1(one))
    return total * acb(L) ** (-s)


def mellin_rhs(rho, s):
    L = len(rho)
    s = acb(s)
    P = sum(acb(arb(r.numerator) / r.denominator) * (acb(arb(m) / L) ** s)
            for m, r in enumerate(rho, 1))
    return 1 / (s - 1) - s.zeta() * P / s


ctx.prec = 128
samples = {}                                      # rho_2, ..., rho_L free; rho_1 normalizes
for tail in ([F(-1, 3), F(1, 2), F(1, 4), F(0)], [F(1, 2), F(-2, 3), F(1, 5), F(3, 10), F(0), F(1, 7)]):
    L = len(tail) + 1
    samples[L] = [L - sum(m * r for m, r in enumerate(tail, 2))] + tail
g_mid = (lo + hi) / 2
g_ball = arb(g_mid.numerator) / g_mid.denominator + arb(0, 10.0 ** -26)
rho0_fine = acb(arb(1) / 2, g_ball)
for L, rho in samples.items():
    assert sum(m * r for m, r in enumerate(rho, 1)) == L
    for s in (acb('0.3', '5'), acb('0.8', '-11.5')):
        d = folded_integral(rho, s) - mellin_rhs(rho, s)
        assert d.real.contains(0) and d.imag.contains(0) and abs(d).upper() < 1e-25
    d = folded_integral(rho, rho0_fine) - 1 / (rho0_fine - 1)
    print('Part 2  L=%d: folded integral = 1/(s-1) - zeta(s)P(s)/s at two points of the strip;'
          '  at the zero |moment - 1/(rho0-1)| <= %.1e' % (L, float(abs(d).upper())))
    assert abs(d).upper() < 1e-20


# ---------------------------------------------------------------- Part 3: the constants
ctx.prec = 96
start = time.time()
g0 = arb('14.13475 +/- 0.00005')                  # contains [14.1347, 14.1348]
rho0 = acb(arb(1) / 2, g0)
mod_up = arb((rho0 - 1).abs_upper())
s = rho0 + 1                                      # 3/2 + i g0
abs_s = arb(s.abs_upper())
zeta32 = acb(arb(3) / 2).zeta().real
x0, h, X = arb('0.1'), arb('0.0001'), arb('1.5')
kappa = (1 / (x0.sqrt() + zeta32 * x0 * x0)).lower()   # bound on (0, 1/10]
worst = None
n = int(((X - x0) / h).upper().ceil().unique_fmpz()) + 1
for i in range(n):
    a = x0 + i * h
    b = a + h
    num = arb(s.zeta(acb(a)).abs_upper()) + h * abs_s * acb(arb(5) / 2).zeta(acb(a)).real
    lb = (acb(2).zeta(acb(b)).real / num).lower()
    if lb < kappa:
        kappa, worst = lb, float(a.mid())
log2e = 1 / arb(2).log()
per_table = log2e * arb(kappa) / mod_up
print('Part 3  |rho0 - 1| <= %s' % mod_up.str(10))
print('        kappa >= %s (smallest near x = %.4f), %d grid cells, %.1f s'
      % (arb(kappa).str(8), worst, n, time.time() - start))
print('        distance * sqrt(L) >= %s,  W * sqrt(L) >= %s'
      % (per_table.lower().str(10), (2 * per_table).lower().str(10)))
assert per_table > arb(5) / 41
print('        5/41 = %.7f: every table of length L >= 2 is at distance >= 5/(41 sqrt(L)),'
      ' every pair has W >= 10/(41 sqrt(L))' % (5 / 41))
print('all checks passed')
