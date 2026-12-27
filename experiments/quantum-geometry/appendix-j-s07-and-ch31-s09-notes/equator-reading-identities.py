"""Exact identities behind the equatorial readings of Section 31.9.1.

  Part 1  phase-normalized readings: the cotangent of the phase, the shifted height gamma',
          and the exact phase decrease arctan(gamma delta^2 / ((gamma^2+1/4)^2 + (gamma^2-1/4) delta^2))
  Part 2  one zero at a time: -(z-1)^2/z = 1/(rho(1-rho)) for z = 1 - 1/rho
  Part 3  chords on the band [T, 2T]: the chord formula, 4 D(T) D(2T) - 9 T^2 = (4T^2 - 1/2)^2,
          the bound 2/3, the antipodal identity, and the leading error coefficient 4T^2 + 1/4
  Part 4  octant addresses: sum_k C(L,k) 3^(L-k) 2^(-kt) = (3 + 2^(-t))^L and an abscissa above 1/2

Rational inputs use exact arithmetic (Fraction, and Gaussian rationals as pairs of Fractions).
Arctangents and square roots are evaluated in floating point with stated tolerances.
Standard library only.

Run from the repository root:
    python3 experiments/quantum-geometry/appendix-j-s07-and-ch31-s09-notes/equator-reading-identities.py
"""

import math
import sys
from fractions import Fraction as Q
from math import comb

CHECKS = 0
FAILURES = 0


def check(label, ok):
    global CHECKS, FAILURES
    CHECKS += 1
    print(("ok   " if ok else "FAIL ") + label)
    FAILURES += not ok


class C:
    """Gaussian rational x + iy."""

    def __init__(self, x, y=0):
        self.x, self.y = Q(x), Q(y)

    def __add__(self, o):
        o = o if isinstance(o, C) else C(o)
        return C(self.x + o.x, self.y + o.y)

    def __sub__(self, o):
        o = o if isinstance(o, C) else C(o)
        return C(self.x - o.x, self.y - o.y)

    def __rsub__(self, o):
        return C(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, C) else C(o)
        return C(self.x * o.x - self.y * o.y, self.x * o.y + self.y * o.x)

    def __truediv__(self, o):
        o = o if isinstance(o, C) else C(o)
        n = o.x * o.x + o.y * o.y
        return self * C(o.x / n, -o.y / n)

    def __rtruediv__(self, o):
        return C(o) / self

    def __eq__(self, o):
        o = o if isinstance(o, C) else C(o)
        return self.x == o.x and self.y == o.y

    def abs2(self):
        return self.x * self.x + self.y * self.y


def z_of(s):
    return (s - 1) / s


# Part 1 ------------------------------------------------------------------------------------
cases = [(Q(g), Q(d)) for g in (Q(3, 2), 2, 5, 17) for d in (Q(1, 10), Q(1, 4), Q(1, 2), Q(-1, 3))]
ok_phase = ok_cot = ok_shift = ok_exact = True
for g, d in cases:
    s = C(Q(1, 2) + d, g)
    z = z_of(s)
    # z = (s-1)/s has the phase of (s-1) * conj(s) = gamma^2 - 1/4 + delta^2 + i gamma
    w = (s - 1) * C(s.x, -s.y)
    ok_phase &= w == C(g * g - Q(1, 4) + d * d, g) and z == w / s.abs2()
    ok_cot &= w.x / w.y == g - 1 / (4 * g) + d * d / g
    rhs = float(g - 1 / (4 * g) + d * d / g)
    gp = (rhs + math.sqrt(rhs * rhs + 1)) / 2          # positive root of x - 1/(4x) = rhs
    q = complex(-0.5, gp) / complex(0.5, gp)
    zf = complex(float(z.x), float(z.y))
    ok_shift &= (abs(q - zf / abs(zf)) < 1e-12
                 and abs((gp - float(g)) - float(d * d) / (float(g) + 1 / (4 * gp))) < 1e-12)
    th0 = math.atan(float(g / (g * g - Q(1, 4))))
    thd = math.atan(float(g / (g * g - Q(1, 4) + d * d)))
    exact = math.atan(float(g * d * d / ((g * g + Q(1, 4)) ** 2 + (g * g - Q(1, 4)) * d * d)))
    ok_exact &= abs((th0 - thd) - exact) < 1e-14
check("phase of z is that of gamma^2 - 1/4 + delta^2 + i gamma at 16 rational points", ok_phase)
check("cotangent of the phase is gamma - 1/(4 gamma) + delta^2/gamma", ok_cot)
check("z/|z| = q(gamma') and gamma' - gamma = delta^2/(gamma + 1/(4 gamma'))", ok_shift)
check("theta_0 - theta_delta = arctan(gamma delta^2/((gamma^2+1/4)^2 + (gamma^2-1/4) delta^2))", ok_exact)
ok = True
for g in (10.0, 100.0, 1000.0):
    for d in (0.1, 0.5):
        diff = math.atan(g / (g * g - 0.25)) - math.atan(g / (g * g - 0.25 + d * d))
        ok &= abs(diff * g ** 3 / (d * d) - 1) < 2 / g ** 2
check("phase decrease = (delta^2/gamma^3)(1 + O(gamma^-2)) at gamma = 10, 100, 1000", ok)

# Part 2 ------------------------------------------------------------------------------------
ok = True
for x in (Q(1, 2), Q(1, 3), Q(-2, 7)):
    for y in (1, Q(5, 2), 14):
        rho = C(x, y)
        z = z_of(rho)
        ok &= C(0) - (z - 1) * (z - 1) / z == 1 / (rho * (1 - rho)) and 2 - z - 1 / z == 1 / (rho * (1 - rho))
check("-(z-1)^2/z = 2 - z - 1/z = 1/(rho(1-rho)) at nine Gaussian rationals", ok)

# Part 3 ------------------------------------------------------------------------------------


def Dn(t):
    return t * t + Q(1, 4)


def q(t):
    return z_of(C(Q(1, 2), t))


ok_chord = ok_id = ok_bound = ok_anti = True
for T in (Q(1, 10), Q(1, 3), Q(1, 2), Q(1), Q(7, 3), Q(40)):
    for t, tp in ((T, 2 * T), (T, Q(3, 2) * T), (Q(5, 4) * T, Q(7, 4) * T)):
        ok_chord &= (q(t) - q(tp)).abs2() == (t - tp) ** 2 / (Dn(t) * Dn(tp))
        ok_anti &= (q(t) + q(tp)).abs2() == 4 - (q(t) - q(tp)).abs2()
    ok_id &= 4 * Dn(T) * Dn(2 * T) - 9 * T * T == (4 * T * T - Q(1, 2)) ** 2
    ok_bound &= (q(T) - q(2 * T)).abs2() <= Q(4, 9)
check("|q(t) - q(t')|^2 = (t - t')^2/(D(t) D(t')) on the band (h = 1)", ok_chord)
check("|q(t) + q(t')|^2 = 4 - |q(t) - q(t')|^2", ok_anti)
check("4 D(T) D(2T) - 9 T^2 = (4T^2 - 1/2)^2 at six values of T", ok_id)
check("band chord at most 2/3 at the six values, strictly at T = 1/3",
      ok_bound and (q(Q(1, 3)) - q(Q(2, 3))).abs2() < Q(4, 9))
T = 3.0
Dt = lambda t: t * t + 0.25
G = lambda d: d / math.sqrt(Dt(2 * T) * Dt(2 * T - d))
eta = 1e-7
lo, hi = 0.0, T
for _ in range(200):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if G(mid) < 2 * eta else (lo, mid)
check("T = 3: (1/2) G_T^{-1}(2 eta) / eta -> 4T^2 + 1/4 = 36.25",
      abs(lo / 2 / eta - (4 * T * T + 0.25)) < 1e-3)

# Part 4 ------------------------------------------------------------------------------------
ok = True
for t in range(0, 6):
    for L in range(0, 9):
        ok &= sum(comb(L, k) * 3 ** (L - k) * Q(1, 2 ** (k * t)) for k in range(L + 1)) == (3 + Q(1, 2 ** t)) ** L
check("sum_k C(L,k) 3^(L-k) 2^(-kt) = (3 + 2^(-t))^L for t <= 5, L <= 8", ok)
check("depth three: index multiplicities 27, 27, 9, 1 sum to 64",
      [comb(3, k) * 3 ** (3 - k) for k in range(4)] == [27, 27, 9, 1])
check("abscissa log_4(3 + 2^(-t)) lies in (log_4 3, 1], above 1/2, for t = 0..20",
      all(0.5 < math.log(3 + 2.0 ** -t, 4) <= 1 for t in range(21)))

print(f"{'FAIL' if FAILURES else 'PASS'} {CHECKS} checks" + (f", {FAILURES} failures" if FAILURES else ""))
sys.exit(1 if FAILURES else 0)
