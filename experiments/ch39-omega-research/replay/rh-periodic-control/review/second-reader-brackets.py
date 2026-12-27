#!/usr/bin/env python3
"""Second reader: the two brackets 16.05 < kappa_c < 16.49 and 16.41229 < kappa_c < 16.4809 (A = T = rho = 1).

All decisions are comparisons of fractions; square roots enter only through rational enclosures from isqrt.
Section 4 (how much room the method has) is a floating-point optimisation and is labelled as such.
Requires: Python 3 and sympy; numpy and scipy for section 4.
Last line: RESULT: as stated / RESULT: FAILED.   Exit status 0 / 1.
"""
import sys
from fractions import Fraction as Q
from math import isqrt, sqrt

import sympy as sp


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped


FAILED = []
TEN = 10 ** 60


def check(text, value, note=""):
    ok = bool(value)
    if not ok:
        FAILED.append(text)
    print(("  ok    " if ok else "  FAIL  ") + text + (("   [" + note + "]") if note else ""), flush=True)


def must_fail(text, value):
    check("control, wrong statement is rejected: " + text, not value)


def root_bounds(x):
    """rational lower and upper bounds of sqrt(x), distance below 10^-59"""
    n = isqrt(x.numerator * TEN * TEN // x.denominator)
    lo, hi = Q(n, TEN), Q(n + 1, TEN)
    assert lo * lo <= x < hi * hi
    return lo, hi


def e_of(kappa):
    return 2 / Q(kappa)


# ------------------------------------------------------------------ 1. lower end of the first bracket
print("1. 16.05: the bound M(e) >= a(2a+4/3)^2 with 3a^2 + (4/3)a = e")
j, d, e, a = sp.symbols("j d e a", positive=True)
# (I1), (I3) with B = 1 and no lower cut: mu >= (j+d)^2/j, e <= (2/3)j + 2d - j^2.
# Eliminating d (mu increases in d): j + d >= (e + (4/3)j + j^2)/2, so mu >= g(j) = (e + (4/3)j + j^2)^2/(4j).
g = (e + sp.Rational(4, 3) * j + j ** 2) ** 2 / (4 * j)
gap = sp.factor(sp.cancel((g - a * (2 * a + sp.Rational(4, 3)) ** 2).subs(e, 3 * a ** 2 + sp.Rational(4, 3) * a)))
square = (j - a) ** 2 * (j ** 2 + (2 * a + sp.Rational(8, 3)) * j + (3 * a + sp.Rational(4, 3)) ** 2) / (4 * j)
check("g(j) - a(2a+4/3)^2 = (j-a)^2 [j^2 + (2a+8/3) j + (3a+4/3)^2]/(4j) >= 0", sp.cancel(gap - square) == 0)

# the strip bound M >= 4e/3 (line 20): the averaged identity used in the first author's derivation, and the identity per
# plateau (the one of the near-rest page); they are different statements, and the first version of his program `bracket`
# checked only the second
R34, R23 = sp.Rational(3, 4), sp.Rational(2, 3)


def averaged(k):
    return sp.expand(R34 * (j + 2 * d + d ** 2 / j) - R23 * j - 2 * d - (j - k * d) ** 2 / (12 * j)) == 0


check("(3/4)(j+2d+d^2/j) - (2/3)j - 2d = (j-3d)^2/(12j), hence (3/4) mu - e >= 0", averaged(3))
check("per plateau: (3/4)(A+2d+d^2) - (2/3)A - 2d = (A-1)/12 + (3/4)(d-1/3)^2",
      sp.expand(R34 * (a + 2 * d + d ** 2) - R23 * a - 2 * d - (a - 1) / 12 - R34 * (d - sp.Rational(1, 3)) ** 2) == 0)
must_fail("the averaged identity with (j-2d)^2", averaged(2))


def first_lower(kappa):
    """True when a(2a+4/3)^2 > sqrt(e)/2 is certain, False when the opposite is certain"""
    ee = e_of(kappa)
    rl, rh = root_bounds(Q(16, 9) + 12 * ee)            # a = (-4/3 + sqrt(16/9 + 12 e))/6
    al, ah = (rl - Q(4, 3)) / 6, (rh - Q(4, 3)) / 6
    sl, sh = root_bounds(ee)
    if al * (2 * al + Q(4, 3)) ** 2 > sh / 2:
        return True
    if ah * (2 * ah + Q(4, 3)) ** 2 < sl / 2:
        return False
    raise ArithmeticError("undecided")


check("at kappa = 16.05 the bound exceeds sqrt(e)/2, so kappa_c > 16.05", first_lower("16.05"))
must_fail("the same bound at kappa = 16.06", first_lower("16.06"))
lo, hi = Q("16.05"), Q("16.06")
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if first_lower(mid) else (lo, mid)
print("        this method reaches kappa = %.10f" % float(lo))
# monotone in e, so one end point is enough: a increases with e, and M/sqrt(e) itself is strictly increasing

# ------------------------------------------------------------------ 2. upper ends
print("2. 16.49 and 16.4809: shared-height cycles")


def cycle(b, c):
    return (b + 1) ** 2, 2 * b + Q(2, 3) - c - c ** 3 / 3, 2 * (b + 1) + 1 / c - c


def beats(b, c, kappa):
    m, G, L = cycle(b, c)
    ee = e_of(kappa)
    return G / L > ee, 4 * ee * m * m < G * G


for b, c, kappa, below in ((Q(541, 1000), Q(47, 500), "16.49", "16.48"), (Q(53583, 10 ** 5), Q(9465, 10 ** 5), "16.4809", "16.4808")):
    m, G, L = cycle(b, c)
    ok1, ok2 = beats(b, c, kappa)
    check("b = %s, c = %s at kappa = %s: G/L > e and 4 e m^2 < G^2" % (b, c, kappa), ok1 and ok2)
    # thresholds: G/L > 2/kappa and 8 m^2/kappa < G^2
    print("        the two inequalities hold for kappa above %.8f and %.8f" % (float(2 * L / G), float(8 * m * m / (G * G))))
    must_fail("the same cycle at kappa = %s" % below, all(beats(b, c, below)))


def cell(b, c, kappa, n):
    """a genuine centred cell: y-trapezoid of height 1/2 and area 1/2, both up to c, n cycles, both down, the same x-trapezoid, idle"""
    m, G, L = cycle(b, c)
    ee = e_of(kappa)
    area = Q(1, 2) * Q(1, 2) + Q(1, 2) * Q(1, 2)        # two ramps h*h plus flat part h*(1/2), h = 1/2
    assert area == Q(1, 2)
    gain = n * G                                          # the two trapezoids cancel in the gain
    mass = n * m + c * c + area
    busy = n * L + 2 * c + 2 * (1 + Q(1, 2))
    length = gain / ee                                    # idle time makes the gain rate exactly e
    return length >= busy, (mass / length) ** 2 * 4 < ee


def least_n(b, c, kappa):
    lo, hi = 0, 1
    while not all(cell(b, c, kappa, hi)):
        lo, hi = hi, 2 * hi
        assert hi < 2 ** 60
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if all(cell(b, c, kappa, mid)) else (mid, hi)
    return hi


n1, n2 = least_n(Q(541, 1000), Q(47, 500), "16.49"), least_n(Q(53583, 10 ** 5), Q(9465, 10 ** 5), "16.4809")
check("genuine cells with x = y = 0 and P = 0 at both ends beat the near-rest cap: n >= %d cycles for 16.49, n >= %d for 16.4809" % (n1, n2),
      all(cell(Q(541, 1000), Q(47, 500), "16.49", n1)) and all(cell(Q(53583, 10 ** 5), Q(9465, 10 ** 5), "16.4809", n2)))
must_fail("one cycle fewer in either cell", all(cell(Q(541, 1000), Q(47, 500), "16.49", n1 - 1)) or all(cell(Q(53583, 10 ** 5), Q(9465, 10 ** 5), "16.4809", n2 - 1)))

# ------------------------------------------------------------------ 3. lower end 16.41229
print("3. 16.41229: the three inequalities (I1), (I2), (I3) combined")
Bs, cs, zs, us, ls, hs, js, ds, ks, mus = sp.symbols("B c z u lambda eta j d k mu")
I1 = mus - (js + 2 * Bs * ds + Bs ** 2 * (2 * zs * ds - zs ** 2 * js) + cs - ks)      # >= 0 after d^2/j >= 2zd - z^2 j
I2 = cs * (1 - 2 * js / Bs - 2 * ds) - ks                                                # >= 0
I3 = 2 * Bs / 3 * js + 2 * ds + cs * ks + us ** 2 - 2 * us * (js - ks)                    # e <= this
total = sp.expand(I3 + ls * I1 + hs * I2)
Cj, Cd, Ck = (sp.expand(total.coeff(v)) for v in (js, ds, ks))
const = sp.expand(total.subs({js: 0, ds: 0, ks: 0}))
check("the three coefficients are those of the page",
      sp.expand(Cj - (2 * Bs / 3 - ls - 2 * hs * cs / Bs - 2 * us + ls * Bs ** 2 * zs ** 2)) == 0
      and sp.expand(Cd - (2 - 2 * ls * Bs - 2 * hs * cs - 2 * ls * Bs ** 2 * zs)) == 0
      and sp.expand(Ck - (cs + ls - hs + 2 * us)) == 0)
check("the constant term is lambda(mu - c) + eta c + u^2", sp.expand(const - (ls * (mus - cs) + hs * cs + us ** 2)) == 0)
check("with eta = c + lambda + 2u it is lambda mu + (c+u)^2", sp.expand(const.subs(hs, cs + ls + 2 * us) - ls * mus - (cs + us) ** 2) == 0)


def parameters(B, c, z, u):
    lam = (1 - c * (c + 2 * u)) / (B + c + B * B * z)
    eta = c + lam + 2 * u
    cj = 2 * B / 3 - lam - 2 * eta * c / B - 2 * u + lam * B * B * z * z
    cd = 2 - 2 * lam * B - 2 * eta * c - 2 * lam * B * B * z
    ck = c + lam - eta + 2 * u
    return lam, eta, cj, cd, ck


page = (Q(104463, 10 ** 5), Q(48548, 10 ** 6), Q(39996, 10 ** 5), Q(4367811, 10 ** 8))
lam, eta, cj, cd, ck = parameters(*page)
check("lambda > 0, eta > 0, C_d = C_k = 0 exactly, C_j < 0", lam > 0 and eta > 0 and cd == 0 and ck == 0 and cj < 0,
      "lambda = %.9f, eta = %.9f, C_j = %.4e" % (float(lam), float(eta), float(cj)))


def excluded(kappa, par=page, side=None):
    """lambda mu + (c+u)^2 < e at mu = sqrt(e)/2; the left side increases with mu because lambda > 0"""
    B, c, z, u = par
    l, h, x, y, w = parameters(*par)
    if not (l > 0 and h > 0 and x <= 0 and y <= 0 and w <= 0):
        return False
    ee = e_of(kappa)
    lo, hi = root_bounds(ee)
    if l * hi / 2 + (c + u) ** 2 < ee:
        return True
    if l * lo / 2 + (c + u) ** 2 >= ee:
        return False
    raise ArithmeticError("undecided")


check("at kappa = 16.41229 no pair (e, mu) with mu <= sqrt(e)/2 satisfies the bound: kappa_c > 16.41229", excluded("16.41229"))
ee = e_of("16.41229")
print("        room at mu = sqrt(e)/2: e - bound = %.4e" % float(ee - lam * root_bounds(ee)[1] / 2 - (page[1] + page[3]) ** 2))
lo, hi = Q("16.41229"), Q("16.42")
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if excluded(mid) else (lo, mid)
print("        the same six numbers would still work up to kappa = %.10f" % float(lo))
must_fail("the same six numbers at kappa = 16.4123", excluded("16.4123"))
must_fail("B raised by one unit in the fifth decimal (then C_j > 0)", excluded("16.41229", (page[0] + Q(1, 10 ** 5),) + page[1:]))
must_fail("the inequality at mu = 1.0001 sqrt(e)/2 (the end point mu = sqrt(e)/2 is the worst admissible one and it is tight)",
          lam * root_bounds(ee)[0] / 2 * Q(10001, 10000) + (page[1] + page[3]) ** 2 < ee)
# the combined linear bound against the exact support function: S(lambda) = c1^2 with 3(1-c1)^2 = 2 lambda(2-c1)
f = lambda x: 3 * (1 - x) ** 2 - 2 * lam * (2 - x)
lo, hi = Q(0), Q(1)
for _ in range(120):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    lo, hi = Q(int(lo * 2 ** 130), 2 ** 130), Q(int(hi * 2 ** 130) + 1, 2 ** 130)
check("the exact support value at this lambda is c1^2 = %.7f, below the constant (c+u)^2 = %.7f of the combined bound: the two lower-side results agree" % (float(hi * hi), float((page[1] + page[3]) ** 2)),
      hi * hi < (page[1] + page[3]) ** 2)

# ------------------------------------------------------------------ 4. how much room the method has
print("4. The best value this method can give (floating point, not a proof)")
import numpy as np
from scipy.optimize import brentq, minimize


def reach(v):
    B, c, z, u = v
    if B <= 0 or c < 0:
        return 0.0, None
    l, h, x, y, w = parameters(float(B), float(c), float(z), float(u))
    if l <= 0 or h <= 0:
        return 0.0, None
    # e = l sqrt(e)/2 + (c+u)^2  =>  sqrt(e) = l/4 + sqrt(l^2/16 + (c+u)^2)
    rt = l / 4 + sqrt(l * l / 16 + (c + u) ** 2)
    return 2 / rt ** 2, x


start = np.array([float(v) for v in page])
res = minimize(lambda v: -reach(v)[0], start, method="SLSQP", constraints=[{"type": "ineq", "fun": lambda v: -reach(v)[1]}],
               options={"ftol": 1e-15, "maxiter": 500})
print("        optimum over B, c, z, u: kappa = %.9f at B = %.6f, c = %.6f, z = %.6f, u = %.8f, C_j = %.1e" % (-res.fun, *res.x, reach(res.x)[1]))
check("the optimum of the method lies between 16.41229 and 16.4123 (floating point): the five printed decimals are the method's own limit, rounded down",
      16.41229 < -res.fun < 16.4123)
print("RESULT: " + ("FAILED" if FAILED else "as stated"))
sys.exit(1 if FAILED else 0)
