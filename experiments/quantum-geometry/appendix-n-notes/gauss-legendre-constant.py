"""Checks for gauss-legendre-constant.md.

The constant C_1 of the panel Gauss-Legendre bound is checked with exact
rational upper bounds for e, e^(3/8) and log(41/16) and a rational lower bound
for pi.  The boundary estimates of F(s) = (s-1) zeta(s) / (s+1) are spot
checked in ball arithmetic.
"""

import sys
from fractions import Fraction as F
from math import factorial

from flint import acb, arb, ctx

checks = 0


def check(name, ok):
    global checks
    if not ok:
        print("FAIL", name)
        sys.exit(1)
    checks += 1


def exp_upper(x, terms=40):
    """Upper bound for e^x, 0 <= x <= 1, by the Taylor sum and a geometric tail."""
    s = sum(x**k / factorial(k) for k in range(terms))
    tail = x**terms / factorial(terms) / (1 - x / (terms + 1))
    return s + tail


def log_upper(r, terms=60):
    """Upper bound for log r, r > 1, from log r = 2 artanh((r-1)/(r+1))."""
    y = (r - 1) / (r + 1)
    s = 2 * sum(y ** (2 * k + 1) / (2 * k + 1) for k in range(terms))
    tail = 2 * y ** (2 * terms + 1) / ((2 * terms + 1) * (1 - y * y))
    return s + tail


a0 = F(55, 256)
# sigma(1 - sigma) is concave, so its minimum on [5/16, 11/16] is at the ends.
check("sigma(1-sigma) at 5/16", F(5, 16) * F(11, 16) == a0)
check("strip half width", F(1, 2) - F(5, 16) == F(3, 16))
# (a0 + u^2)(1 + a0) - a0 (1 + u)^2 = (u - a0)^2 at sample points.
check("lower bound for |s(1-s)|",
      all((a0 + u * u) * (1 + a0) - a0 * (1 + u) ** 2 == (u - a0) ** 2
          for u in (F(0), F(1, 7), a0, F(1), F(13, 3), F(1000))))
# Panel geometry: H <= 1/2, ellipse semi-axes 5H/8 and 3H/8, shift 9H/8 <= 9/16.
check("imaginary semi-axis", F(3, 8) * F(1, 2) == F(3, 16))
check("real shift", (F(5, 8) + F(1, 2)) * F(1, 2) == F(9, 16))
check("(25/16)^(3/2)", (F(5, 4) ** 3) ** 2 == F(25, 16) ** 3)
# Integral of e^(-y/2) (y + c)^2 over y >= 0 equals 16 + 8c + 2c^2, from
# the moments k! 2^(k+1).
moments = [factorial(k) * 2 ** (k + 1) for k in range(3)]
check("moments", moments == [2, 4, 16])

pi_lower = F(333, 106)
e_upper = exp_upper(F(1))
check("e upper", e_upper < F(271829, 100000))
c_upper = log_upper(F(41, 16))
check("log(41/16) upper", F(9409, 10000) < c_upper < F(9410, 10000))
integral = 16 + 8 * c_upper + 2 * c_upper**2
bound = (8 / pi_lower) * exp_upper(F(3, 8)) * (28 * e_upper) ** 2
bound *= (1 + 2 / a0) * (1 + a0) / a0 * F(125, 64) * integral
check("C_1 bound", bound < 61835000)
check("stated constant", bound < F(586, 100) * 10**8)
print(f"C_1 <= {float(bound):.6e}")

# Ball-arithmetic spot checks of the boundary estimates and of the three-line bound.
ctx.prec = 128
one = arb(1)


def Fval(s):
    return (s - 1) * s.zeta() / (s + 1)


us = [0, F(1, 1000), F(1, 4), F(1, 2), 1, 2, 3, 7, 14, 30, 100, 1000, 10**5]
ok1 = ok0 = okm = True
for u in us:
    uu = arb(u.numerator) / u.denominator if isinstance(u, F) else arb(u)
    lg = (2 + uu).log()
    if u == 0:
        right = abs(arb(1) / 2)  # limit (s-1) zeta(s) -> 1 at s = 1
        left = abs(acb(0).zeta())
    else:
        right = abs(Fval(acb(1, uu)))
        left = abs(Fval(acb(0, uu)))
    ok1 &= bool(right < 7 * lg)
    ok0 &= bool(left < 7 * (1 + uu).sqrt() * lg)
    for sigma in (F(5, 16), F(1, 2), F(11, 16)):
        sg = arb(sigma.numerator) / sigma.denominator
        if u == 0:
            continue
        val = abs(Fval(acb(sg, uu)))
        okm &= bool(val < 28 * one.exp() * (1 + uu) ** ((1 - sg) / 2) * lg)
check("right boundary estimate at sample heights", ok1)
check("left boundary estimate at sample heights", ok0)
check("three-line bound at sample points", okm)
print(f"PASS {checks} checks")
