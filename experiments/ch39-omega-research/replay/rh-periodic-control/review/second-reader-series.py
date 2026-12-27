#!/usr/bin/env python3
"""Second reader: every expansion coefficient on lines 49-55 and 150-174, by power series over the rationals.

Two routes where possible: through d = 1 - e as on the page, and directly from the transition equation in z = 1 - c.
Range-of-use table by certified balls.   Requires: Python 3, sympy and python-flint.
Last line: RESULT: as stated / RESULT: FAILED.   Exit status 0 / 1.
"""
import sys
from fractions import Fraction as Q

import sympy as sp
from flint import arb, ctx, fmpq, fmpq_series, fmpz_poly


def stopped(kind, value, trace):
    """an exception also ends with the failure line; the interpreter then exits with status 1"""
    sys.__excepthook__(kind, value, trace)
    print('RESULT: FAILED')


sys.excepthook = stopped

FAILED = []
ORDER = 9
ctx.cap = ORDER


def check(text, value, note=""):
    ok = bool(value)
    if not ok:
        FAILED.append(text)
    print(("  ok    " if ok else "  FAIL  ") + text + (("   [" + note + "]") if note else ""), flush=True)


def must_fail(text, value):
    check("control, wrong statement is rejected: " + text, not value)


X = fmpq_series([0, 1])


def co(series, n=5):
    return [Q(int(series[i].p), int(series[i].q)) for i in range(n)]


def show(values):
    return ", ".join(str(v) for v in values)


print("1. Small gain, e -> 0 (lines 49-55)")
c = X
e = c * (c * c - 3 * c + 4) / (3 - c)
M = 4 * c * (2 - c) ** 2 / (3 * (3 - c) * (1 - c))
c_of_e = e.reversion()
M_e = M(c_of_e)
check("exact frontier: M = (4/3)e + (3/4)e^2 + (21/32)e^3 + ...", co(M_e, 4) == [0, Q(4, 3), Q(3, 4), Q(21, 32)], show(co(M_e, 6)))
a = (3 * X * X + fmpq(4, 3) * X).reversion()
low = a * (2 * a + fmpq(4, 3)) ** 2
check("lower bound a(2a+4/3)^2: (4/3)e + (3/4)e^2 - (27/32)e^3 + ...", co(low, 4) == [0, Q(4, 3), Q(3, 4), Q(-27, 32)], show(co(low, 5)))
h = X                                                         # flat-topped return: rate (4/3 - h + h^3/3)/(8/3 + 1/h + h)
rate = h * (fmpq(4, 3) - h + h ** 3 / 3) / (1 + fmpq(8, 3) * h + h * h)
h_of_e = rate.reversion()
up = fmpq(16, 9) * h_of_e / (1 + fmpq(8, 3) * h_of_e + h_of_e ** 2)
check("flat-topped return: h = (3/4)e + (123/64)e^2 + ..., mass rate (4/3)e + (3/4)e^2 + (75/32)e^3 + ...",
      co(h_of_e, 3) == [0, Q(3, 4), Q(123, 64)] and co(up, 4) == [0, Q(4, 3), Q(3, 4), Q(75, 32)], show(co(up, 5)))
must_fail("exact third coefficient 5/8", co(M_e, 4)[3] == Q(5, 8))

print("2. Large r = A^2 rho T: 4 r M^2 = e, A T kappa_c = 2/e")
inv = 4 * (M_e / X) * M_e                                       # 1/r as a series in e
e_of = inv.reversion()                                           # e as a series in w = 1/r
kap = 2 / (e_of / X)                                             # times 1/w
check("A T kappa_c = (128/9) r + 9/4 + (81/8192)/r + ...", co(kap, 3) == [Q(128, 9), Q(9, 4), Q(81, 8192)], show(co(kap, 5)))
g = sp.symbols("g")                                              # the constant 9/4 does not use the e^3 coefficient
E, w = sp.symbols("E w", positive=True)
ms = sp.Rational(4, 3) * E + sp.Rational(3, 4) * E ** 2 + g * E ** 3
w_of = sp.expand(sp.cancel(4 * ms ** 2 / E))
e1, e2 = sp.symbols("e1 e2")
trial = sp.expand(w_of.subs(E, e1 * w + e2 * w ** 2))
s1 = sp.solve(trial.coeff(w, 1) - 1, e1)[0]
s2 = sp.solve(trial.coeff(w, 2).subs(e1, s1), e2)[0]
check("first two terms 2/e = 2/(e1 w) - 2 e2/e1^2 do not contain the e^3 coefficient", sp.simplify(2 / s1 - sp.Rational(128, 9)) == 0 and sp.simplify(-2 * s2 / s1 ** 2 - sp.Rational(9, 4)) == 0 and not s2.has(g))

print("3. Near unit gain, z = 1 - c, d = 1 - e")
z = sp.symbols("z", positive=True)
cz = 1 - z
ez = cz * (cz ** 2 - 3 * cz + 4) / (3 - cz)
Mz = 4 * cz * (2 - cz) ** 2 / (3 * (3 - cz) * (1 - cz))
dz = sp.cancel(sp.together(1 - ez))
check("d = z(2+z^2)/(2+z)", sp.cancel(dz - z * (2 + z ** 2) / (2 + z)) == 0)
ratio = sp.cancel(sp.together((2 / (3 * dz) - Mz) / dz))
check("[2/(3d) - M]/d = 4(3/2+z+z^2+z^3)/[3(2+z^2)^2]", sp.cancel(ratio - 4 * (sp.Rational(3, 2) + z + z ** 2 + z ** 3) / (3 * (2 + z ** 2) ** 2)) == 0)
n1, d1 = sp.fraction(sp.together(ratio - sp.Rational(1, 2)))
n2, d2 = sp.fraction(sp.together(sp.Rational(2, 3) - ratio))
check("ratio - 1/2 = z(8-4z+8z^2-3z^3)/[6(2+z^2)^2]", sp.cancel(n1 / d1 - z * (8 - 4 * z + 8 * z ** 2 - 3 * z ** 3) / (6 * (2 + z ** 2) ** 2)) == 0)
check("2/3 - ratio = 2(1-z)^2(1+z^2)/[3(2+z^2)^2]", sp.cancel(n2 / d2 - 2 * (1 - z) ** 2 * (1 + z ** 2) / (3 * (2 + z ** 2) ** 2)) == 0)
ctx.prec = 120
inside = [r for r, _ in fmpz_poly([8, -4, 8, -3]).complex_roots() if r.imag.contains(0) and r.real > 0 and r.real < 1]
check("8-4z+8z^2-3z^3 has no root in (0,1) and is positive at 0 and 1 (values 8 and 9)", inside == [])
check("best constants: the ratio tends to 1/2 as z -> 0 (e -> 1) and to 2/3 as z -> 1 (e -> 0)", ratio.subs(z, 0) == sp.Rational(1, 2) and ratio.subs(z, 1) == sp.Rational(2, 3))
# monotone? if the ratio were monotone the two constants would be attained only in the limits; both signs above already say so
zz = X
d_ser = zz * (2 + zz * zz) / (2 + zz)
z_of_d = d_ser.reversion()
rat = 4 * (fmpq(3, 2) + zz + zz * zz + zz ** 3) / (3 * (2 + zz * zz) ** 2)
rat_d = rat(z_of_d)
check("z = d + d^2/2 + O(d^3)", co(z_of_d, 3) == [0, 1, Q(1, 2)], show(co(z_of_d, 5)))
check("ratio = 1/2 + d/3 + 0 d^2 + ..., so M = 2/(3d) - d/2 - d^2/3 + 0 d^3 + ...", co(rat_d, 3) == [Q(1, 2), Q(1, 3), 0], show(co(rat_d, 5)))
must_fail("coefficient of d^2 in M equal to -1/4", co(rat_d, 3)[1] == Q(1, 4))

print("4. Small r: route through d (as on the page)")
dM = fmpq(2, 3) - X * X * rat_d                                  # d M(d)
root = (1 - X).sqrt()
xser = fmpq(2, 3) * root * X / dM                               # x = (4/3) sqrt r = (2/3) sqrt(e)/M
check("x = d - d^2/2 + (5/8)d^3 + O(d^4)", co(xser, 4) == [0, 1, Q(-1, 2), Q(5, 8)], show(co(xser, 6)))
d_of_x = xser.reversion()
check("d = x + x^2/2 - x^3/8 + O(x^4)", co(d_of_x, 4) == [0, 1, Q(1, 2), Q(-1, 8)], show(co(d_of_x, 6)))
k1 = (2 / (1 - X))(d_of_x)(fmpq(4, 3) * X)
page = [2, Q(8, 3), Q(16, 3), Q(80, 9)]
check("A T kappa_c = 2 + (8/3) r^(1/2) + (16/3) r + (80/9) r^(3/2) + ...", co(k1, 4) == page, show(co(k1, 7)))
print("   Second route: square root of the transition equation in z, no use of M")
# 64 r c(2-c)^4 = 9(3-c)(1-c)^2(c^2-3c+4), c = 1-z: 8 sqrt(r) (1+z)^2 sqrt(1-z) = 3 z sqrt((2+z)(2+z+z^2))
q = zz
inner = ((2 + q) * (2 + q + q * q)) / 4                          # constant term 1, so its square root is a rational series
s_ser = 3 * q * 2 * inner.sqrt() / (8 * (1 + q) ** 2 * (1 - q).sqrt())
k2 = (2 * (2 + q) / ((1 - q) * (2 + q + q * q)))(s_ser.reversion())
check("the same coefficients", co(k2, 6) == co(k1, 6), show(co(k2, 7)))
must_fail("last coefficient 9 in place of 80/9", co(k2, 4)[3] == 9)

print("5. Range of use")
ctx.prec = 200


def kappa(r):
    """A T kappa_c for a rational r: the root of 64 r c(2-c)^4 - 9(3-c)(1-c)^2(c^2-3c+4) in (0,1), by bisection in fractions"""
    f = lambda c_: 64 * r * c_ * (2 - c_) ** 4 - 9 * (3 - c_) * (1 - c_) ** 2 * (c_ * c_ - 3 * c_ + 4)
    lo, hi = Q(0), Q(1)
    for _ in range(90):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    k_ = lambda c_: 2 * (3 - c_) / (c_ * (c_ * c_ - 3 * c_ + 4))
    return k_(hi), k_(lo)


def sums(r):
    s = arb(fmpq(r.numerator, r.denominator)).sqrt()
    rr = arb(fmpq(r.numerator, r.denominator))
    return 2 + fmpq(8, 3) * s + fmpq(16, 3) * rr + fmpq(80, 9) * rr * s, fmpq(128, 9) * rr + fmpq(9, 4)


check("both truncated sums equal 113/36 at r = 1/16", all(v.overlaps(arb(fmpq(113, 36))) and v.rad() < 1e-40 for v in sums(Q(1, 16))))
print("        r        exact        four-term small-r sum (error)     128r/9 + 9/4 (error)")
table = {}
for r in (Q(1, 10 ** 4), Q(1, 100), Q(1, 32), Q(1, 16), Q(1, 12), Q(1, 8), Q(1, 4), Q(1), Q(4), Q(100)):
    lo, hi = kappa(r)
    ex = arb(fmpq(lo.numerator, lo.denominator)).union(arb(fmpq(hi.numerator, hi.denominator)))
    s1_, s2_ = sums(r)
    table[r] = (s1_ - ex, s2_ - ex)
    print("        %-8s %-12s %-12s (%s)   %-12s (%s)" % (r, ex.str(8, radius=False), s1_.str(8, radius=False), (s1_ - ex).str(2, radius=False), s2_.str(8, radius=False), (s2_ - ex).str(2, radius=False)))
better = lambda r: "small" if abs(table[r][0]) < abs(table[r][1]) else ("large" if abs(table[r][1]) < abs(table[r][0]) else "equal")
check("the small-r sum is the better one at 1/10^4 and 1/100, the large-r sum at 1/12, 1/8, 1/4, 1, 4, 100",
      [better(r) for r in (Q(1, 10 ** 4), Q(1, 100), Q(1, 12), Q(1, 8), Q(1, 4), Q(1), Q(4), Q(100))] == ["small"] * 2 + ["large"] * 6)
check("but at r = 1/32 the large-r sum is better by a factor above 200: its error changes sign near there",
      better(Q(1, 32)) == "large" and abs(table[Q(1, 32)][0]) > 200 * abs(table[Q(1, 32)][1]))
must_fail("'the small-r sum is the better one for every r up to about 1/16' (a sentence in an earlier draft of the derivation)", better(Q(1, 32)) == "small")
# where the two sums cross: small - large = (s - 1/4)(80 s^2/9 - 20 s/3 + 1), s = sqrt r
s_ = sp.symbols("s")
diff = sp.expand(2 + sp.Rational(8, 3) * s_ + sp.Rational(16, 3) * s_ ** 2 + sp.Rational(80, 9) * s_ ** 3 - sp.Rational(128, 9) * s_ ** 2 - sp.Rational(9, 4))
check("small-r sum minus large-r sum = (s-1/4)(80s^2/9 - 20s/3 + 1) with s = sqrt(r)", sp.expand(diff - (s_ - sp.Rational(1, 4)) * (sp.Rational(80, 9) * s_ ** 2 - sp.Rational(20, 3) * s_ + 1)) == 0,
      "zeros r = " + ", ".join("%.5f" % float(v ** 2) for v in sorted(sp.solve(diff, s_), key=float)))


def signed(r):
    lo, hi = kappa(r)
    ex = float((lo + hi) / 2)
    s = float(r) ** 0.5
    return 2 + 8 * s / 3 + 16 * float(r) / 3 + 80 * s ** 3 / 9 - ex, 128 * float(r) / 9 + 2.25 - ex


marks, last = [], None
for n in range(0, 1201):
    r = Q(int(10 ** (-3 + n * 3.5 / 1200) * 10 ** 9), 10 ** 9)
    a_, b_ = signed(r)
    who = "small" if abs(a_) < abs(b_) else "large"
    if who != last:
        marks.append("%s from r = %.4f" % (who, float(r)))
        last = who
print("        which sum is nearer (floating point scan from 10^-3 to 3.16): " + "; ".join(marks))
print("RESULT: " + ("FAILED" if FAILED else "as stated"))
sys.exit(1 if FAILED else 0)
