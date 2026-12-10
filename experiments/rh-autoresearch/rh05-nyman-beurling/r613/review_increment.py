"""Exact supporting checks for Green joint increments; not Lean evidence."""

import json
from fractions import Fraction
from pathlib import Path

import sympy as s


checks = 0


def check(condition):
    global checks
    assert condition
    checks += 1


def identity(expression):
    check(s.cancel(expression) == 0)


U, h, v = s.symbols("U h v", positive=True)
V = U + h
kernel = 2 * U * V / h * (U / v**3 - V / (v + h)**3)
kv = s.diff(kernel, v)
mixed = s.diff(kv, U)
Aprime = U * (U + 2 * V)
Bprime = V * (2 * U + V)
identity(mixed + 6 / h * (Aprime / v**4 - Bprime / (v + h)**4))
identity(kv.subs(v, U) + 6 * (U**-2 + 1 / (U * V) + V**-2))
identity(
    mixed.subs(v, U)
    + 6 * (2 / U**3 + 3 / (U**2 * V) + 3 / (U * V**2) + 2 / V**3)
)
identity(s.diff(mixed, v) - 24 / h * (Aprime / v**5 - Bprime / (v + h)**5))

# The unique stationary point lies above U. Its value is positive.
rrt, ap = s.symbols("rrt ap", positive=True)
generic_mixed = -6 / h * (ap / v**4 - ap * rrt**5 / (v + h)**4)
stationary = h / (rrt - 1)
identity(s.diff(generic_mixed, v).subs(v, stationary))
identity(generic_mixed.subs(v, stationary) - 6 * ap * (rrt - 1)**5 / h**5)

# Positive mixture for mixed, with scalar maximum at 5*(a+c).
theta, aa, cc, ss = s.symbols("theta aa cc ss", positive=True)
ccuv = U * V / (U + V)
profile = (ss - 4 * (aa + cc)) / ss**5
identity(s.diff(profile, ss) - 4 * (5 * (aa + cc) - ss) / ss**6)
identity(profile.subs(ss, 5 * (aa + cc)) - 1 / (3125 * (aa + cc)**4))
mixture_density = (
    6 * (U + V) / h
    * (v + theta - 4 * (U + theta + ccuv))
    / (v + theta)**5
)
# Integrate only rational powers, using an explicit antiderivative.
mix_primitive = (
    6 * (U + V) / h / (v + theta)**3
    + 6 * ((U + V) * (U - v) + U * V) / h / (v + theta)**4
)
identity(s.diff(mix_primitive, theta) - mixture_density)
identity(mix_primitive.subs(theta, h) - mix_primitive.subs(theta, 0) - mixed)

ratio = s.symbols("ratio", positive=True)
F = (
    (ratio + 1)**5
    * (ratio**4 + 6 * ratio**3 + 13 * ratio**2 + 6 * ratio + 1)
    / (ratio**3 * (ratio + 2)**3 * (2 * ratio + 1)**3)
)
cbar = ratio / (ratio + 1)
identity(
    F - (ratio + 1) / (ratio - 1)
    * ((1 + cbar)**-3 - (ratio + cbar)**-3)
)
check(F.subs(ratio, 1) == s.Rational(32, 27))
positive_polynomial = (
    7 * ratio**6 + 62 * ratio**5 + 181 * ratio**4
    + 260 * ratio**3 + 163 * ratio**2 + 50 * ratio + 6
)
identity(
    s.diff(F, ratio)
    + (ratio + 1)**4 * positive_polynomial
    / (ratio**4 * (ratio + 2)**4 * (2 * ratio + 1)**4)
)
check(all(coefficient > 0 for coefficient in s.Poly(positive_polynomial, ratio).all_coeffs()))
ratioAB = ratio * (ratio + 2) / (1 + 2 * ratio)
identity(ratioAB - 1 - (ratio**2 - 1) / (1 + 2 * ratio))
quotient = s.cancel((ratio**5 - ratioAB) / (ratio - 1))
check(all(coefficient >= 0 for coefficient in
          s.Poly(s.fraction(quotient)[0], ratio).all_coeffs()))
check(all(coefficient > 0 for coefficient in
          s.Poly(s.fraction(quotient)[1], ratio).all_coeffs()))
identity(s.Rational(1, 192) * (60 + s.Rational(64, 84375))
         - (s.Rational(5, 16) + s.Rational(1, 253125)))

# Termwise Bernoulli bounds, hence -zeta(2)/12 <= Phi <= zeta(2)/6.
uu = s.symbols("uu", real=True)
B2 = uu**2 - uu + s.Rational(1, 6)
B3 = uu**3 - s.Rational(3, 2) * uu**2 + uu / 2
identity(B2 + s.Rational(1, 12) - (uu - s.Rational(1, 2))**2)
identity(s.Rational(1, 6) - B2 - uu * (1 - uu))
for sign in (-1, 1):
    critical = (3 + sign * s.sqrt(3)) / 6
    check(s.simplify(s.diff(B3, uu).subs(uu, critical)) == 0)
    check(s.simplify(B3.subs(uu, critical) + sign * s.sqrt(3) / 36) == 0)

# Combined correction derivative and integrated full-denominator bounds.
acoef = -2 * (1 / U + 1 / V)
kcoef = 4 / U**2 + 6 / (U * V) + 4 / V**2
identity(s.diff(acoef, U) + kv.subs(v, U) + kcoef)
identity(s.diff(s.log(U * V), U) + acoef / 2)
xi_primitive = -4 / U - 4 / V + 6 / h * s.log(U / V)
identity(s.diff(xi_primitive, U) - kcoef)
identity(s.diff(-s.Rational(1, 2) / U**2, U) - U**-3)
MM = s.symbols("MM", positive=True)
# a<0 reverses the Phi endpoints. The lower is a*M and upper -a*M/2.
identity(acoef * MM + 2 * MM * (1 / U + 1 / V))
identity(-acoef * MM / 2 - MM * (1 / U + 1 / V))

# Signed smooth discrepancy: integral remainder and exact chain rule.
zeta, r, t = s.symbols("zeta r t", positive=True)
Dt = zeta**2 * (1 - zeta) * (r - zeta) / (1 - t * zeta)
ft = (1 - zeta) * (1 - zeta / r) / (1 - t * zeta)
identity(Dt - r * zeta**2 * ft)
identity(
    s.diff(Dt, zeta) / Dt
    - (2 / zeta - 1 / (1 - zeta) - 1 / (r - zeta) + t / (1 - t * zeta))
)
identity(
    s.diff(ft, zeta)
    - ((t - 1) * (1 - zeta / r) / (1 - t * zeta)**2
       - (1 - zeta) / (r * (1 - t * zeta)))
)
identity(s.diff(Dt, zeta) - 2 * r * zeta * ft - r * zeta**2 * s.diff(ft, zeta))
identity(s.integrate(t**4, (t, 0, 1)) - s.Rational(1, 5))
dd = s.symbols("dd", positive=True)
identity(s.diff(-h**3 / (5 * dd * V**2), U) - 2 * h**3 / (5 * dd * V**3))

for b in (1, 2, 3, 7, 1000):
    d = 2 * b + 1
    rr = Fraction(b, d)
    for x in (Fraction(4), Fraction(9, 2), Fraction(5), Fraction(10), Fraction(100)):
        uu = x + Fraction(2, d)
        hh = Fraction(1, b * d)
        vv = uu + hh
        zz = hh / vv
        check(0 < zz <= Fraction(1, 15))
        check(zz / rr <= Fraction(1, 5))
        for tt in (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1)):
            subst = {zeta: s.Rational(zz.numerator, zz.denominator),
                     r: s.Rational(rr.numerator, rr.denominator),
                     t: s.Rational(tt.numerator, tt.denominator)}
            ff = ft.subs(subst)
            ffp = s.diff(ft, zeta).subs(subst)
            derivative = s.diff(Dt, zeta).subs(subst)
            check(0 < ff <= 1)
            check(ffp < 0)
            check(0 < derivative <= 2 * rr * zz)
            check(2 - zz / (1 - zz) - zz / (rr - zz) > 0)

for ss0 in (Fraction(1), Fraction(1001, 1000), Fraction(15, 14), Fraction(3, 2), Fraction(2), Fraction(10), Fraction(100)):
    ss1 = s.Rational(ss0.numerator, ss0.denominator)
    check(0 < F.subs(ratio, ss1) <= s.Rational(32, 27))
    check(2 + 3 / ss0 + 3 / ss0**2 + 2 / ss0**3 <= 10)
    for vv0 in (ss0, 2 * ss0, 5 * ss0, 10 * ss0, 100 * ss0):
        # Scale U to 1; h=ratio-1. The h->0 case is handled separately.
        if ss0 == 1:
            mm = 12 * (vv0 - 6) / vv0**5
        else:
            ap = 1 + 2 * ss0
            bp = ss0 * (2 + ss0)
            mm = -6 / (ss0 - 1) * (ap / vv0**4 - bp / (vv0 + ss0 - 1)**4)
        check(mm <= Fraction(64, 84375))

# Smooth derivative at Wphys: x=Y-alpha+epsilon, |epsilon|<=1/Y.
# The elementary autocorrelation split gives 0<=Ar<=2 for 1/3<=r<=1/2.
bb, dd2, Ar = s.symbols("bb dd2 Ar", positive=True)
rr2 = bb / dd2
beta = 2 / dd2
gamma = 1 / bb
alpha = gamma + 3 / (2 * dd2) - Ar / (4 * bb)
kk = (1 - rr2 / 2 - Ar / 4) / bb
identity(alpha - beta - kk)
s0 = (Ar / 2 - 1) / bb - 1 / dd2
identity(beta + gamma - 2 * alpha - s0)
YY, eta = s.symbols("YY eta", positive=True)
Ueta = YY + eta
base_derivative = (2 * Ueta + h) * s.log(Ueta / YY) + Ueta + h
base_remainder = 2 * YY * ((1 + eta / YY) * s.log(1 + eta / YY) - eta / YY) + h * s.log(1 + eta / YY)
check(s.expand_log(s.simplify(base_derivative - YY - 3 * eta - h - base_remainder), force=True) == 0)
qq = s.symbols("qq", positive=True)
fprime = 1 / (qq * (1 + qq)**3)
fsecond = (1 + 4 * qq) / (2 * qq**3 * (1 + qq)**4)
identity(fprime + s.diff((1 + qq)**-2, qq) / (2 * qq))
identity(fsecond + s.diff(fprime, qq) / (2 * qq))
check(Fraction(256, 1029) < Fraction(1, 4))
check(Fraction(40960, 64827) < Fraction(2, 3))
check(Fraction(3, 5) + Fraction(1, 4) + Fraction(1, 2) < Fraction(3, 2))
check(Fraction(1) + Fraction(1, 4) + Fraction(4, 3) < 3)
# This bounds |B(z)-z(1-z)B'(z)-B(0)| by 3*z^2.
check(Fraction(3, 2) + Fraction(3, 2) == 3)
smooth_unit_budget = Fraction(3) + Fraction(4, 33) + Fraction(4, 11 * 10**6) + Fraction(3, 10**15)
check(smooth_unit_budget < Fraction(25, 8))
# zeta(j)<2 for j>=2 yields M<1/3, Pmax<1/18, D<1.
check(2 * (Fraction(5, 16) + Fraction(1, 253125)) < 1)
physical_unit_budget = Fraction(16, 11) + Fraction(28, 121) + Fraction(108, 1331) + Fraction(1, 1000)
check(Fraction(25, 8) + physical_unit_budget < 5)
hh_actual = Fraction(1, 1000 * 2001)
check(Fraction(2, 5 * 2001) * hh_actual**3 * Fraction(108, 1331) < Fraction(1, 1000))

# Literal-N truncation and exact one-crossing identity, including endpoints.
def b2_fraction(q):
    return q * q - q + Fraction(1, 6)


def floor_fraction(q):
    return q.numerator // q.denominator


endpoint_tests = 0
for y0 in (Fraction(0), Fraction(1, 2), Fraction(1, 3), Fraction(2, 3), Fraction(1, 4), Fraction(5, 7)):
    yy = 10**10 + y0
    for delta in (Fraction(1, 3), Fraction(1, 4), Fraction(1, 5), Fraction(1, 6), Fraction(1, 100), Fraction(2, 7), Fraction(3, 8)):
        zz0 = yy + delta
        target = 1 / (2 * delta)
        NN = (target.numerator + target.denominator - 1) // target.denominator
        check(Fraction(1, 2) <= NN * delta < 1)
        check(1 / (4 * NN * delta) <= Fraction(1, 2))
        for nn in range(1, NN + 1):
            an = nn * yy - floor_fraction(nn * yy)
            etan = nn * delta
            kn = floor_fraction(nn * zz0) - floor_fraction(nn * yy)
            zn = nn * zz0 - floor_fraction(nn * zz0)
            check(0 < etan < 1)
            check(kn in (0, 1))
            check(zn == an + etan - kn)
            lhs = (b2_fraction(zn) - b2_fraction(an)) / (nn**2 * delta)
            rhs = (2 * an - 1) / nn + delta - 2 * kn * (an + etan - 1) / (nn**2 * delta)
            check(lhs == rhs)
            check(abs(b2_fraction(zn) - b2_fraction(an)) <= Fraction(1, 4))
            if an + etan == 1:
                endpoint_tests += 1
                check(kn == 1)
                check(2 * kn * (an + etan - 1) == 0)
check(endpoint_tests > 0)

result = {"supporting_exact_assertions": checks,
          "lean_evidence": False,
          "green_derivative_constant_over_zeta4": "5/16+1/253125",
          "smooth_derivative_upper": "2*zeta_phase^3/(5*d)",
          "source_phi_range": "[-zeta(2)/12,zeta(2)/6]",
          "asymmetric_increment_lower": "-2*M*L-Pmax*Xi-Z",
          "asymmetric_increment_upper": "M*L+Pmax*Xi+Z+T",
          "smooth_asymptotic_constant": "s0=(Ar/2-1)/b-1/d=beta+gamma-2alpha",
          "smooth_strip_bound": "abs(Csm'-Y-s0)<25/(8*Y)",
          "strip_hypotheses": "b=1000,d=2001,0<=Ar<=2,Y>=4,abs(x-(Y-alpha))<=1/Y",
          "total_source_secant_bound": "abs((Phi(z)-Phi(y))/(z-y)-(Y+s0))<5/Y for original roots in Wphys",
          "literal_N_tail_bound": "abs(infinite_secant-finite_N_secant)<=1/2",
          "rational_endpoint_crossing_tests": endpoint_tests,
          "pair_exclusion": False}
encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
Path(__file__).with_suffix(".json").write_text(encoded)
print(encoded, end="")
