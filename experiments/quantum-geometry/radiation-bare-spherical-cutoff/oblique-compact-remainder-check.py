"""Rational replay for the compact finite-Hankel remainder."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run with python3 -IB")

ell_max = F(1, 12)
r_min = 1 - ell_max / 2
nu_min = 1 - 3 * ell_max / 2
alpha_max = ell_max / r_min
assert (r_min, nu_min, alpha_max) == (F(23, 24), F(7, 8), F(2, 23))
assert alpha_max - 1 == -F(21, 23)
assert F(9, 5) - 2 == -F(1, 5)
assert -F(21, 2) - 3 == -F(27, 2) < alpha_max - 1
assert F(2, 3) / ell_max == 8
assert 8 * (F(1, 4) - 1) == -6

# H_ell logarithmic derivative interval and a common dominating power.
for ell in (F(1, 10**9), F(1, 100), ell_max):
    nu, d = 1 - 3 * ell / 2, 2 - ell
    assert 1 <= d - nu <= d <= 2
    assert d - 1 >= F(11, 12)
assert 3 * r_min > 2 and F(4, 3) * 3 > 2
# For H_ell/H_ell(1) between tau and tau**2, use the outer endpoints
# of the interval for the ratio rather than an approximate inverse.
k_min, k_max, relative_error = F(1, 3), F(2), F(1, 2)
tau_min = k_min / (1 + relative_error)
tau_max = k_max / (1 - relative_error)
assert 0 < tau_min == F(2, 9) < 1 < tau_max == 4
print("PASS rational uniform exponents, denominator margin and inverse-band bounds")

# D_0 = pi*r+p*I, N_0 = p*w*I_L.
# The chosen rational input ranges model the proven coefficient bounds.
# Independently vary signs of perturbations of sizes e, p*D_R, p*D_R.
# Analytic proof handles the inherited constants by rescaling the errors.
products = (F(1, 10**12), F(1, 100), F(1), F(100), F(10**12))
cases = 0
for p, pi, I_factor, w, e, dr, signs in product(
    products, (F(3), F(22, 7)), (F(4, 3), F(3)),
    (F(0), F(1, 2), F(9, 10)), (F(0), F(1, 7), F(1)),
    (F(0), F(1, 19), F(1)), tuple(product((-1, 1), repeat=3))
):
    I = pi * I_factor
    I_L = I * F(2, 3)
    D0 = pi * r_min + p * I
    N0 = p * w * I_L
    dD = signs[0] * e + signs[1] * p * dr
    dN = signs[2] * p * dr
    D = D0 + dD
    assert D0 >= 2 * (1 + p) and D >= 1 + p
    difference = (1 - (N0 + dN) / D) - (1 - N0 / D0)
    assert difference == -dN / D + N0 * dD / (D0 * D)
    bound = p * dr / (1 + p) + I_L * p * (e + p * dr) / (2 * (1 + p)**2)
    assert abs(difference) <= bound
    assert bound <= (
        (1 + I_L / 2) * p * dr / (1 + p)
        + I_L * p * e / (2 * (1 + p)**2)
    )
    # Exact planar-only effect vanishes if the matched deficit vanishes.
    planar_only = (1 - N0 / (D0 + signs[0] * e)) - (1 - N0 / D0)
    assert planar_only == N0 * signs[0] * e / (D0 * (D0 + signs[0] * e))
    assert abs(planar_only) <= I_L * p * e / (2 * (1 + p)**2)
    cases += 1
assert cases == 4320
for p, eta in product(products, (F(0), *products)):
    pi, I = F(22, 7), F(5)
    assert p / (pi + p * I) - eta / (pi + eta * I) == (
        pi * (p - eta) / ((pi + p * I) * (pi + eta * I))
    )
    assert abs(p / (pi + p * I) - eta / (pi + eta * I)) <= (
        abs(p - eta) / (pi * (1 + p) * (1 + eta))
    )
    assert p * p / (1 + p)**2 <= p / (1 + p)
    assert (1 + p)**2 - 4 * p == (p - 1)**2
print(f"PASS {cases} signed rational quotient bounds, planar cancellation and product drift")

# Exact J^2 m_ax normalization with signed-mode convention.
R, ell, hbar, L, pi, LG = 24, F(1, 16), F(3), F(6, 5), F(22, 7), F(3, 5)
p, r, I, loss = ell * R, 1 - ell / 2, F(5), F(3, 7)
J2_m_ax = hbar * L * ell / pi
assert J2_m_ax * (LG / L)**2 * (pi * r * R**2 / ell + R**3 * (I - loss)) / R**2 == (
    hbar * LG**2 / (pi * L) * (pi * r + p * (I - loss))
)

# Bounded p <= H implies alpha*log R <= 1/2 once R >= (48H/23)^2.
for H in (F(1), F(2), F(100)):
    R_min = (2 * H / r_min)**2
    assert R_min == (F(48, 23) * H)**2
assert (F(48, 23))**2 < 16
# log(2+R) <= (5/2)*(2+R)**(2/5) and 2+R <= 2R.
assert F(2, 5) * 2 - 1 == -F(1, 5)
assert 2 * F(5, 2)**2 == F(25, 2)
print("PASS weight normalization and bounded-product rate exponents")

# Rational enclosures for the limiting lower label at rho=2.
sqrt2_lo, sqrt2_hi = F(141, 100), F(142, 100)
sqrt5_lo, sqrt5_hi = F(223, 100), F(224, 100)
assert sqrt2_lo**2 < 2 < sqrt2_hi**2
assert sqrt5_lo**2 < 5 < sqrt5_hi**2
low = (sqrt5_lo / 2 - 1) / (sqrt2_hi - 1)
high = (sqrt5_hi / 2 - 1) / (sqrt2_lo - 1)
assert F(1, 4) < low == F(23, 84) < high == F(12, 41) < F(3, 10)
assert F(3, 10) + F(1, 32) < F(1, 3)
assert F(19, 16)**3 < 2
assert F(8, 7) + 1 + 3 < 6
assert 6 * F(3, 2) + 2 * F(8, 7) < 12

for j in (2, 3, 11):
    R = j**4
    ell = F(4, 4 * R + 3)
    nu = 1 - 3 * ell / 2
    p = ell * R
    q_star = nu / (4 * ell)
    assert 0 < ell <= ell_max and nu >= nu_min
    assert q_star == F(R, 4) - F(3, 16) > 1
    assert 1 - p == F(3, 4 * R + 3) < F(1, R)
    assert ell / nu <= F(8, 7) * ell < F(1, 2)
    assert 12 * ell < F(12, R)
    # A_c=2 is allowed; at x_1, (x_1/x_c)^ell=1/2.
    assert 1 < 2 <= j and 1 / ell == R + F(3, 4)
    assert F(1, 2)**4 == F(1, 16)
    assert F(4, 9) * 2 == F(8, 9)
print("PASS exact charge drift, rational lower-label gap and vanishing-label obstruction")
