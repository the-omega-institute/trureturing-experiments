"""Exact arithmetic checks for the intermediate oblique affine-null regimes."""
from fractions import Fraction as F


def check_uniform_powers():
    maximum_charge = F(1, 12)
    maximum_growth = F(1, 4)
    alpha = maximum_charge / (1 - maximum_charge / 2)
    assert alpha == F(2, 23)
    assert alpha - 1 + 2 * maximum_growth == -F(19, 46)
    assert alpha - 1 < -F(1, 5)
    assert F(2, 3) * (1 - maximum_growth) / maximum_charge == 6
    assert 2 * maximum_growth - 6 == -F(11, 2)
    assert -1 + F(7, 2) * maximum_charge == -F(17, 24)
    assert 2 * F(1, 8) > F(1, 5)

    for ell in (F(1, 24), maximum_charge, F(1, 512)):
        d, nu = 2 - ell, 1 - 3 * ell / 2
        assert d - nu == 1 + ell / 2
        assert 1 < d / (2 * nu) <= F(23, 21) < F(3, 2)
        assert 2 * nu / (d + 2 * nu) - F(1, 2) == -ell / (d + 2 * nu)
        assert d**2 / (2 * (d - nu)**2) >= F(1058, 625) > 1
    for w in (F(0), F(1, 2), F(1)):
        assert F(1, 2) - w/4 == (1-w/2)/2
        assert F(1, 4) + w/8 == (1+w/2)/4
    print("PASS uniform affine bounds, crossing inequalities and Hankel error powers")


def check_fixed_charge():
    ell, outer_growth = F(1, 24), F(1, 4)
    d, nu, r = 2 - ell, 1 - 3 * ell / 2, 1 - ell / 2
    L = 1 / nu
    J_squared = F(2, 3) * (L**2 - 1)
    assert (L, d, nu, r, J_squared) == (
        F(16, 15), F(47, 24), F(15, 16), F(47, 48), F(62, 675)
    )
    assert J_squared / (L * (L + 1)) == ell
    outer_x_power = (outer_growth - 1) / ell
    assert outer_x_power == -18
    threshold = outer_growth * nu / ell
    assert threshold == F(45, 8)
    # The three exact centers have A_c exponents 1/8, 0 and -1/8.
    for center_x_power, center_growth, relative_exponent in (
        (-21, F(1, 8), F(45, 16)),
        (-24, F(0), F(45, 8)),
        (-27, -F(1, 8), F(135, 16)),
    ):
        assert 1 + ell * center_x_power == center_growth
        assert (outer_x_power - center_x_power) * nu == relative_exponent
        assert outer_growth - relative_exponent * ell / nu == center_growth
        # Each momentum is strictly between beta(x_R)^2 and beta(x_R) in scale.
        assert 2 * outer_x_power * nu < center_x_power * nu < outer_x_power * nu
    # The central map for the subcritical path runs from x_1/x_c to x_R/x_c.
    assert -1 / ell - (-21) == -3
    assert outer_x_power - (-21) == 3
    assert 3 * d == F(47, 8)
    assert 3 * (d - nu) == F(49, 16)
    assert 1 / (d - nu) == F(48, 49)
    assert ell / (d - nu) == F(2, 49)
    assert ell / d == F(1, 47)
    # Exact center A_* = 2 has t_min = 2^(-24), while the supercritical
    # path has t_min = R^3 and z_min of order R^(45/16).
    assert F(1, 2)**int(1 / ell) == F(1, 2**24)
    assert -1 / ell - (-27) == 3 and 3 * nu == F(45, 16)
    # At equality with prefactor rho = 1 the powers agree. The exact
    # f(x_R)/f(x_1) factor is greater than one by the analytic monotonicity.
    assert (-1 / ell - outer_x_power) * nu == -threshold

    assert (1 - F(1, 2)/2)/2 == F(3, 8)
    assert d**2 / (2 * (d - nu)**2) == F(4418, 2401)
    assert d**2 / (d - nu)**2 == F(8836, 2401)
    assert 4 * ell / (3 * L * d**2) == F(30, 2209)
    assert 4 * ell / (3 * L * (d - nu)**2) == F(120, 2401)
    print("PASS fixed-charge threshold, affine domains, weighted ratios and ordered constants")


def check_weak_charge():
    # Exponents in j for R, ell, A_c and A_+.
    cutoff, charge, center, outer = 12, -14, 2, 3
    assert center > 0 and center < outer == F(cutoff, 4)
    assert charge + cutoff == -2
    assert charge + cutoff + center == 0
    assert charge + cutoff + outer == 1
    assert charge + center - cutoff == -24
    assert charge + outer - cutoff == -23
    assert 2 * (charge + outer - cutoff) < charge + center - cutoff < charge + outer - cutoff
    assert (charge - cutoff) - (charge + center - cutoff) == -2
    assert (charge + outer - cutoff) - (charge + center - cutoff) == 1
    lambda_zero = 1 / F(3, 2)**2
    assert lambda_zero == F(4, 9)
    # At the central balance Y=sqrt(2). Coefficients are exact even
    # when a rational sample of Y cannot represent the center itself.
    assert F(1, 9) * (1 + F(1, 2)) == F(1, 6)
    for Y in (F(1), F(5, 4), F(2), F(100)):
        z_squared = Y**2 - 1
        w = z_squared / (1 + z_squared)
        assert (lambda_zero/2) * (1 - w/2) == (1 + 1/Y**2) / 9
        assert (Y / (1 + Y)) * z_squared == (Y - 1) * Y
    # Constant and pi coefficients of the inner affine orders.
    affine_first, cutoff_first = (F(1, 4), F(0)), (F(1, 4), F(1, 18))
    assert cutoff_first == (F(1, 2)**2, F(1, 2)**2 * lambda_zero/2)
    assert affine_first != cutoff_first
    assert lambda_zero/4 == F(1, 9)
    print("PASS weak-charge balance chart, finite bulk-plane weight and affine orders")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with python3 -IB to enable assertions.")
    check_uniform_powers()
    check_fixed_charge()
    check_weak_charge()
