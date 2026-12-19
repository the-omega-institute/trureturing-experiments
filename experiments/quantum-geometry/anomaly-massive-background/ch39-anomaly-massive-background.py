"""Replay the degree-six vacuum coefficient on the low-curvature branch."""

import sympy as sy


r, b, xi, zeta = sy.symbols("r b xi zeta")
alpha = 6*xi - 1


def truncate(expression, order):
    coefficients = sy.Poly(sy.expand(expression), zeta, b).as_dict()
    return sy.Add(*(value*zeta**j*b**k for (j, k), value in coefficients.items()
                    if j <= order and k <= 1))


def time_derivative(expression, order):
    """Apply (a/a') d/d eta through the first order in b."""
    return truncate(2*r*(1-r)*sy.diff(expression, r) - 4*b*sy.diff(expression, b)
                    - (1+r+2*b)*zeta*sy.diff(expression, zeta), order)


def inverse_relative_frequency(relative, order):
    increment = relative - 1
    return truncate(1 - increment + increment**2 - increment**3, order)


def logarithmic_slope(relative, order):
    inverse = inverse_relative_frequency(relative, order)
    return truncate(r + time_derivative(relative, order)*inverse, order)


def energy_coefficient():
    half, quarter = sy.Rational(1, 2), sy.Rational(1, 4)
    relative = sy.Integer(1)
    for order in (2, 4, 6):
        slope = logarithmic_slope(relative, order - 2)
        residual = truncate(relative**2 - 1 + zeta**2 * (
            half*time_derivative(slope, order - 2)
            - half*(1+2*b)*slope - quarter*slope**2 + 2*alpha*b), order)
        relative -= half*residual.coeff(zeta, order)*zeta**order

    inverse = inverse_relative_frequency(relative, 6)
    slope = logarithmic_slope(relative, 4)
    energy = truncate(half*(relative + inverse) + zeta**2*inverse*(
        slope**2/8 - half*alpha*(slope+1)), 6)
    coefficients = sy.Poly(energy.coeff(zeta, 6), r).terms()
    # The l=0 radial moment is 1/3. The overall energy convention adds 1/4.
    return sy.factor(sum(value*sy.prod(sy.Rational(2*j, 2*j+3)
                                         for j in range(1, l+1))/12
                         for (l,), value in coefficients))


def check_signed_family(curvature_coefficient):
    base_xi = sy.Rational(23, 100)
    inverse_mass = 4*(1 - sy.Rational(2, 2) + sy.Rational(1, 3))
    signed_pairs = (sy.Rational(211, 882) - base_xi)*inverse_mass
    left = sy.Symbol("left")
    across_pair = sy.factor(curvature_coefficient.subs(xi, left)
                            - curvature_coefficient.subs(xi, sy.Rational(1, 2)-left))
    slope = sy.cancel(across_pair/(2*left - sy.Rational(1, 2)))
    assert slope == sy.Rational(1783, 80)
    signed_curvature = curvature_coefficient.subs(xi, base_xi)*inverse_mass + slope*signed_pairs
    assert signed_curvature == sy.Rational(2339359, 3307500)

    # At fixed late conformal-time translation, integrating a^-12 yields
    # a^-11/11 in the curve for the scale factor.
    a = sy.Symbol("a", positive=True)
    assert sy.integrate(a**-12, (a, 1, sy.oo)) == sy.Rational(1, 11)
    print(f"Translated signed family: {signed_curvature} > 0")


if __name__ == "__main__":
    actual_h = energy_coefficient()
    fixed_scale = truncate((1+3*b)*actual_h, 0)
    assert sy.expand(fixed_scale.subs(b, 0) - (211 - 882*xi)/10080) == 0
    curvature = sy.expand(fixed_scale).coeff(b)
    assert sy.factor(curvature - (36960*xi**2 - 14914*xi + 1527)/160) == 0
    print(f"Curvature coefficient at fixed scale factor: {curvature}")
    check_signed_family(curvature)
