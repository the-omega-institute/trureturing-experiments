"""Rational replay for saturated Brinkmann rate scheduling."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def check_symmetric_supports():
    coordinate_replay = (
        Path(__file__).resolve().parent.parent
        / "joint-clock-acceleration-budget"
        / "ch39-joint-clock-acceleration-budget.py"
    )
    prior = run_path(str(coordinate_replay))
    hyperbolic = prior["hyperbolic_bounds"]
    radius_lower, radius_upper = Q(25768634, 10**8), Q(25768635, 10**8)
    energy, shear = prior["positive_shear_bounds"](Q(1), radius_lower, radius_upper)
    average_multiplier_upper = shear[1] - 2 * energy[0]
    assert 0 < average_multiplier_upper < Q(1, 50)

    # V=1, a=4, τ₀=1/2. q + 16 e(1) q²=1 for q=τ_*².
    rate_squared_lower, rate_squared_upper = Q(78, 100), Q(80, 100)
    assert rate_squared_lower + 16 * energy[1] * rate_squared_lower**2 < 1
    assert rate_squared_upper + 16 * energy[0] * rate_squared_upper**2 > 1
    assert Q(1, 4) < rate_squared_lower < rate_squared_upper
    assert 16 * rate_squared_upper * average_multiplier_upper < 1

    # For the floor-slack variation, test rank using two inner supports and one outer.
    assert 0 < Q(1, 20) < Q(1, 10) < Q(3, 20) < radius_lower
    assert radius_upper < Q(26, 100) < Q(27, 100) < Q(1, 2)
    assert hyperbolic(Q(1, 20), 0)[1] < hyperbolic(Q(1, 10), 0)[0]
    # Q minus its inner affine expression in C equals 2A(cosh(t-r)-1) - 1/a.
    cosh_difference_upper = hyperbolic(Q(27, 100) - radius_lower, 0)[1] - 1
    assert 2 * 4 * rate_squared_upper * cosh_difference_upper < Q(1, 4)
    print("V=1, a=4, τ₀=1/2: saturation has floor slack and the three variation rows are independent.")

    # At τ₀=1, V is selected as 1+a² e(1) to force both boundaries.
    # Both a=4 and a=2 have strictly positive one-sided derivative at s=1.
    assert 16 * average_multiplier_upper < 1
    endpoint_multiplier_lower = 2 * (hyperbolic(Q(1, 2) - radius_upper, 0)[0] - 1)
    endpoint_multiplier_upper = 2 * (hyperbolic(Q(1, 2) - radius_lower, 0)[1] - 1)
    assert 4**2 * 2 * endpoint_multiplier_lower > 1
    assert 2**2 * 2 * endpoint_multiplier_upper < 1

    # On the corner with a=4, use unit-integral squared bumps.
    # Their averages lie in the ranges of C, x_* and |φ| on the supports.
    acceleration, beta = Q(4), Q(3, 2)
    assert 0 < beta < 2
    q_limit = Q(1, 100)
    p_lower, p_upper = Q(259, 1000), Q(26, 100)
    h_lower, h_upper = Q(48, 100), Q(49, 100)
    assert q_limit < radius_lower < radius_upper < p_lower < p_upper < h_lower < h_upper < Q(1, 2)
    cosh_q_upper = hyperbolic(q_limit, 0)[1]
    cosh_p_lower = hyperbolic(p_lower, 0)[0]
    cosh_p_upper = hyperbolic(p_upper, 0)[1]
    cosh_h_lower = hyperbolic(h_lower, 0)[0]
    cosh_h_upper = hyperbolic(h_upper, 0)[1]
    sinh_outer_upper = hyperbolic(Q(1, 2) - radius_lower, 1)[1]
    sinh_radius_lower = hyperbolic(radius_lower, 1)[0]
    x_q_lower = 4 * (1 - sinh_outer_upper * cosh_q_upper / sinh_radius_lower)
    x_p_lower = 4 * (hyperbolic(Q(1, 2) - p_upper, 0)[0] - 1)
    x_p_upper = 4 * (hyperbolic(Q(1, 2) - p_lower, 0)[1] - 1)
    x_h_upper = 4 * (hyperbolic(Q(1, 2) - h_lower, 0)[1] - 1)
    denominator_lower = x_q_lower - cosh_q_upper * x_p_upper / cosh_p_lower
    assert denominator_lower > Q(1, 10)
    assert cosh_h_lower * x_p_lower / cosh_p_upper > x_h_upper

    mass = beta * acceleration
    # X_h is nonnegative. This bounds the inner and near-switch correction coefficients.
    center_coefficient_upper = (1 + mass * cosh_h_upper * x_p_upper / cosh_p_lower) / denominator_lower
    switch_coefficient_upper = (mass * cosh_h_upper + center_coefficient_upper * cosh_q_upper) / cosh_p_lower
    phi_h_lower = 2 * (hyperbolic(h_lower - radius_upper, 0)[0] - 1)
    phi_p_upper = 2 * (hyperbolic(p_upper - radius_lower, 0)[1] - 1)
    assert mass * phi_h_lower - 1 / acceleration - switch_coefficient_upper * phi_p_upper > Q(4, 100)
    print("At the floor-and-saturation corner, a=4 gives a strict gain and a=2 remains globally optimal.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_symmetric_supports()
