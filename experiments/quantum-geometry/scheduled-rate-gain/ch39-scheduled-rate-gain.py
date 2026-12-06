"""Rational verification of a shear gain from a variable rate."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
from runpy import run_path


def check_scheduled_rate_gain():
    lab = Path(__file__).resolve().parent.parent
    prior = run_path(str(lab / "actual-acceleration-rate" / "ch39-actual-acceleration-rate.py"))
    prior["check_interior_optimum"]()

    acceleration, rate_floor = Q(20), Q(1, 2)
    rate_lower, rate_upper = Q(58, 100), Q(61, 100)
    fraction_lower, fraction_upper = Q(3, 5), Q(7, 10)
    radius_lower, radius_upper = Q(30191879, 10**8), Q(32018562, 10**8)
    # The certified radius decreases with the central control fraction.
    width, outer_center, inner_width = Q(1, 50), Q(2, 5), Q(1, 5)
    assert 0 < inner_width < radius_lower < radius_upper < outer_center - 2 * width
    assert outer_center + 2 * width < Q(1, 2)
    assert fraction_lower < fraction_upper < 1

    # Integrate (1-s²)^3 on [-1,1] and the squared smoothstep on [0,1].
    shape_integral = 2 * sum(Q((-1)**j * comb(3, j), 2*j + 1) for j in range(4))
    ramp_integral = Q(9, 5) - Q(12, 6) + Q(4, 7)
    position_integral = 2 * width**3 * shape_integral
    inner_integral = inner_width * shape_integral
    outer_integral = 4 * width * (1 + ramp_integral)
    assert shape_integral == Q(32, 35)
    assert ramp_integral == Q(13, 35)

    # |P| ≤ width², |P′| ≤ 6 width, |P″| ≤ 6, and |b′| ≤ 6/inner_width.
    position_control_bound = 6 + width**2
    position_energy_bound = (6 * width)**2 + width**4
    inner_derivative_bound = 6 / inner_width
    outer_derivative_bound = Q(3, 2) / width
    # These bound α, so |h| ≤ 1 on the disjoint supports.
    alpha_lower = (acceleration * rate_lower * position_integral - outer_integral) / inner_integral
    alpha_upper = (acceleration * rate_upper * position_integral - outer_integral) / inner_integral
    assert -1 < alpha_lower < alpha_upper < 0

    epsilon = Q(1, 100)
    residual_upper = epsilon**2 * (1 + position_energy_bound)
    budget_linear_lower = (rate_lower - epsilon) * inner_integral
    # B ≤ 1 for the inner bump. The discriminant is positive.
    assert budget_linear_lower > 0
    assert budget_linear_lower**2 > residual_upper
    correction_bound = Q(1, 500)
    assert residual_upper / budget_linear_lower < correction_bound

    perturbed_rate_lower = rate_lower - epsilon - correction_bound
    assert rate_floor < perturbed_rate_lower
    # Outer plateau acceleration cap. The plateau has rate increment epsilon.
    assert position_control_bound < acceleration * rate_lower
    # Outer ramps have δf=0 and w′² ≤ 4 ||ψ′||² w.
    assert epsilon * outer_derivative_bound**2 < acceleration**2 * rate_lower**3
    # Uniform cap margin on the central bump.
    central_control_bound = fraction_upper * acceleration * rate_upper**2
    central_rate_derivative_bound = (epsilon + correction_bound) * inner_derivative_bound
    assert central_control_bound**2 + central_rate_derivative_bound**2 < (
        acceleration**2 * perturbed_rate_lower**4
    )

    shear_gain = 2 * epsilon * position_integral
    assert shear_gain == Q(4, 13671875)
    print(f"The scheduled rate preserves the displacement and gains exactly {shear_gain} in shear.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_scheduled_rate_gain()
