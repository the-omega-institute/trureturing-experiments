"""Rational bounds for variable-rate shear in the unit defocusing profile."""

from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path


def check_certificate():
    lab = Path(__file__).resolve().parent.parent
    prior = run_path(str(lab / "joint-clock-acceleration-budget" / "ch39-joint-clock-acceleration-budget.py"))
    hyperbolic = prior["hyperbolic_bounds"]
    half = Q(1, 2)
    cosh_lower, cosh_upper = hyperbolic(half, 0)
    sinh_lower, sinh_upper = hyperbolic(half, 1)

    # The hyperbolic-moment multiplier is 1-λ cosh(t) for λ=2/(1+cosh(1/2)).
    sigma_upper = (cosh_upper - 1) / (1 + cosh_upper)
    assert sigma_upper < Q(3, 50)
    lambda_lower = 2 / (1 + cosh_upper)
    zero_lower, zero_upper = Q(35537478, 10**8), Q(35537479, 10**8)
    assert 2 * hyperbolic(zero_lower, 0)[1] < 1 + cosh_lower
    assert 2 * hyperbolic(zero_upper, 0)[0] > 1 + cosh_upper
    sinh_difference_upper = sinh_upper - 2 * hyperbolic(zero_lower, 1)[0]
    assert sinh_difference_upper < 0
    mean_weight_upper = 2 * (2 * zero_upper - half + lambda_lower * sinh_difference_upper)
    assert mean_weight_upper < Q(37, 1000)

    gram_lower = 1 - 2 * sinh_upper / cosh_lower
    gram_upper = 1 - 2 * sinh_lower / cosh_upper
    assert Q(3, 40) < gram_lower < gram_upper < Q(19, 250)
    acceleration, budget, floor_squared = Q(4), Q(1), Q(1, 4)
    shear_upper = Q(3, 10)
    available_excess = budget - floor_squared - (shear_upper / 2)**2 / gram_upper
    assert available_excess > 0
    assert 2 * acceleration * (
        sigma_upper * available_excess + floor_squared * mean_weight_upper
    ) < shear_upper
    assert Q(47, 100)**2 < 4 * gram_lower * (budget - floor_squared)

    # A saturated constant-rate admissible pair gives a lower bound.
    energy, shear = prior["positive_shear_bounds"](
        Q(1), Q(25768634, 10**8), Q(25768635, 10**8)
    )
    q_low, q_high = Q(78, 100), Q(80, 100)
    assert q_low + acceleration**2 * energy[1] * q_low**2 < budget
    assert q_high + acceleration**2 * energy[0] * q_high**2 > budget
    assert floor_squared < q_low and acceleration * q_low * shear[0] > Q(19, 100)

    # Relax only to the energy-dependent coordinate envelope.
    # x=m u²(1-u)². Integrate its squared derivative and the two beta polynomials.
    amplitude = Q(11, 2)
    shape_mean = Q(factorial(2)**2, factorial(5))
    shape_square_mean = Q(factorial(4)**2, factorial(9))
    slope_square_mean = 4 * sum(
        Q(coefficient, degree + 1)
        for degree, coefficient in enumerate((1, -6, 13, -12, 4), start=2)
    )
    witness_energy = amplitude**2 * (slope_square_mean + shape_square_mean)
    assert witness_energy == Q(1573, 2520)
    rate_mass = budget - witness_energy
    assert rate_mass > floor_squared
    rate_bound_lower = Q(5, 3)
    assert rate_bound_lower**2 / (1 + acceleration * rate_bound_lower) == Q(25, 69)
    assert rate_mass > Q(25, 69)
    # On [0,1] the base shape lies in [0,1/16] and its second derivative in [-1,2].
    assert acceleration * rate_bound_lower**2 > amplitude * max(Q(2), 1 + Q(1, 16))
    relaxed_shear = 2 * amplitude * shape_mean
    assert relaxed_shear == Q(11, 30) > shear_upper

    print("Actual cap: maximum shear is greater than 0.19 and less than 0.30.")
    print("The energy-dependent coordinate envelope admits 11/30; the causal bound exceeds 0.47.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_certificate()
