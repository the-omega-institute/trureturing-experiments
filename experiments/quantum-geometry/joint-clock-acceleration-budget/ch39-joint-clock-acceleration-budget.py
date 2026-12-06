"""Rational certificates for a joint proper-time and acceleration budget."""

from fractions import Fraction as Q
from math import factorial


def hyperbolic_bounds(value, parity):
    """Enclose cosh (parity 0) or sinh (parity 1) using positive terms."""
    assert 0 <= value <= Q(1, 2)
    degrees = range(parity, 14, 2)
    lower = sum(value**degree / factorial(degree) for degree in degrees)
    next_degree = 14 + parity
    first_omitted = value**next_degree / factorial(next_degree)
    # The omitted tail has successive term ratio at most 1/4.
    return lower, lower + Q(4, 3) * first_omitted


def positive_shear_bounds(level, radius_lower, radius_upper):
    """Check the switch and enclose energy and shear at k=A=1."""
    half = Q(1, 2)
    assert 0 < level <= 1
    assert 0 < radius_lower < radius_upper < half
    sinh_half_lower, sinh_half_upper = hyperbolic_bounds(half, 1)
    assert (1 + level) * hyperbolic_bounds(radius_lower, 1)[1] < sinh_half_lower
    assert (1 + level) * hyperbolic_bounds(radius_upper, 1)[0] > sinh_half_upper

    # Express the energy in d=1/2-r. Its linear coefficient is nonnegative.
    outer_width_lower, outer_width_upper = half - radius_upper, half - radius_lower
    sinh_width_lower = hyperbolic_bounds(outer_width_lower, 1)[0]
    sinh_width_upper = hyperbolic_bounds(outer_width_upper, 1)[1]
    energy_lower = (
        level**2 + 2 * (1 - level**2) * outer_width_lower
        - 2 * (1 + level) * sinh_width_upper
    )
    energy_upper = (
        level**2 + 2 * (1 - level**2) * outer_width_upper
        - 2 * (1 + level) * sinh_width_lower
    )
    shear_lower = 4 * ((1 + level) * radius_lower - half)
    shear_upper = 4 * ((1 + level) * radius_upper - half)
    assert 0 < energy_lower < energy_upper
    assert 0 < shear_lower < shear_upper
    return (energy_lower, energy_upper), (shear_lower, shear_upper)


def check_fixture():
    delta_v, minimum_rate = Q(101, 200), Q(1)
    energy_budget = 2 * delta_v - minimum_rate**2
    assert energy_budget == Q(1, 100)

    energy_at_53, shear_at_53 = positive_shear_bounds(
        Q(53, 100), Q(33432232, 10**8), Q(33432233, 10**8)
    )
    energy_at_54, shear_at_54 = positive_shear_bounds(
        Q(54, 100), Q(33222811, 10**8), Q(33222812, 10**8)
    )
    saturated_energy, saturated_shear = positive_shear_bounds(
        Q(1), Q(25768634, 10**8), Q(25768635, 10**8)
    )
    assert energy_at_53[1] < energy_budget < energy_at_54[0]
    assert energy_at_54[1] < Q(2123, 10**5) < saturated_energy[0]

    # Strict monotonicity places the joint optimum between these two shears.
    joint_lower, joint_upper = Q(4605, 10**5), Q(4653, 10**5)
    assert joint_lower < shear_at_53[0] < shear_at_54[1] < joint_upper
    assert joint_upper < Q(6149, 10**5) < saturated_shear[0]

    sinh_lower, sinh_upper = hyperbolic_bounds(Q(1, 2), 1)
    cosh_lower, cosh_upper = hyperbolic_bounds(Q(1, 2), 0)
    # The free-slope causal bound is 2 sqrt(E_0 times (1-2 tanh(1/2))).
    causal_squared_lower = 4 * energy_budget * (1 - 2 * sinh_upper / cosh_lower)
    causal_squared_upper = 4 * energy_budget * (1 - 2 * sinh_lower / cosh_upper)
    assert joint_upper**2 < Q(5505, 10**5)**2 < causal_squared_lower
    assert causal_squared_upper < Q(5506, 10**5)**2

    print("E_0=1/100: the joint optimum is in (0.04605, 0.04653).")
    print("The causal-only bound exceeds 0.05505 and the acceleration-only optimum exceeds 0.06149.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_fixture()
