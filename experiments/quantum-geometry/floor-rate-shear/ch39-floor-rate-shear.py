"""Rational certificates for the rate-floor threshold in Brinkmann shear."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def check_floor_threshold():
    coordinate_replay = (
        Path(__file__).resolve().parent.parent
        / "joint-clock-acceleration-budget"
        / "ch39-joint-clock-acceleration-budget.py"
    )
    prior = run_path(str(coordinate_replay))
    positive_shear_bounds = prior["positive_shear_bounds"]
    hyperbolic_bounds = prior["hyperbolic_bounds"]

    normalized_energy = Q(1, 100)
    level_lower, level_upper = Q(53, 100), Q(54, 100)
    radius_lower, radius_upper = Q(33222811, 10**8), Q(33432233, 10**8)
    energy_left, shear_left = positive_shear_bounds(
        level_lower, Q(33432232, 10**8), radius_upper
    )
    energy_right, shear_right = positive_shear_bounds(
        level_upper, radius_lower, Q(33222812, 10**8)
    )
    assert 0 < level_lower < level_upper < 1
    assert energy_left[1] < normalized_energy < energy_right[0]
    assert 0 < shear_left[0] < shear_right[1]
    # The radius decreases with s. Both factors of U(s) increase with s.
    cosh_left = hyperbolic_bounds(Q(1, 2) - radius_upper, 0)[0]
    cosh_right = hyperbolic_bounds(Q(1, 2) - radius_lower, 0)[1]
    threshold_lower = 2 * (1 + level_lower) * (cosh_left - 1)
    threshold_upper = 2 * (1 + level_upper) * (cosh_right - 1)
    assert Q(4, 100) < threshold_lower < threshold_upper < Q(5, 100)

    no_gain_acceleration, gain_acceleration = Q(4), Q(8)
    assert (Q(29, 25) - 1) / no_gain_acceleration**2 == normalized_energy
    assert (Q(41, 25) - 1) / gain_acceleration**2 == normalized_energy
    average_multiplier_upper = level_upper * shear_right[1] - 2 * normalized_energy
    assert 0 < average_multiplier_upper < Q(6, 1000)
    assert gain_acceleration**2 * average_multiplier_upper < 1
    assert no_gain_acceleration**2 * average_multiplier_upper < 1
    assert no_gain_acceleration**2 * threshold_upper < 1
    assert gain_acceleration**2 * threshold_lower > 1

    # The bracket proves strict first-order gain throughout the chosen support.
    outer_support_start, outer_support_end = Q(47, 100), Q(49, 100)
    assert radius_upper < outer_support_start < outer_support_end < Q(1, 2)
    cosh_support_lower = hyperbolic_bounds(outer_support_start - radius_upper, 0)[0]
    multiplier_support_lower = (1 + 1 / level_upper) * (cosh_support_lower - 1)
    beta = Q(3, 2)
    penalty_upper = 1 / (gain_acceleration * level_lower)
    assert beta * gain_acceleration * multiplier_support_lower - penalty_upper > Q(7, 100)

    print("At k=τ₀=1 both constant optimizers sit at the floor, with c/A in (0.53, 0.54).")
    print("At a=4, V=29/25 the constant pair is globally optimal over rate schedules.")
    print("At a=8, V=41/25 a rate bump strictly improves the constant pair.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_floor_threshold()
