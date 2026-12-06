"""Rational certificate for an interior constant proper-time rate."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

coordinate_replay = (
    Path(__file__).resolve().parent.parent
    / "joint-clock-acceleration-budget"
    / "ch39-joint-clock-acceleration-budget.py"
)
positive_shear_bounds = run_path(str(coordinate_replay))["positive_shear_bounds"]


def threshold_bounds(level, energy, shear):
    """Enclose H(s) at k=1."""
    d_lower = level * shear[0] - 2 * energy[1]
    d_upper = level * shear[1] - 2 * energy[0]
    assert 0 < d_lower < d_upper
    return 1 / d_upper + energy[0] / d_upper**2, 1 / d_lower + energy[1] / d_lower**2


def check_rate_squared_bounds(lower, upper, energy, acceleration, longitudinal):
    """Enclose the positive solution of q + a² e(s) q² = V."""
    assert 0 < lower < upper
    assert lower + acceleration**2 * energy[1] * lower**2 < longitudinal
    assert upper + acceleration**2 * energy[0] * upper**2 > longitudinal


def check_interior_optimum():
    acceleration, longitudinal, minimum_rate = Q(20), Q(1), Q(1, 2)
    dimensionless_cap = acceleration**2 * longitudinal
    level_left, level_right = Q(3, 5), Q(7, 10)
    energy_left, shear_left = positive_shear_bounds(
        level_left, Q(32018561, 10**8), Q(32018562, 10**8)
    )
    energy_right, shear_right = positive_shear_bounds(
        level_right, Q(30191879, 10**8), Q(30191880, 10**8)
    )
    energy_saturated, shear_saturated = positive_shear_bounds(
        Q(1), Q(25768634, 10**8), Q(25768635, 10**8)
    )
    assert threshold_bounds(level_right, energy_right, shear_right)[1] < dimensionless_cap
    assert dimensionless_cap < threshold_bounds(level_left, energy_left, shear_left)[0]

    rate_squared_left_upper = Q(61, 100)**2
    rate_squared_right_lower = Q(58, 100)**2
    check_rate_squared_bounds(
        Q(36, 100), rate_squared_left_upper, energy_left, acceleration, longitudinal
    )
    check_rate_squared_bounds(
        rate_squared_right_lower, Q(35, 100), energy_right, acceleration, longitudinal
    )
    # The rate strictly decreases with s.
    assert minimum_rate**2 < rate_squared_right_lower < rate_squared_left_upper

    saturated_rate_squared_lower, saturated_rate_squared_upper = Q(28928, 10**5), Q(28929, 10**5)
    check_rate_squared_bounds(
        saturated_rate_squared_lower, saturated_rate_squared_upper,
        energy_saturated, acceleration, longitudinal
    )
    assert minimum_rate**2 < saturated_rate_squared_lower
    assert acceleration * saturated_rate_squared_upper * shear_saturated[1] < Q(356, 1000)

    witness_energy, witness_shear = positive_shear_bounds(
        Q(13, 20), Q(31078799, 10**8), Q(31078800, 10**8)
    )
    witness_rate_squared_lower = Q(35377, 10**5)
    check_rate_squared_bounds(
        witness_rate_squared_lower, Q(35379, 10**5), witness_energy, acceleration, longitudinal
    )
    assert minimum_rate**2 < witness_rate_squared_lower
    assert acceleration * witness_rate_squared_lower * witness_shear[0] > Q(362, 1000)

    print("The optimum has central fraction in (0.6, 0.7) and constant proper-time rate in (0.58, 0.61).")
    print("A feasible interior pair has shear above 0.362, versus less than 0.356 at saturation.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this replay with Python assertions enabled.")
    check_interior_optimum()
