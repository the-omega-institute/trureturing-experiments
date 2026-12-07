from fractions import Fraction as Q
from math import isqrt


SCALE = 10**8


def sqrt_bounds(value):
    assert value > 0
    lower_numerator = isqrt(value.numerator * SCALE**2 // value.denominator)
    return Q(lower_numerator, SCALE), Q(lower_numerator + 1, SCALE)


def energy_bounds(radius, heavy):
    offset = radius**2 - Q(13, 16)
    gap_lower, gap_upper = sqrt_bounds(offset**2 + 36)
    midpoint = Q(5, 2) + offset / 2
    if heavy:
        squared_lower, squared_upper = midpoint + gap_lower / 4, midpoint + gap_upper / 4
    else:
        squared_lower, squared_upper = midpoint - gap_upper / 4, midpoint - gap_lower / 4
    return sqrt_bounds(squared_lower)[0], sqrt_bounds(squared_upper)[1]


def heavy_velocity_bounds(radius):
    offset = radius**2 - Q(13, 16)
    assert offset > 0
    gap_lower, gap_upper = sqrt_bounds(offset**2 + 36)
    energy_lower, energy_upper = energy_bounds(radius, heavy=True)
    slope_lower = Q(1, 2) + offset / (4 * gap_upper)
    slope_upper = Q(1, 2) + offset / (4 * gap_lower)
    return radius * slope_lower / energy_upper, radius * slope_upper / energy_lower


def main():
    # Uniform light-velocity bounds for q >= 6.
    light_diagonal_mass = Q(147, 64)
    assert Q(1, 16) * 36 > Q(11, 25)**2 * (light_diagonal_mass + 36 * Q(1, 4))
    smallest_offset = 36 - Q(13, 16)
    assert smallest_offset**2 > Q(49, 50)**2 * (smallest_offset**2 + 36)
    assert 2 * (Q(1, 2) - Q(49, 50) / 4) == Q(51, 100)
    assert heavy_velocity_bounds(Q(1))[1] < Q(13, 50) < Q(11, 25)
    assert heavy_velocity_bounds(Q(2))[0] > Q(51, 100)

    # The minimizing heavy radius is in (1, 2) throughout K in [8, 9].
    lower_estimates = []
    for interval in range(8):
        left = 1 + Q(interval, 8)
        right = left + Q(1, 8)
        lower_estimates.append(
            energy_bounds(left, heavy=True)[0] + energy_bounds(8 - right, heavy=False)[0]
        )
    lower_at_eight = min(lower_estimates)
    assert lower_at_eight > sqrt_bounds(Q(32))[1]
    upper_at_nine = energy_bounds(Q(2), heavy=True)[1] + energy_bounds(Q(7), heavy=False)[1]
    assert upper_at_nine < sqrt_bounds(Q(81, 2))[0]
    assert energy_bounds(Q(2), heavy=True)[1] < Q(5, 2)
    assert energy_bounds(Q(6), heavy=False)[0] > 3

    print("Exact lower bound for F(8):", lower_at_eight)
    print("Exact upper bound for F(9):", upper_at_nine)
    print("Unique mixed kinematic crossing lies between 8 and 9.")


if __name__ == "__main__":
    main()
