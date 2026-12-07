"""Exact arithmetic for the acoustic triangle tangent scaling residue."""

from fractions import Fraction as Q
from math import prod


def frequency_fraction(speeds: tuple[Q, Q, Q]) -> Q:
    squared_speeds = [speed**2 for speed in speeds]
    coefficients = [
        -speed_squared / prod(other - speed_squared for other in squared_speeds if other != speed_squared)
        for speed_squared in squared_speeds
    ]
    assert sum(coefficients) == 0
    for p0_squared in (Q(0), Q(1, 7), Q(31, 11)):
        fraction = p0_squared / prod(p0_squared + speed_squared for speed_squared in squared_speeds)
        assert fraction == sum(
            coefficient / (p0_squared + speed_squared)
            for coefficient, speed_squared in zip(coefficients, squared_speeds)
        )

    c, d, e = speeds
    integral_over_pi = sum(coefficient / speed for coefficient, speed in zip(coefficients, speeds))
    assert integral_over_pi == 1 / ((c + d) * (d + e) * (e + c))
    return integral_over_pi


def main() -> None:
    acoustic_speeds = (Q(1, 2), Q(2, 3), Q(3, 4))
    coefficient_times_pi_squared = frequency_fraction(acoustic_speeds) / 4
    assert coefficient_times_pi_squared == Q(72, 595)
    # At coincident speeds the simplex integral is its area times c^-3.
    common_speed = Q(2, 3)
    simplex_integral = Q(1, 2) / common_speed**3
    assert simplex_integral / 16 == 1 / (32 * common_speed**3)
    print(f"mixed triangle residue {coefficient_times_pi_squared}/pi²")
    print(f"unit speed residue {Q(1, 32)}/pi²")


if __name__ == "__main__":
    main()
