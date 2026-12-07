"""Exact bounds for critical Weyl scaling in a flat acoustic fixture."""

from fractions import Fraction as F
from itertools import product

C = F(1, 2)
RADIUS = F(1, 32)
SEPARATION = F(2)


def interval_at_scale(scale):
    radius = RADIUS * scale
    separation = SEPARATION * scale
    time_max = 2 * radius
    x_min = separation - 2 * radius
    x_max = separation + 2 * radius
    assert x_min**2 > time_max**2  # Physical metric speed is one.
    denom_min = x_min**2 - (C * time_max)**2
    denom_max = x_max**2 + 2 * time_max**2
    offsets = (-radius, radius)
    for left, right in product(product(offsets, repeat=4), repeat=2):
        dt, x, y, z = (b - a for a, b in zip(left, right))
        x += separation
        denom = x*x + y*y + z*z - (C * dt)**2
        assert denom_min <= denom <= denom_max
    return 1 / denom_max, 1 / denom_min


def check_exponential_ratio(lower, upper):
    # e^(-x) is decreasing. For 0 <= x <= 1, the second and third
    # Taylor truncations are, respectively, upper and lower bounds.
    assert 0 < lower <= upper < 1
    ratio_upper = 1 - lower + lower**2 / 2
    ratio_lower = 1 - upper + upper**2 / 2 - upper**3 / 6
    assert F(3, 4) < ratio_lower < ratio_upper < F(4, 5)


def main():
    tangent_lower, tangent_upper = F(256, 1091), F(1024, 3843)
    for resolution in (1, 2, 4, 8, 16):
        scale = F(1, resolution)
        lower, upper = interval_at_scale(scale)
        assert scale**2 * lower == tangent_lower
        assert scale**2 * upper == tangent_upper
    check_exponential_ratio(tangent_lower, tangent_upper)
    print("Passed 1,280 exact spacelike corner checks at five resolutions.")
    print("The critical joint Weyl ratio lies strictly between 3/4 and 4/5.")


if __name__ == "__main__":
    main()
