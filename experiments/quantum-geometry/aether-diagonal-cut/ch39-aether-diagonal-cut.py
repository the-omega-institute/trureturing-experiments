from fractions import Fraction as Q
from math import isqrt, sqrt


MAX_LIGHT_MOMENTUM = Q(201, 100)
LIGHT_CONVEX_RADIUS = Q(4, 3)
LIGHT_OUTER_SPLIT = Q(8, 5)
GAP_REST = Q(639, 100)
PRECISION = 10**12


def gap_lower(offset):
    positive = offset**2 + 36
    return Q(isqrt(positive.numerator * PRECISION**2 // positive.denominator), PRECISION)


def light_velocity_upper_squared(radius):
    offset = radius**2 - Q(13, 16)
    lower = gap_lower(offset)
    upper = lower + 1 / Q(PRECISION)
    gradient_upper = Q(1, 2) - offset / (4 * (lower if offset < 0 else upper))
    eigenvalue_lower = Q(5, 2) + offset / 2 - upper / 4
    return radius**2 * gradient_upper**2 / eigenvalue_lower


def light_velocity_lower_squared(left, right):
    # The light gradient decreases and the energy increases with radius.
    offset = right**2 - Q(13, 16)
    lower = gap_lower(offset)
    gradient_lower = Q(1, 2) - offset / (4 * lower)
    eigenvalue_upper = Q(5, 2) + offset / 2 - lower / 4
    assert offset >= 0 and gradient_lower > 0
    return left**2 * gradient_lower**2 / eigenvalue_upper


def certify_light_symmetric_split():
    # At r <= 4/3, use D >= 6 and -13/16 <= t <= r_max² - 13/16
    # in the exact light curvature numerator.
    radius2 = LIGHT_CONVEX_RADIUS**2
    offset_upper = radius2 - Q(13, 16)
    gradient_lower = Q(1, 2) - offset_upper / 24
    mass_lower = Q(67, 32) - (36 + Q(13, 16)**2) / 24
    eigenvalue_upper = 1 + offset_upper / 2
    assert gradient_lower * mass_lower > 2 * radius2 * eigenvalue_upper / 24

    # In each remaining interval for q, compare E_L'(q) with the maximum
    # speed of p <= 2.01 - q. These p lie in the convex region.
    for left, right in (
        (LIGHT_CONVEX_RADIUS, LIGHT_OUTER_SPLIT),
        (LIGHT_OUTER_SPLIT, MAX_LIGHT_MOMENTUM),
    ):
        smaller_radius = MAX_LIGHT_MOMENTUM - left
        assert 0 <= smaller_radius < LIGHT_CONVEX_RADIUS
        assert light_velocity_lower_squared(left, right) > light_velocity_upper_squared(smaller_radius)


def delta_at_equal_split(momentum, heavy):
    # Scaled tensor square minus the square of twice the pair energy is
    # 2t - A minus D for heavy, and 2t - A plus D for light.
    offset = (momentum / 2)**2 - Q(13, 16)
    affine = 2 * offset - GAP_REST
    radical_square = offset**2 + 36
    if heavy:
        assert affine > 0
        return affine**2 - radical_square
    assert affine < 0
    return radical_square - affine**2


def main():
    certify_light_symmetric_split()
    assert delta_at_equal_split(Q(2), False) < 0
    assert delta_at_equal_split(MAX_LIGHT_MOMENTUM, False) > 0
    assert delta_at_equal_split(Q(151, 25), True) < 0
    assert delta_at_equal_split(Q(121, 20), True) > 0
    a = float(GAP_REST)
    discriminant = sqrt(a * a + 108)
    threshold_light, threshold_heavy = (
        2 * sqrt(13 / 16 + (2 * a + sign * discriminant) / 3) for sign in (-1, 1)
    )
    print("Certified 2.00 < K_LL < 2.01 < K_HL and 6.04 < K_HH < 6.05.")
    print(f"K_LL = {threshold_light:.10f}, K_HH = {threshold_heavy:.10f}.")


if __name__ == "__main__":
    main()
