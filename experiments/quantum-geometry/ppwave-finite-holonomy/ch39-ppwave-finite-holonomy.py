#!/usr/bin/env python3
"""Certify a finite-path holonomy collision using exact rational arithmetic."""

from fractions import Fraction
from math import comb, factorial


WINDOW = (0, 5)
SUPPORT_STARTS = (1, 3)
BUMP_ORDER = 6


def derivative(polynomial):
    return tuple(power * coefficient for power, coefficient in enumerate(polynomial) if power)


def value(polynomial, at):
    result = 0
    for coefficient in reversed(polynomial):
        result = result * at + coefficient
    return result


def integral(polynomial, start, end):
    primitive = (0, *(Fraction(c, power + 1) for power, c in enumerate(polynomial)))
    return value(primitive, end) - value(primitive, start)


def moment(profile, start, end, power):
    """Integrate u**power times the two-band profile over an oriented interval."""
    assert start <= end
    result = Fraction(0)
    for band in SUPPORT_STARTS:
        left = max(start - band, 0)
        right = min(end - band, 1)
        if left >= right:
            continue
        for local_power in range(power + 1):
            weight = comb(power, local_power) * band ** (power - local_power)
            result += weight * integral((0,) * local_power + profile, left, right)
    return result


def l1_bound():
    """Bound the L1 norm using the four Leibniz terms and exact beta integrals."""
    order = BUMP_ORDER
    bound = Fraction(0)
    for left_order in range(4):
        right_order = 3 - left_order
        left_power = order - left_order
        right_power = order - right_order
        coefficient = (
            comb(3, left_order)
            * (factorial(order) // factorial(left_power))
            * (factorial(order) // factorial(right_power))
        )
        beta_integral = Fraction(
            factorial(left_power) * factorial(right_power),
            factorial(left_power + right_power + 1),
        )
        bound += coefficient * beta_integral
    return len(SUPPORT_STARTS) * bound


def exact_norm_squared(polynomial):
    product = [0] * (2 * len(polynomial) - 1)
    for i, coefficient in enumerate(polynomial):
        for j, other in enumerate(polynomial):
            product[i + j] += coefficient * other
    return integral(product, 0, 1)


def main():
    # In local coordinates b(t) = t**6 (1 - t)**6.
    bump = (0,) * BUMP_ORDER + tuple(
        (-1) ** power * comb(BUMP_ORDER, power) for power in range(BUMP_ORDER + 1)
    )
    primitive = derivative(derivative(bump))
    profile = derivative(primitive)
    for polynomial in (primitive, profile, derivative(profile), derivative(derivative(profile))):
        assert value(polynomial, 0) == value(polynomial, 1) == 0

    start, end = WINDOW
    middle = Fraction(5, 2)
    assert all(not (band <= middle <= band + 1) for band in SUPPORT_STARTS)
    assert moment(profile, start, end, 0) == 0
    first_rectangle = moment(profile, start, middle, 0)
    second_rectangle = moment(profile, middle, end, 0)
    curved_path = (
        moment(profile, start, end, 1),
        -moment(profile, start, end, 2),
    )
    assert first_rectangle == second_rectangle == 0
    assert curved_path == (0, 0)

    # The zero global mean and the vanishing primitive at each band boundary
    # give the second-order coefficient -integral(F**2), where F' = f.
    primitive_norm_squared = len(SUPPORT_STARTS) * exact_norm_squared(primitive)
    assert primitive_norm_squared > 0
    profile_l1 = l1_bound()
    volterra_bound = (end - start) * profile_l1
    amplitude = min(
        1 / (4 * volterra_bound),
        primitive_norm_squared / (4 * profile_l1 * volterra_bound**2),
    )
    contraction = amplitude * volterra_bound
    assert 0 < contraction < Fraction(1, 2)

    leading_velocity = -amplitude**2 * primitive_norm_squared
    remainder = amplitude * profile_l1 * contraction**2 / (1 - contraction)
    lower, upper = leading_velocity - remainder, leading_velocity + remainder
    assert lower < upper < 0
    distinguishing_loop = amplitude * moment(profile, start, Fraction(5, 4), 0)
    assert distinguishing_loop == amplitude * value(primitive, Fraction(1, 4))
    assert distinguishing_loop != 0

    print(f"Marked subwindow rectangles [0, 5/2] and [5/2, 5] = {first_rectangle}, {second_rectangle}")
    print(f"Marked polynomial path (u,u^2) against (0,0) = ({curved_path[0]}, {curved_path[1]})")
    print(f"Profile amplitude = {amplitude}, Volterra contraction bound = {contraction}")
    print(f"Certified outgoing velocity interval = [{lower}, {upper}]")
    print(f"Independent rectangle [0, 5/4] along e1 = {distinguishing_loop} along e1")


if __name__ == "__main__":
    main()
