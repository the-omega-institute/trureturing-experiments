#!/usr/bin/env python3
"""Replay the segment coefficient and bridge degree bounds with exact fractions."""

from fractions import Fraction
from itertools import product


def segment_average(time, source, expansion):
    # Independently integrate (1+h*(source+(time-source)*u))**2 over u in [0,1].
    left_value = 1 + expansion * source
    increment = expansion * (time - source)
    return left_value**2 + left_value * increment + increment**2 / 3


def compressed_segment(time, source, expansion, mass_log):
    target_scale = 1 + expansion * time
    source_scale = 1 + expansion * source
    average = segment_average(time, source, expansion)
    derivative_target = expansion * (2 * target_scale + source_scale) / 3
    derivative_source = expansion * (target_scale + 2 * source_scale) / 3
    target_rate = expansion / target_scale
    source_rate = expansion / source_scale
    return mass_log * (
        expansion**2 / 3 - source_rate * derivative_target
        - target_rate * derivative_source + target_rate * source_rate * average
    )


def check_mixed_derivative():
    expansion = Fraction(1, 8)
    mass_log = Fraction(-9, 5)
    expected = Fraction(2, 3) * mass_log * expansion**4
    errors = []
    for denominator in (8, 16, 32):
        step = Fraction(1, denominator)
        numerator = sum(
            left_sign * right_sign * compressed_segment(
                left_sign * step, right_sign * step, expansion, mass_log
            )
            for left_sign, right_sign in product((-1, 1), repeat=2)
        )
        finite_difference = numerator / (4 * step**2)
        # This correction follows from the exact centered difference of reciprocals.
        assert finite_difference * (1 - (expansion * step)**2) == expected
        assert finite_difference < 0
        errors.append(abs(finite_difference - expected))
    assert errors[2] < errors[1] < errors[0]
    print(f"Mixed diagonal coefficient: {expected}, sign negative")


def check_bridge_derivative_count():
    for order in range(2, 5):
        for bridge_degree in range(2, order + 1, 2):
            endpoint_degree = order - bridge_degree
            for target_derivatives, source_derivatives in product(range(3), repeat=2):
                derivative_order = target_derivatives + source_derivatives
                if derivative_order <= endpoint_degree:
                    # Choosing 0, 1 or 2 derivatives costs h², h or 1 in that slot.
                    total_order = order + 4 - derivative_order
                    assert total_order >= 6
    print("Gaussian fluctuation terms cannot contribute at degree four.")


if __name__ == "__main__":
    check_mixed_derivative()
    check_bridge_derivative_count()
