#!/usr/bin/env python3
"""Check the translated radial weight and joint logarithmic comparison."""

from math import atan, exp


def check_translated_weight():
    # Radial integral of (1+q²)^(-1) over a ball, with the angular factor removed.
    for radius in (1, 4, 16, 64):
        # Translation by at most radius/2 lies inside the radius-3R/2 ball.
        outer_radius = 1.5 * radius
        centered = radius - atan(radius)
        outer = outer_radius - atan(outer_radius)
        assert 0 < centered <= outer < 1.5 * radius
    print("Containing-ball radial bound verified.")


def check_joint_budget():
    ratios = []
    for log_time in (12, 24, 48, 96):
        total_budget = log_time / 2
        # Use a varying split of one permitted time-bandwidth budget.
        length = log_time**0.5 / 2
        momentum = total_budget / length - 1
        assert length >= 1 and momentum >= 0
        error = exp(-2 * log_time) * (1 + length)**3 * (1 + momentum)**5
        gap = exp(-2 * total_budget)
        ratio = error / gap
        assert ratio <= 8 * total_budget**5 * exp(-log_time)
        ratios.append(ratio)
        print(f"log time {log_time:2d}, error bound / model gap {ratio:.9g}")
    assert all(right < left for left, right in zip(ratios, ratios[1:]))
    assert ratios[-1] < 1e-30


if __name__ == "__main__":
    check_translated_weight()
    check_joint_budget()
