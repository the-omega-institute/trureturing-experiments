"""用有理数复算有序交叉、闭窗端点和中点取整恒等式。"""

from bisect import bisect_left, bisect_right
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import floor


def audit_crossings(actual, smooth, left, right):
    selected = [(a, g) for a, g in zip(actual, smooth) if left <= g <= right]
    actual_band = [a for a, _ in selected]
    smooth_band = [g for _, g in selected]
    knots = sorted(set(actual_band + smooth_band + [left, right]))
    signed_linear = 0
    frozen_linear = 0
    squared = 0
    clipped_linear = 0
    directions = set()
    for lo, hi in zip(knots, knots[1:]):
        count_a = bisect_right(actual_band, lo)
        count_b = bisect_right(smooth_band, lo)
        count_difference = count_b - count_a
        directions.add((count_difference > 0) - (count_difference < 0))
        integral = (hi**2 - lo**2) / 2
        signed_linear += count_difference * integral
        if left <= lo < hi <= right:
            clipped_linear += count_difference * integral
        first, last = sorted((count_a, count_b))
        for g in smooth_band[first:last]:
            direction = 1 if count_difference > 0 else -1
            frozen_linear += direction * g * (hi - lo)
            squared += abs((hi - g)**2 - (lo - g)**2)

    assert signed_linear == sum((a**2 - g**2) / 2 for a, g in selected)
    assert frozen_linear == sum((a - g) * g for a, g in selected)
    assert squared == sum((a - g)**2 for a, g in selected)
    assert frozen_linear - signed_linear == -squared / 2
    clipped_direct = 0
    for a, g in selected:
        lo = max(left, min(a, g))
        hi = min(right, max(a, g))
        if lo < hi:
            direction = 1 if a > g else -1
            clipped_direct += direction * (hi**2 - lo**2) / 2
    assert clipped_linear == clipped_direct
    return directions


def audit_rounding(actual, smooth, left, right):
    # M(t)=t and P(t)=t. Grid knots isolate each jump of A and B.
    knots = sorted({left, right} | {x for x in actual + smooth if left < x < right})
    stieltjes_remainder = 0
    rounding_integral = 0
    primitive_integral = 0
    for lo, hi in zip(knots, knots[1:]):
        t = (lo + hi) / 2
        count_a = bisect_right(actual, t)
        count_b = bisect_right(smooth, t)
        assert count_b == floor(t + Fraction(1, 2))
        s = count_a - t
        q = t - count_b
        first, last = sorted((count_a, count_b))
        assert 2 * sum(abs(t - g) for g in smooth[first:last]) == s**2 - q**2

        # Integrate (B-t)(t^2)' and (t-B)t independently.
        square_change = hi**2 - lo**2
        cube_change = hi**3 - lo**3
        stieltjes_remainder += count_b * square_change - 2 * cube_change / 3
        rounding_integral += cube_change / 3 - count_b * square_change / 2
        primitive_integral += ((hi - count_b)**3 - (lo - count_b)**3) / 6

    left_count = bisect_left(smooth, left)
    right_count = bisect_right(smooth, right)
    smooth_sum = sum(g**2 for g in smooth if left <= g <= right)
    left_boundary = (left_count - left) * left**2
    right_boundary = (right_count - right) * right**2
    assert smooth_sum - (right**3 - left**3) / 3 == (
        right_boundary - left_boundary - stieltjes_remainder
    )
    assert rounding_integral == (
        right * rounding_primitive(right) - left * rounding_primitive(left)
        - primitive_integral
    )


def rounding_primitive(t):
    q = t - floor(t + Fraction(1, 2))
    return q**2 / 2


def main():
    if not __debug__:
        raise SystemExit("请去掉 -O 以启用精确等式断言。")
    smooth = [Fraction(n, 2) for n in (1, 3, 5, 7, 9)]
    grid = [Fraction(n, 2) for n in (0, 1, 2, 4, 5, 8, 10)]
    windows = [(grid[0], grid[-1]), (smooth[0], smooth[2]), (grid[2], smooth[4])]
    case_count = 0
    window_count = 0
    directions = set()
    for sample in combinations_with_replacement(grid, len(smooth)):
        actual = list(sample)
        case_count += 1
        for left, right in windows:
            directions.update(audit_crossings(actual, smooth, left, right))
            audit_rounding(actual, smooth, left, right)
            window_count += 1
    assert directions == {-1, 0, 1}
    print(json.dumps({
        "actual_lists": case_count,
        "closed_windows": window_count,
        "crossing_directions": sorted(directions),
        "exact_arithmetic": True,
        "actual_zero_catalog_reads": 0,
    }, sort_keys=True))


if __name__ == "__main__":
    main()
