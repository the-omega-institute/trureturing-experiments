"""Replay monotone height transport using the nine-prime blind arithmetic."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import json

from flint import acb, arb, ctx


LOW = 10


def smooth_count(t, pi):
    angle = acb(arb(1) / 4, t / 2).lgamma().imag - t * pi.log() / 2
    return 1 + angle / pi


def midpoint_cell(index, top, scale, pi):
    """Find neighboring dyadic endpoints around the rising-branch midpoint."""
    target = arb(index) - arb(1) / 2
    low, high = LOW * scale, top * scale
    while high - low > 1:
        middle = (low + high) // 2
        residue = smooth_count(arb(middle) / scale, pi) - target
        if residue < 0:
            low = middle
        elif residue > 0:
            high = middle
        else:
            raise ArithmeticError(f"Midpoint sign unresolved for {index} at {middle}/{scale}")
    return low, high


def transport(actual, smooth, left, right):
    """Integrate the two prefix counts using integer event coordinates."""
    assert left < right and len(actual) == len(smooth)
    assert actual == sorted(actual) and smooth == sorted(smooth)
    events = Counter(actual)
    events.subtract(smooth)
    difference = bisect_right(actual, left) - bisect_right(smooth, left)
    area = 0
    previous = left
    for position in sorted(t for t in events if left < t < right):
        area += abs(difference) * (position - previous)
        difference += events[position]
        previous = position
    area += abs(difference) * (right - previous)

    def clip(height):
        return min(right, max(left, height))

    distance = sum(abs(clip(a) - clip(b)) for a, b in zip(actual, smooth, strict=True))
    assert area == distance
    return area


def replay():
    arithmetic = run_path(str(Path(__file__).with_name("ch39-first36-nine-primes-to-wilson.py")))
    top, scale = arithmetic["T"], arithmetic["SCALE"]
    hardy_em, count_em = arithmetic["HARDY_EM"], arithmetic["COUNT_EM"]
    euler_maclaurin = arithmetic["EulerMaclaurin"]
    ctx.prec, ctx.threads = 160, 1
    pi = arb.pi()
    degree = 2 * max(hardy_em[1], count_em[1], arithmetic["STIRLING_ORDER"])
    bernoulli = arithmetic["bernoulli_numbers"](degree)
    _, _, fine, bisections = arithmetic["scan_and_refine"](
        euler_maclaurin(*hardy_em, bernoulli), bernoulli, pi
    )
    total = arithmetic["count_at_top"](euler_maclaurin(*count_em, bernoulli), bernoulli, pi)
    count = total["count"]
    assert len(fine) == count == 36
    actual_cells = [(left[0], right[0]) for left, right in fine]
    assert all(LOW * scale < left < right < top * scale for left, right in actual_cells)

    # Re digamma on Re z = 1/4 increases with Im z > 0 term by term.
    assert acb(arb(1) / 4, arb(LOW) / 2).digamma().real > pi.log()
    assert abs(smooth_count(arb(LOW), pi)) < arb(1) / 2
    assert abs(smooth_count(arb(top), pi) - count) < arb(1) / 2  # Brackets every target.
    smooth_cells = [midpoint_cell(n, top, scale, pi) for n in range(1, count + 1)]
    assert all(a[1] < b[0] for a, b in zip(smooth_cells, smooth_cells[1:]))

    denominator = 2 * scale
    actual = [left + right for left, right in actual_cells]
    smooth = [left + right for left, right in smooth_cells]
    # Slice inside a triple jump as well as through both window boundaries.
    assert transport([1, 3, 3, 3, 8], [0, 2, 4, 5, 9], 2, 6) == 4
    assert transport([1, 3, 3], [0, 2, 4], 2, 6) == 2
    windows = []
    for lower, upper in ((Fraction(LOW), Fraction(top)), (Fraction(57, 4), Fraction(915, 8))):
        left, right = lower * denominator, upper * denominator
        assert left.denominator == right.denominator == 1
        left, right = left.numerator, right.numerator
        assert all(not 2 * a < end < 2 * b for end in (left, right)
                   for a, b in (*actual_cells, *smooth_cells))
        area = transport(actual, smooth, left, right)
        windows.append({
            "window": [str(lower), str(upper)],
            "counts_at_ends": [[bisect_right(row, end) for row in (actual, smooth)]
                               for end in (left, right)],
            "integral_and_sum_numerator": area,
            "denominator": denominator,
            "true_integral_absolute_error": str(Fraction(count, scale)),
            "mean_displacement": (arb(area) / (count * denominator)).str(16),
            "true_mean_absolute_error": str(Fraction(1, scale)),
        })
    assert windows[0]["counts_at_ends"] == [[0, 0], [36, 36]]
    assert windows[1]["counts_at_ends"] == [[1, 0], [36, 35]]
    return {
        "primes": arithmetic["PRIMES"],
        "strip_count": count,
        "bisection_evaluations": bisections,
        "height_cell_denominator": scale,
        "actual_cells": actual_cells,
        "smooth_cells": smooth_cells,
        "windows": windows,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Replay requires Python assertions.")
    print(json.dumps(replay(), allow_nan=False))
