#!/usr/bin/env python3
"""Certify the least first-clock margin on a finite rational Wilson lattice."""

import argparse
import json
from fractions import Fraction
from math import ceil, floor, isqrt, lcm
from pathlib import Path
from runpy import run_path


SCALE = 2**80
DEFAULT_PHASES = ("0", "1/2", "1/6", "5/6", "2/5")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def outward(lower, upper, scale):
    return Fraction(floor(lower * scale), scale), Fraction(ceil(upper * scale), scale)


def clock_rates():
    # Reuse the integer-square-root and alternating-series angle enclosures.
    previous = run_path(str(Path(__file__).with_name("ch39-effective-zero-switch-threshold.py")))
    theta = previous["theta_bounds"]
    lo_244, hi_244 = theta(244)
    lo_724, hi_724 = theta(724)
    lo_804, hi_804 = theta(804)
    pi_lo, pi_hi = previous["pi_bounds"]()
    first_lo, first_hi = lo_724 - hi_244, hi_724 - lo_244
    diff_lo, diff_hi = lo_804 - hi_724, hi_804 - lo_724
    require(0 < diff_lo <= diff_hi < Fraction(1, 16) and 0 < first_lo <= first_hi,
            "the angle bounds fail to certify the two clock signs or the norm bound")
    first = outward(first_lo / (2 * pi_hi), first_hi / (2 * pi_lo), SCALE)
    diff = outward(diff_lo / (2 * pi_hi), diff_hi / (2 * pi_lo), SCALE)
    ratio = outward(first_lo / diff_hi, first_hi / diff_lo, SCALE)
    return first, diff, ratio


def check_phase_data():
    chords = (244, 724, 804)
    real_numerators = (745, 505, 465)
    square_parts = (2, 14, 6)
    square_classes = (49166, 2534, 14874)
    private_primes = (61, 181, 67)
    for chord, real, square, part, prime in zip(
        chords, real_numerators, square_parts, square_classes, private_primes, strict=True
    ):
        require(real == 867 - chord // 2 and chord % 2 == 0, "wrong shell cosine")
        require((867**2 - real**2) == square**2 * part, "wrong shell sine")
        require(2 * real % 867 != 0, "a shell trace is integral")
        require(all(prime % d for d in range(2, isqrt(prime) + 1)), "composite witness")
        require(part % prime == 0 and part % prime**2 != 0, "wrong prime valuation")
        require(sum(other % prime == 0 for other in square_classes) == 1,
                "the prime witness is shared")


def floor_sum(count, modulus, step, offset):
    """Sum floor((step*j + offset)/modulus) for 0 <= j < count."""
    total = 0
    while True:
        whole_step, step = divmod(step, modulus)
        whole_offset, offset = divmod(offset, modulus)
        total += count * (count - 1) // 2 * whole_step + count * whole_offset
        next_count, next_offset = divmod(step * count + offset, modulus)
        if next_count == 0:
            return total
        count, modulus, step, offset = next_count, step, modulus, next_offset


def minimum_on_lattice(height, denominator, start, stride, speed, ratio):
    speed_lo, speed_hi = speed
    ratio_lo, ratio_hi = ratio
    m_max = floor(denominator * speed_lo * height)
    require(m_max == floor(denominator * speed_hi * height),
            f"height cutoff is unresolved at T={height}, q={denominator}")
    size = (m_max - start) // stride + 1
    if size <= 0:
        return None

    # Use exact residues at the lower endpoint for 2*u = 2*ratio*m/q.
    base = 2 * ratio_lo / denominator
    modulus = base.denominator
    step = base.numerator * stride % modulus
    offset = base.numerator * start % modulus

    def count_near_integer(length, radius):
        if 2 * radius + 1 >= modulus:
            return length
        # floor(z/M) - floor((z-L)/M) is the indicator for z mod M < L.
        return (length - floor_sum(length, modulus, step, offset - radius - 1)
                + floor_sum(length, modulus, step, offset - modulus + radius))

    low, high = 0, modulus // 2
    while low < high:
        mid = (low + high) // 2
        if count_near_integer(size, mid):
            high = mid
        else:
            low = mid + 1
    best = low

    # The distance to the half-integer grid is 1-Lipschitz.
    last = start + stride * (size - 1)
    error = (ratio_hi - ratio_lo) * Fraction(last, denominator)
    separation_radius = best + floor(4 * modulus * error)
    require(count_near_integer(size, separation_radius) == 1,
            f"minimum is unresolved at T={height}, q={denominator}, start={start}")

    low, high = 1, size
    while low < high:
        mid = (low + high) // 2
        if count_near_integer(mid, best):
            high = mid
        else:
            low = mid + 1
    m = start + stride * (low - 1)
    lift = Fraction(m, denominator)
    first_lo, first_hi = ratio_lo * lift, ratio_hi * lift
    nearest = floor(2 * first_lo + Fraction(1, 2))
    require(nearest == floor(2 * first_hi + Fraction(1, 2)),
            "nearest half-integer is unresolved")
    distances = sorted((abs(first_lo - Fraction(nearest, 2)),
                        abs(first_hi - Fraction(nearest, 2))))
    require((first_lo - Fraction(nearest, 2)) * (first_hi - Fraction(nearest, 2)) > 0,
            "winning interval intersects the half-integer grid")
    return {
        "count": size,
        "lift": lift,
        "height": (lift / speed_hi, lift / speed_lo),
        "nearest_index": nearest,
        "margin": distances,
    }


def denominator_cap(height, cap, speed, ratio):
    # Every rational lift occurs in some q-grid. Drop duplicate winners that
    # are written with different denominators before comparing the enclosures.
    candidates = {}
    for q in range(1, cap + 1):
        row = minimum_on_lattice(height, q, 1, 1, speed, ratio)
        if row is not None:
            candidates[row["lift"]] = row
    if not candidates:
        return None
    rows = sorted(candidates.values(), key=lambda row: row["margin"][0])
    winner = rows[0]
    require(all(winner["margin"][1] < row["margin"][0] for row in rows[1:]),
            f"denominator-cap minimum is unresolved at T={height}, Q={cap}")
    return {key: value for key, value in winner.items() if key != "count"}


def decimal_grid(value, places=18):
    scale = 10**places
    lo, hi = outward(*value, scale)
    return [floor(lo * scale), ceil(hi * scale)]


def public_result(row):
    if row is None:
        return None
    lower = row["margin"][0]
    theta_lower = max(Fraction(124, 125) * lower,
                      Fraction(31, 20) * min(lower, Fraction(1, 100)))
    report = {
        "abs_d_lift": str(row["lift"]),
        "height_box_1e-18": decimal_grid(row["height"]),
        "nearest_half_integer_index": row["nearest_index"],
        "margin_box_1e-18": decimal_grid(row["margin"]),
        "theta_lower_1e-18": floor(theta_lower * 10**18),
    }
    if "count" in row:
        report["count"] = row["count"]
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", action="append", type=Fraction, metavar="T")
    parser.add_argument("--phase", action="append", type=Fraction, metavar="P/Q")
    parser.add_argument("--max-denominator", type=int, default=6, metavar="Q")
    args = parser.parse_args()
    heights = args.height or [10**4, 10**6, 10**8]
    phases = [phase % 1 for phase in (args.phase or list(map(Fraction, DEFAULT_PHASES)))]
    if any(height <= 0 for height in heights) or args.max_denominator <= 0:
        parser.error("height and maximum denominator must be positive")
    check_phase_data()
    first, diff, ratio = clock_rates()
    results = []
    for height in heights:
        fixed = {}
        for phase in phases:
            q = phase.denominator
            # d is negative. Start at the first strictly positive lift of -d.
            start = (-phase.numerator - 1) % q + 1
            fixed[str(phase)] = public_result(minimum_on_lattice(height, q, start, q, diff, ratio))
        results.append({
            "max_height": str(height),
            "fixed_phases": fixed,
            "denominator_cap": args.max_denominator,
            "all_phases_up_to_cap": public_result(
                denominator_cap(height, args.max_denominator, diff, ratio)
            ),
        })
    print(json.dumps({
        "first_speed_box": [str(endpoint) for endpoint in first],
        "abs_difference_speed_box": [str(endpoint) for endpoint in diff],
        "ratio_box": [str(endpoint) for endpoint in ratio],
        "lattices": results,
    }, indent=2))


if __name__ == "__main__":
    main()
