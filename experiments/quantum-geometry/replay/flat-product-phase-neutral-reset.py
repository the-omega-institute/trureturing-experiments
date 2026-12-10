"""Exact likelihood transfer for the fixed nominal 279-copy controller."""

from fractions import Fraction
from hashlib import sha256
from math import comb, lcm, prod
from pathlib import Path
import argparse


SHOTS = 279
TARGET = Fraction(1, 20)
RISK_SCALE = 10**16
OUTPUT_SCALE = 10**15


def nominal_upper(capture):
    lines = capture.read_text().splitlines()
    assert lines.count("294336 nominal signed-score orbits, 8926875 oriented states") == 1
    prefix = f"nominal {SHOTS} floor(1e16 risk) "
    floors = [int(line[len(prefix):]) for line in lines if line.startswith(prefix)]
    assert floors == [496008130212068]
    return Fraction(floors[0] + 1, RISK_SCALE)


def endpoints(radius, rectangles, live, designated):
    active = Fraction(2 * rectangles, 5)
    raw_charge = active if designated else active * max(active, 1 - active)
    reset = min(Fraction(1), radius / raw_charge)
    hit = Fraction(4 * live, 25)
    return 1 - reset, 1 + reset * hit / (1 - hit)


def dominating_law(radius, designated):
    single = endpoints(radius, 1, 1, designated)
    shared = endpoints(radius, 2, 2, designated)
    if designated:
        ratios = (single[0], Fraction(1), shared[1])
        weights = (4, 4, 17)
        assert (4 + 17 * ratios[2]) / 21 == single[1]
        assert (ratios[0] + 1) / 2 == shared[0]
    else:
        ratios = single
        weights = (4, 21)
        assert single[0] <= shared[0] <= shared[1] <= single[1]
    assert sum(w * ratio for w, ratio in zip(weights, ratios)) == 25
    for rectangles in (1, 2):
        full_low, full_high = endpoints(radius, rectangles, rectangles, designated)
        for live in range(rectangles + 1):
            low, high = endpoints(radius, rectangles, live, designated)
            assert full_low <= low <= 1 <= high <= full_high
    return weights, ratios


def call_bound(risk, weights, ratios, cutoff_counts):
    den = lcm(*(ratio.denominator for ratio in ratios))
    bases = tuple(int(ratio * den) for ratio in ratios)
    assert sum(weights) == 25 and min(bases) > 0 and sum(cutoff_counts) == SHOTS
    cutoff = prod(base**count for base, count in zip(bases, cutoff_counts))
    ratio_powers = [[base**i for i in range(SHOTS + 1)] for base in bases]
    mass_powers = [[weight**i for i in range(SHOTS + 1)] for weight in weights]
    total_mass = strict_tail = tie_mass = call = 0
    types = [0, 0, 0]  # below, equal to, and above the cutoff
    for first in range(SHOTS + 1):
        remaining = SHOTS - first
        first_mult = comb(SHOTS, first)
        for second in range(remaining + 1) if len(weights) == 3 else (remaining,):
            counts = (first, second, remaining - second)[:len(weights)]
            mass = first_mult * comb(remaining, second)
            mass *= prod(powers[count] for powers, count in zip(mass_powers, counts))
            total_mass += mass
            ratio = prod(powers[count] for powers, count in zip(ratio_powers, counts))
            if ratio < cutoff:
                types[0] += 1
            elif ratio == cutoff:
                types[1] += 1
                tie_mass += mass
            else:
                types[2] += 1
                strict_tail += mass
                call += mass * (ratio - cutoff)
    assert total_mass == 25**SHOTS
    tail = Fraction(strict_tail, total_mass)
    tie = Fraction(tie_mass, total_mass)
    assert tail < risk < tail + tie
    bound = (risk * cutoff + Fraction(call, total_mass)) / den**SHOTS
    return bound, tail, tie, types


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture", type=Path, help="output from the nominal --r68-279 replay")
    args = parser.parse_args()
    risk = nominal_upper(args.capture)
    for designated, grid, cutoff, expected in (
        (False, 1322211, (35, 244), (49999999803365, 50000000106283)),
        (True, 2154603, (35, 44, 200), (49999999867342, 50000000053231)),
    ):
        for offset, expected_floor in enumerate(expected):
            radius = Fraction(grid + offset, 10**10)
            weights, ratios = dominating_law(radius, designated)
            bound, tail, tie, types = call_bound(risk, weights, ratios, cutoff)
            margin = TARGET - bound
            assert (margin > 0) == (offset == 0) and margin != 0
            assert expected_floor < bound * OUTPUT_SCALE < expected_floor + 1
            print(f"radius={radius} weights={weights} ratios={ratios} types={types}")
            print(f"floor(1e15 tail)={tail * OUTPUT_SCALE // 1} "
                  f"floor(1e15 tie)={tie * OUTPUT_SCALE // 1} "
                  f"floor(1e15 bound)={bound * OUTPUT_SCALE // 1} "
                  f"floor(1e15 margin)={margin * OUTPUT_SCALE // 1}")
            for name, value in (("bound", bound), ("margin", margin)):
                print(f"{name} sha256={sha256(str(value).encode()).hexdigest()}")


if __name__ == "__main__":
    main()
