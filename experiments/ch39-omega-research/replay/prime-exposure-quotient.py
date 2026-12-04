#!/usr/bin/env python3
"""Replay three exact certificates for the seven nonzero three-tick words.

Run with Python 3.9 or later. All comparisons use rational arithmetic.
The first two certificates sample rational residue masses. The third
certifies the continuous scalar budget at the fixed (1/5, 0, 4/5) masses.
"""

from fractions import Fraction
from itertools import combinations, permutations, product


WORD_WEIGHT_SOURCE = "https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7352657059"
LABELLED_FIRST_SOURCE = "https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7353254170"
SCALAR_BUDGET_SOURCE = "https://github.com/the-omega-institute/trureturing-books/issues/4069#issuecomment-7353486489"

WORD_WEIGHT_MAX_DENOMINATOR = 12
LABELLED_FIRST_MAX_DENOMINATOR = 18
WORDS = tuple(word for word in product((0, 1), repeat=3) if any(word))
INDICES = range(3)
CYCLIC_SHIFTS = tuple(tuple((i + rotation) % 3 for i in INDICES) for rotation in INDICES)
ALL_PERMUTATIONS = tuple(permutations(INDICES))
LABELLED_FIRST_ORDERS = ((0, 1, 2), (0, 2, 1))
WORD_WEIGHT_CALIBRATION = (Fraction(1, 3), Fraction(0), Fraction(2, 3))
LABELLED_FIRST_CALIBRATION = (Fraction(1, 5), Fraction(0), Fraction(4, 5))

# Each entry gives (right endpoint, intercept, slope) for the critical
# readback radius. The upper endpoint 1/10 gives collision at zero readback.
SCALAR_SEGMENTS = (
    (Fraction(1, 20), Fraction(1, 20), Fraction(-1, 2)),
    (Fraction(2, 25), Fraction(1, 30), Fraction(-1, 6)),
    (Fraction(1, 10), Fraction(1, 10), Fraction(-1)),
)
FIRST_SCALAR_ORDER = ("001", "101", "011", "111", "100", "010", "110")
SECOND_SCALAR_ORDER = ("001", "101", "011", "100", "010", "110", "111")


def check_equal(actual, expected, context):
    if actual != expected:
        raise AssertionError(f"{context}: expected {expected}, got {actual}")


def residue_mass_grid(max_denominator):
    """Yield every numerator triple with the given sum, retaining repetitions."""
    for denominator in range(1, max_denominator + 1):
        for first in range(denominator + 1):
            for second in range(denominator - first + 1):
                third = denominator - first - second
                yield tuple(Fraction(n, denominator) for n in (first, second, third))


def ideal_exposure(weights, word):
    """Form the three labelled starts R_j before permuting any report."""
    return tuple(sum(weights[i] * word[(j + i) % 3] for i in INDICES) for j in INDICES)


def quotient_distance(left, right, allowed_orders):
    """Minimize the supremum norm over relative permutations and a common shift."""
    oscillations = []
    for order in allowed_orders:
        differences = [left[i] - right[j] for i, j in enumerate(order)]
        oscillations.append(max(differences) - min(differences))
    return min(oscillations) / 2


def word_weight_radius(weights, allowed_orders):
    reports = [(sum(word), ideal_exposure(weights, word)) for word in WORDS]
    return min(
        quotient_distance(left, right, allowed_orders) / 2
        for (left_weight, left), (right_weight, right) in combinations(reports, 2)
        if left_weight != right_weight
    )


def verify_word_weight_radii():
    count = 0
    for weights in residue_mass_grid(WORD_WEIGHT_MAX_DENOMINATOR):
        minimum, median, maximum = sorted(weights)
        check_equal(
            word_weight_radius(weights, CYCLIC_SHIFTS),
            (maximum - minimum) / 4,
            f"cyclic radius at {weights}",
        )
        check_equal(
            word_weight_radius(weights, ALL_PERMUTATIONS),
            abs(1 - 3 * median) / 4,
            f"unordered radius at {weights}",
        )
        count += 1

    weights = WORD_WEIGHT_CALIBRATION
    check_equal(word_weight_radius(weights, CYCLIC_SHIFTS), Fraction(1, 6), "cyclic calibration")
    check_equal(word_weight_radius(weights, ALL_PERMUTATIONS), 0, "unordered calibration")
    print(f"Word weight: denominators 1–{WORD_WEIGHT_MAX_DENOMINATOR}, {count} triples")
    print("  calibration (1/3, 0, 2/3): cyclic radius 1/6, unordered radius 0")


def verify_labelled_first_radius():
    count = 0
    optimum = Fraction(1, 10)
    optimum_masses = sorted(LABELLED_FIRST_CALIBRATION)
    for weights in residue_mass_grid(LABELLED_FIRST_MAX_DENOMINATOR):
        minimum, median, maximum = sorted(weights)
        small_gap, large_gap = sorted((median - minimum, maximum - median))
        reports = [ideal_exposure(weights, word) for word in WORDS]
        radius = min(
            quotient_distance(left, right, LABELLED_FIRST_ORDERS) / 2
            for left, right in combinations(reports, 2)
        )
        check_equal(radius, min(2 * small_gap, large_gap - small_gap) / 4, f"radius at {weights}")
        check_equal(min(radius, optimum), radius, f"upper bound at {weights}")
        check_equal(radius == optimum, sorted(weights) == optimum_masses, f"equality at {weights}")
        count += 1

    print(f"Labelled first: denominators 1–{LABELLED_FIRST_MAX_DENOMINATOR}, {count} triples")
    print("  maximum radius 1/10, exactly at permutations of (0, 1/5, 4/5) on the grid")


def order_distance_profile(order, distances):
    """For each rank separation, retain the smallest quotient distance."""
    return tuple(
        min(distances[order[i], order[i + step]] for i in range(len(order) - step))
        for step in range(1, len(order))
    )


def nondominated_order_profiles(distances, labels):
    # Reversing the scalar order leaves the profile unchanged. A profile
    # with all distances at least as large gives at least as much budget.
    profiles = set()
    orders_checked = 0
    for order in permutations(labels):
        if order[0] < order[-1]:
            profiles.add(order_distance_profile(order, distances))
            orders_checked += 1

    frontier = [
        profile
        for profile in sorted(profiles)
        if not any(
            other != profile and all(y >= x for x, y in zip(profile, other))
            for other in profiles
        )
    ]
    return frontier, orders_checked


def scalar_budget(profile, exposure_error):
    return min(
        (distance - 2 * exposure_error) / (2 * step)
        for step, distance in enumerate(profile, start=1)
    )


def line_intersection_endpoints(profiles):
    """Partition the domain wherever any two candidate affine lines cross."""
    lines = {
        (distance / (2 * step), Fraction(-1, step))
        for profile in profiles
        for step, distance in enumerate(profile, start=1)
    }
    endpoints = {Fraction(0)}
    for endpoint, intercept, slope in SCALAR_SEGMENTS:
        endpoints.add(endpoint)
        lines.add((intercept, slope))

    upper_endpoint = SCALAR_SEGMENTS[-1][0]
    for (intercept, slope), (other_intercept, other_slope) in combinations(lines, 2):
        if slope != other_slope:
            crossing = (other_intercept - intercept) / (slope - other_slope)
            if 0 < crossing < upper_endpoint:
                endpoints.add(crossing)
    return sorted(endpoints)


def verify_scalar_boundary(reports):
    left = reports["001"]
    right = tuple(reports["101"][i] - Fraction(2, 5) for i in LABELLED_FIRST_ORDERS[1])
    midpoint = tuple((x + y) / 2 for x, y in zip(left, right))
    check_equal(midpoint, (Fraction(7, 10), Fraction(-1, 10), Fraction(3, 10)), "common report")
    for report in (left, right):
        error = max(abs(x - y) for x, y in zip(report, midpoint))
        check_equal(error, Fraction(1, 10), "exposure error at the common report")

    # The linear readout A/4 has coefficient l1 norm 1. Independent
    # exposure errors attain both ends of its interval of radius e.
    values = sorted((2 * first - second - third) / 4 for first, second, third in reports.values())
    linear_gap = min(right - left for left, right in zip(values, values[1:]))
    check_equal(linear_gap, Fraction(1, 10), "minimum nominal gap of A/4")
    print("  e >= 1/10: 001 and 101 share (7/10, -1/10, 3/10) before encoding")
    print("  A/4: nominal minimum gap 1/10, so separation requires e + b_read < 1/20")


def verify_scalar_readback_budget():
    reports = {
        "".join(map(str, word)): ideal_exposure(LABELLED_FIRST_CALIBRATION, word)
        for word in WORDS
    }
    distances = {
        (left, right): quotient_distance(reports[left], reports[right], LABELLED_FIRST_ORDERS)
        for left in reports
        for right in reports
        if left != right
    }
    check_equal(min(distances.values()), Fraction(1, 5), "minimum quotient distance")
    frontier, orders_checked = nondominated_order_profiles(distances, reports)
    witness_profiles = [
        order_distance_profile(order, distances)
        for order in (FIRST_SCALAR_ORDER, SECOND_SCALAR_ORDER)
    ]
    endpoints = line_intersection_endpoints(frontier + witness_profiles)
    check_equal(orders_checked, 2520, "orders up to reversal")
    check_equal(len(frontier), 15, "nondominated profiles")
    check_equal(len(endpoints), 11, "partition endpoints")

    # On an open subinterval between consecutive endpoints the order of
    # all affine lines is fixed. The max of the minima therefore follows
    # one line there. Continuity extends equality at both ends throughout.
    start = Fraction(0)
    for index, (end, intercept, slope) in enumerate(SCALAR_SEGMENTS):
        witness = witness_profiles[min(index, 1)]
        for exposure_error in endpoints:
            if start <= exposure_error <= end:
                expected = intercept + slope * exposure_error
                actual = max(scalar_budget(profile, exposure_error) for profile in frontier)
                check_equal(actual, expected, f"scalar optimum at e={exposure_error}")
                check_equal(
                    scalar_budget(witness, exposure_error),
                    expected,
                    f"attaining order for [{start}, {end}] at e={exposure_error}",
                )
        print(f"  [{start}, {end}]: b_read* = {intercept} + ({slope})e")
        start = end

    print(f"  {2 * orders_checked} orders ({orders_checked} up to reversal), {len(frontier)} nondominated profiles")
    print("  partition endpoints: " + ", ".join(map(str, endpoints)))
    print("  first attaining order:  " + " ".join(FIRST_SCALAR_ORDER))
    print("  second attaining order: " + " ".join(SECOND_SCALAR_ORDER))
    verify_scalar_boundary(reports)


def main():
    print(WORD_WEIGHT_SOURCE)
    verify_word_weight_radii()
    print(LABELLED_FIRST_SOURCE)
    verify_labelled_first_radius()
    print(SCALAR_BUDGET_SOURCE)
    print("Scalar budget at (1/5, 0, 4/5):")
    verify_scalar_readback_budget()
    print("All three exact replays passed.")


if __name__ == "__main__":
    main()
