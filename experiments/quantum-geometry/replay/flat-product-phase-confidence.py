"""Exact schedule and finite-sample radius checks for signed phase readouts."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt

LABELS = range(5)
PAIRS = tuple(combinations(LABELS, 2))


def midpoint(pair):
    return 3 * sum(pair) % 5


def check_score_schedule():
    rectangles_by_basis = {}
    for left, right in product(PAIRS, repeat=2):
        basis = (midpoint(left), midpoint(right))
        rectangles_by_basis.setdefault(basis, []).append((left, right))

    assert len(rectangles_by_basis) == 25
    assert all(len(rectangles) == 4 for rectangles in rectangles_by_basis.values())
    for rectangles in rectangles_by_basis.values():
        cells = [cell for left, right in rectangles for cell in product(left, right)]
        assert len(cells) == len(set(cells)) == 16

    for row in product(LABELS, repeat=2):
        row_rectangles = [(left, right) for left, right in product(PAIRS, repeat=2)
                          if row[0] in left and row[1] in right]
        assert len(row_rectangles) == 16
        assert len({(midpoint(left), midpoint(right)) for left, right in row_rectangles}) == 16
        for first, second in product(LABELS, repeat=2):
            multiplicity = sum(first in left and second in right
                               for left, right in row_rectangles)
            assert multiplicity == (1 + 3 * (first == row[0])) * (1 + 3 * (second == row[1]))


def log_on_unit_interval(value):
    ratio = (value - 1) / (value + 1)
    partial = 2 * sum(ratio**(2 * j + 1) / (2 * j + 1) for j in range(16))
    remainder = 2 * ratio**33 / (33 * (1 - ratio**2))
    return partial, partial + remainder


def log_bounds(argument):
    reduced = Fraction(argument)
    powers_of_two = 0
    while reduced >= 2:
        reduced /= 2
        powers_of_two += 1
    lower, upper = log_on_unit_interval(reduced)
    log_two_lower, log_two_upper = log_on_unit_interval(Fraction(2))
    return (lower + powers_of_two * log_two_lower, upper + powers_of_two * log_two_upper)


def sqrt_bounds(value):
    scale = 10**12
    scaled = value * scale**2
    floor = isqrt(scaled.numerator // scaled.denominator)
    return Fraction(floor, scale), Fraction(floor + 1, scale)


def check_exact_flat_radii():
    shots = 2_000_000
    gain = Fraction(25, 4)
    plane_mass = Fraction(4, 25)
    rating = gain**2 / shots
    shot_bound = gain / shots
    cases = (
        ("coefficient", 200, Fraction(1, 50), 1, Fraction(8, 1000), (75967297, 75967298)),
        ("four-score basis", 400, Fraction(1, 100), 4, Fraction(17, 1000), (162872744, 162872745)),
        ("matrix row", 25 * 2**16, Fraction(1, 50), 16, Fraction(44, 1000), (427053409, 427053410)),
    )
    assert 25 * shots == 50_000_000
    assert sum(case[2] for case in cases) == Fraction(1, 20)
    for name, count, risk, rectangles, published_bound, bracket in cases:
        variance = rectangles * rating * plane_mass
        log_lower, log_upper = log_bounds(count / risk)
        square_lower, _ = sqrt_bounds(2 * variance * log_lower)
        _, square_upper = sqrt_bounds(2 * variance * log_upper)
        radius_lower = square_lower + shot_bound * log_lower / 3
        radius_upper = square_upper + shot_bound * log_upper / 3
        lower, upper = (Fraction(endpoint, 10**10) for endpoint in bracket)
        assert lower <= radius_lower <= radius_upper <= upper < published_bound
        print(f"{name} radius is in [{lower}, {upper}], below {published_bound}.")


def check_fixture_copy_counts():
    log_lower, log_upper = log_bounds(25 * 2**16 * 50)
    root_lower, root_upper = sqrt_bounds(Fraction(5))
    cases = (
        ("PPT pentagon", 225399, (1 - root_upper / 3) / 2, (1 - root_lower / 3) / 2),
        ("all-positive NPT", 131649, Fraction(1, 6), Fraction(1, 6)),
    )
    for name, shots, target_lower, target_upper in cases:
        # For exact quadrature each row's variance proxy is 100 / shots.
        gain = Fraction(25, 4)
        _, square_upper = sqrt_bounds(200 * log_upper / shots)
        previous = shots - 1
        square_lower, _ = sqrt_bounds(200 * log_lower / previous)
        assert square_upper + gain * log_upper / (3 * shots) < target_lower
        assert square_lower + gain * log_lower / (3 * previous) >= target_upper
        print(f"{name} needs {25 * shots} total shots under the equal-count radius bound.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_score_schedule()
    check_exact_flat_radii()
    check_fixture_copy_counts()
