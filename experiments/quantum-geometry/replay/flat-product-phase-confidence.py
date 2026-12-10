"""Exact schedule and finite-sample radius checks for signed phase readouts."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path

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


def check_conjugate_scores_and_pilot():
    readout = run_path(str(Path(__file__).with_name("flat-product-phase-readout.py")))
    gram = readout["identity"]()
    cell = readout["cell"]
    raw_probability = readout["raw_probability"]
    local_pairs = [pair for pair in PAIRS if midpoint(pair) == 0]
    rectangles = tuple(product(local_pairs, repeat=2))
    phases = ((Fraction(3, 5), Fraction(4, 5)), (Fraction(5, 13), Fraction(12, 13)))
    shots = (37, 59)
    left_ports = ((1, 1), (1, -1), (-1, 1), (-1, -1))
    gram[cell(1, 1)][cell(1, 1)] += Fraction(1, 8)
    gram[cell(0, 0)][cell(0, 0)] -= Fraction(1, 8)

    for (i, k), (j, ell) in rectangles:
        a, b, c, d = (cell(x, y) for x, y in product((i, k), (j, ell)))
        gram[a][d] = gram[d][a] = Fraction(1, 4)
        gram[b][c] = gram[c][b] = Fraction(-1, 8)
    assert readout["trace"](gram) == 25
    assert all(row[i] > sum(abs(value) for j, value in enumerate(row) if i != j)
               for i, row in enumerate(gram))

    masses, proxies = [], []
    moment_from_outcomes = [Fraction(0), Fraction(0)]
    for index, (left, right) in enumerate(rectangles):
        phase_left = phases[local_pairs.index(left)]
        phase_right = phases[local_pairs.index(right)]
        gain = phase_left[1] * phase_right[1]
        estimates, weights = [], []
        mass = sum(gram[cell(i, j)][cell(i, j)] for i, j in product(left, right)) / Fraction(25)
        for setting, phase_sign in enumerate((1, -1)):
            phase = (phase_right[0], phase_sign * phase_right[1])
            probabilities = [raw_probability(gram, left, right, s, t, phase_left, phase) / 25
                             for s, t in left_ports]
            assert all(p > 0 for p in probabilities)
            assert sum(probabilities) == mass
            mean = sum(s * t * p for (s, t), p in zip(left_ports, probabilities))
            weight = -phase_sign * Fraction(25, 8) / gain
            estimates.append(weight * mean)
            weights.append(weight)
            signed_weight = (-1)**index * weight
            moment_from_outcomes[setting] += sum((signed_weight * s * t)**2 * p
                                                for (s, t), p in zip(left_ports, probabilities))
        assert sum(estimates) == Fraction(3, 16)
        masses.append(mass)
        proxies.append(sum(weight**2 / n for weight, n in zip(weights, shots)))

    assert 1 - sum(masses) == Fraction(71, 200)
    assert len(set(proxies)) > 1
    assert sum(moment / n for moment, n in zip(moment_from_outcomes, shots)) == sum(
        q * h for q, h in zip(proxies, masses)
    )

    # Counts in a representative valid pilot equal the coordinate law exactly.
    counts = [int(8 * gram[index][index]) for index in range(25)]
    assert sum(counts) == 200
    row_mass = sum(Fraction(counts[cell(i, j)], 200) * (1 + 3 * (i == 1)) * (1 + 3 * (j == 1))
                   for i, j in product(LABELS, repeat=2))
    rectangle_mass_sum = sum(
        Fraction(counts[cell(i, j)], 200)
        for left, right in product(PAIRS, repeat=2) if 1 in left and 1 in right
        for i, j in product(left, right)
    )
    assert row_mass == rectangle_mass_sum == Fraction(527, 200)

    # With a uniform state, a pilot concentrated at one cell can miss a whole rectangle.
    _, log_upper = log_bounds(15000)
    _, slack_upper = sqrt_bounds(log_upper / 1000)
    assert slack_upper < Fraction(1, 10) < Fraction(4, 25)
    print("Nonflat conjugate scores and unequal sample proxies agree with exact Born probabilities.")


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
    check_conjugate_scores_and_pilot()
    check_exact_flat_radii()
    check_fixture_copy_counts()
