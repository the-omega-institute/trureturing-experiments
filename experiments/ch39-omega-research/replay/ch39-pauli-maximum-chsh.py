"""Exact upper optimized spin CHSH score at fixed Pauli marginals."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from runpy import run_path


REPLAY = Path(__file__).resolve().parent
minimum = run_path(str(REPLAY / "ch39-pauli-minimum-chsh.py"))
coupling = run_path(str(REPLAY / "ch39-pauli-coupling-reconstruct.py"))
AXIS_PAIRS = minimum["AXIS_PAIRS"]
CHARACTERS = minimum["CHARACTERS"]
expectations = minimum["expectations"]
least_correlations = minimum["least_correlations"]
simplex_counts = minimum["simplex_counts"]
spin_chsh_squared = minimum["spin_chsh_squared"]


def coordinate_intervals(left, right, total):
    return tuple((abs(x + y) - total, total - abs(x - y))
                 for x, y in zip(left, right))


def upper_correlations(intervals, total):
    """Return a maximizing character vector, scaled by total."""
    candidates = []
    for i, j in AXIS_PAIRS:
        k = 3 - i - j
        cut_low, cut_high = intervals[k]
        sum_bound, difference_bound = total + cut_high, total - cut_low
        for fixed, other in ((i, j), (j, i)):
            for endpoint in intervals[fixed]:
                low = max(intervals[other][0], -sum_bound - endpoint,
                          endpoint - difference_bound)
                high = min(intervals[other][1], sum_bound - endpoint,
                           endpoint + difference_bound)
                assert low <= high
                other_value = max((low, high), key=abs)
                candidate = [0, 0, 0]
                candidate[fixed] = endpoint
                candidate[other] = other_value
                candidate[k] = max(cut_low, abs(endpoint + other_value) - total)
                candidates.append(tuple(candidate))
    return max(candidates, key=spin_chsh_squared)


def intersection_score(intervals, total):
    """Independently maximize over pairwise intersections of the eight boundary lines."""
    largest = 0
    for i, j in AXIS_PAIRS:
        k = 3 - i - j
        low_i, high_i = intervals[i]
        low_j, high_j = intervals[j]
        sum_bound, difference_bound = total + intervals[k][1], total - intervals[k][0]
        # Doubling the integer coordinates makes both diagonal intersections integral.
        lines = (
            (1, 0, 2 * low_i), (1, 0, 2 * high_i),
            (0, 1, 2 * low_j), (0, 1, 2 * high_j),
            (1, 1, -2 * sum_bound), (1, 1, 2 * sum_bound),
            (1, -1, -2 * difference_bound), (1, -1, 2 * difference_bound),
        )
        for (a, b, c), (d, e, f) in combinations(lines, 2):
            determinant = a * e - b * d
            if determinant == 0:
                continue
            u = (c * e - b * f) // determinant
            v = (a * f - c * d) // determinant
            if (2 * low_i <= u <= 2 * high_i and 2 * low_j <= v <= 2 * high_j
                    and abs(u + v) <= 2 * sum_bound
                    and abs(u - v) <= 2 * difference_bound):
                largest = max(largest, u**2 + v**2)
    return largest


def check_feasible(intervals, correlations, total):
    assert all(lo <= z <= hi for (lo, hi), z in zip(intervals, correlations))
    assert all(total + sum(sign * z for sign, z in zip(vertex, correlations)) >= 0
               for vertex in CHARACTERS)


def check_grids():
    checked_pairs, checked_tables = 0, 0
    for total in range(1, 7):
        direct_maxima = {}
        for cells in combinations_with_replacement(range(16), total):
            laws = coupling["count_laws"](cells)
            key, output = laws[:8], laws[8:]
            score = spin_chsh_squared(expectations(output))
            direct_maxima[key] = max(score, direct_maxima.get(key, 0))
            checked_tables += 1

        laws = simplex_counts(total)
        for p, r in product(laws, repeat=2):
            intervals = coordinate_intervals(expectations(p), expectations(r), total)
            extremum = upper_correlations(intervals, total)
            check_feasible(intervals, extremum, total)
            score = spin_chsh_squared(extremum)
            assert score == intersection_score(intervals, total) == direct_maxima[p + r]
            checked_pairs += 1
    assert (checked_pairs, checked_tables) == (11933, 74612)
    print(f"{checked_pairs:,} ordered pairs agree with both independent maxima "
          f"from boundary intersections and {checked_tables:,} integer joint tables")


def law(values):
    weights = tuple(Fraction(value) for value in values)
    if len(weights) != 4 or min(weights) < 0 or sum(weights) != 1:
        raise ValueError("Each Pauli law must have four nonnegative weights summing to one")
    return weights


def upper_witness(p, r):
    left, right = expectations(p), expectations(r)
    intervals = coordinate_intervals(left, right, 1)
    z = upper_correlations(intervals, 1)
    check_feasible(intervals, z, 1)
    q = tuple(Fraction(1, 4) * (1 + sum(sign * value for sign, value in zip(vertex, z)))
              for vertex in CHARACTERS)
    table = coupling["reconstruct"](p, r, q)
    assert all(weight >= 0 for row in table for weight in row)
    assert coupling["marginals"](table) == (p, r, q)
    assert expectations(q) == z
    return spin_chsh_squared(least_correlations(left, right, 1)), spin_chsh_squared(z), q, table


def coordinate_shortcut_squared(p, r):
    """Return the relaxed score obtained by taking each coordinate's endpoint independently."""
    intervals = coordinate_intervals(expectations(p), expectations(r), 1)
    return spin_chsh_squared(tuple(max(abs(low), abs(high)) for low, high in intervals))


def check_examples():
    examples = (
        ("strict violation impossible", (0, 0, 1, 3), (0, 2, 1, 1), (0, 4)),
        ("depends on the joint law", (0, 0, 1, 2), (0, 1, 1, 1), (Fraction(4, 9), Fraction(40, 9))),
        ("strict violation forced", (36, 2, 2, 0), (1, 38, 0, 1),
         (Fraction(289, 50), Fraction(361, 50))),
    )
    for name, left, right, (expected_minimum, expected_maximum) in examples:
        p = law(Fraction(weight, sum(left)) for weight in left)
        r = law(Fraction(weight, sum(right)) for weight in right)
        floor, ceiling, q, _ = upper_witness(p, r)
        assert (floor, ceiling) == (expected_minimum, expected_maximum)
        print(f"{name}: CHSH squared [{floor}, {ceiling}], attaining q", " ".join(map(str, q)))
        if ceiling == 4:
            shortcut = coordinate_shortcut_squared(p, r)
            assert shortcut == 8
            print(f"independent coordinate endpoints give {shortcut}, exact upper score {ceiling}")


def check_calibration_gaps():
    examples = (
        (7, (0, 0, 1, 6), (0, 3, 2, 2),
         ((0, 0, 0, 0), (0, 0, 0, 0), (0, 0, 1, 0), (0, 3, 1, 2)),
         Fraction(104, 49), Fraction(200, 49), Fraction(9, 100)),
        (11, (1, 1, 2, 7), (1, 4, 3, 3),
         ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 2, 0), (0, 3, 1, 3)),
         Fraction(424, 121), Fraction(648, 121), Fraction(1, 50)),
    )
    for total, left, right, counts, expected, relaxed, tolerance in examples:
        p = law(Fraction(weight, total) for weight in left)
        r = law(Fraction(weight, total) for weight in right)
        _, ceiling, _, _ = upper_witness(p, r)
        assert ceiling == expected < 4 < relaxed == coordinate_shortcut_squared(p, r)

        table = tuple(tuple(Fraction(count, total) for count in row) for row in counts)
        assert all(weight >= 0 for row in table for weight in row)
        left_law, right_law, q = coupling["marginals"](table)
        assert (left_law, right_law) == (p, r)
        assert spin_chsh_squared(expectations(q)) == ceiling

        # The Lipschitz constant 4√2 is less than 6. Square a positive rational bound.
        limit = 2 - 6 * tolerance
        assert limit > 0 and ceiling < limit**2
        print(f"calibration denominator {total}: upper CHSH squared {ceiling}, "
              f"independent endpoints {relaxed}, certified combined TV tolerance {tolerance}")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("weights", nargs="*", metavar="WEIGHT",
                        help="Four rational weights for p and four for r. Omit to replay the checks.")
    args = parser.parse_args()
    if not args.weights:
        check_examples()
        check_calibration_gaps()
        check_grids()
        return
    if len(args.weights) != 8:
        parser.error("supply exactly eight rational weights")
    try:
        p, r = law(args.weights[:4]), law(args.weights[4:])
    except (ValueError, ZeroDivisionError) as error:
        parser.error(str(error))
    floor, ceiling, q, table = upper_witness(p, r)
    print(f"CHSH squared [{floor}, {ceiling}]")
    print("attaining q", " ".join(map(str, q)))
    print("attaining joint table")
    for row in table:
        print(" ".join(map(str, row)))


if __name__ == "__main__":
    main()
