"""Exact upper optimized spin CHSH score at fixed Pauli marginals."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import lcm
from pathlib import Path
from random import Random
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


def check_setting_dependence():
    """Keep each marginal fixed while changing the coupling at one setting."""
    p = law(Fraction(weight, 11) for weight in (1, 1, 2, 7))
    r = law(Fraction(weight, 11) for weight in (1, 4, 3, 3))
    _, common_ceiling, _, _ = upper_witness(p, r)
    assert common_ceiling == Fraction(424, 121) < 4

    high_counts = ((0, 0, 1, 0), (0, 0, 0, 1), (0, 0, 2, 0), (1, 4, 0, 2))
    low_counts = ((0, 0, 0, 1), (0, 0, 0, 1), (0, 1, 0, 1), (1, 3, 3, 0))
    high_table, low_table = (
        tuple(tuple(Fraction(count, 11) for count in row) for row in counts)
        for counts in (high_counts, low_counts)
    )
    for table in (high_table, low_table):
        assert all(weight >= 0 for row in table for weight in row)
    hp, hr, high_q = coupling["marginals"](high_table)
    lp, lr, low_q = coupling["marginals"](low_table)
    assert (hp, hr) == (lp, lr) == (p, r)
    high_z, low_z = expectations(high_q), expectations(low_q)
    intervals = coordinate_intervals(expectations(p), expectations(r), 1)
    # The replay uses Pauli-axis order X, Y, Z. Use Y first and X second.
    x, y = 0, 1
    assert high_z[y] == intervals[y][1] == Fraction(9, 11)
    assert low_z[y] == intervals[y][0] == Fraction(-3, 11)
    assert high_z[x] == low_z[x] == intervals[x][0] == Fraction(-3, 11)
    table_tv = sum(abs(high - low) for high_row, low_row in zip(high_table, low_table)
                   for high, low in zip(high_row, low_row)) / 2
    assert table_tv == (high_z[y] - low_z[y]) / 2 == Fraction(6, 11)

    # Bob reverses Alice's corresponding spin directions on the singlet.
    cosine, sine = Fraction(4, 5), Fraction(3, 5)
    assert cosine**2 + sine**2 == 1
    e00 = high_z[y]
    e01 = e10 = cosine * e00
    e11_common = cosine**2 * high_z[y] + sine**2 * high_z[x]
    e11_changed = cosine**2 * low_z[y] + sine**2 * low_z[x]
    assert e11_common - cosine**2 * e00 == sine**2 * intervals[x][0] == Fraction(-27, 275)
    deficit = e11_common - e11_changed
    assert deficit == Fraction(192, 275)
    common_score = e00 + e01 + e10 - e11_common
    crossing = (2 - common_score) / deficit
    assert common_score == Fraction(468, 275)
    assert common_score + deficit == Fraction(12, 5)
    assert crossing == Fraction(41, 96) and crossing * table_tv == Fraction(41, 176)
    print(f"one setting changes the joint law: CHSH {common_score} to {common_score + deficit}, "
          f"strict crossing above joint-table TV {crossing * table_tv}")

    cut_bound = sine**2 * intervals[x][0]
    for denominator in range(1, 9):
        for numerator in range(denominator + 1):
            mixture = Fraction(numerator, denominator)
            changed_table = tuple(tuple((1 - mixture) * high + mixture * low
                                        for high, low in zip(high_row, low_row))
                                  for high_row, low_row in zip(high_table, low_table))
            changed_p, changed_r, changed_q = coupling["marginals"](changed_table)
            assert (changed_p, changed_r) == (p, r)
            changed_z = expectations(changed_q)
            changed_correlation = cosine**2 * changed_z[y] + sine**2 * changed_z[x]
            observed_contrast = changed_correlation - cosine**2 * e00
            inferred_tv = max(0, cut_bound - observed_contrast) / (2 * cosine**2)
            assert inferred_tv == mixture * table_tv
    contrast = cut_bound - deficit / 2
    marginal_tv_error = Fraction(1, 50)
    correlation_error = Fraction(1, 100)
    allowance = 2 * sine**2 * marginal_tv_error + (1 + cosine**2) * correlation_error
    calibrated_bound = max(0, cut_bound - contrast - allowance) / (2 * cosine**2)
    assert calibrated_bound == Fraction(8753, 35200) < table_tv / 2
    print(f"two-correlation drift bound is sharp along the mixture, "
          f"midpoint lower bound with calibration error {calibrated_bound}")


def check_xor_drift():
    """The unique lifts of a Bell-output line have larger TV distances."""
    third = Fraction(1, 3)
    p = (third, third, third, Fraction(0))
    samples = sorted({Fraction(n, d) for d in range(1, 9) for n in range(d + 1)})
    witnesses = []
    for parameter in samples:
        left_weight = third * parameter
        right_weight = third * (1 - parameter)
        q = (third, 2 * left_weight, Fraction(0), 2 * right_weight)
        expected = (
            (right_weight, left_weight, 0, 0),
            (left_weight, 0, right_weight, 0),
            (0, right_weight, left_weight, 0),
            (0, 0, 0, 0),
        )
        table = coupling["reconstruct"](p, p, q)
        assert table == expected
        assert coupling["marginals"](table) == (p, p, q)
        witnesses.append((parameter, q, table))
    for (s, q_s, table_s), (t, q_t, table_t) in combinations(witnesses, 2):
        joint_tv = sum(abs(a - b) for row_s, row_t in zip(table_s, table_t)
                       for a, b in zip(row_s, row_t)) / 2
        xor_tv = sum(abs(a - b) for a, b in zip(q_s, q_t)) / 2
        assert joint_tv == t - s == Fraction(3, 2) * xor_tv
    print(f"unique three-label lifts: {len(witnesses)} rational outputs, "
          "joint-table TV is 3/2 times XOR TV")


def check_three_label_face():
    """Compare the unique path-supported table with the general cut reconstruction."""
    admissible, rejected, distance_pairs = 0, 0, 0
    for denominator in range(1, 6):
        laws = [law(Fraction(weight, denominator) for weight in weights)
                for weights in simplex_counts(denominator) if weights[3] == 0]
        outputs = [(q[0], q[1], Fraction(0), q[2]) for q in laws]
        for p, r in product(laws, repeat=2):
            left_delta, right_delta = p[0] - r[0], p[2] - r[2]
            lifted = []
            for q in outputs:
                x, z = q[1], q[3]
                feasible = (abs(left_delta) <= x <= p[0] + r[0]
                            and abs(right_delta) <= z <= p[2] + r[2]
                            and x + z <= p[1] + r[1])
                try:
                    table = coupling["reconstruct"](p, r, q)
                except ValueError:
                    assert not feasible
                    rejected += 1
                    continue
                assert feasible
                expected = (
                    ((p[0] + r[0] - x) / 2, (x + left_delta) / 2, 0, 0),
                    ((x - left_delta) / 2, (p[1] + r[1] - x - z) / 2,
                     (z - right_delta) / 2, 0),
                    (0, (z + right_delta) / 2, (p[2] + r[2] - z) / 2, 0),
                    (0, 0, 0, 0),
                )
                assert table == expected and coupling["marginals"](table) == (p, r, q)
                lifted.append((q, table))
                admissible += 1
            for (q, table), (other_q, other_table) in combinations(lifted, 2):
                dx, dz = q[1] - other_q[1], q[3] - other_q[3]
                sum_mag, total_mag = abs(dx) + abs(dz), abs(dx + dz)
                joint_tv = sum(abs(a - b) for row_a, row_b in zip(table, other_table)
                               for a, b in zip(row_a, row_b)) / 2
                xor_tv = sum(abs(a - b) for a, b in zip(q, other_q)) / 2
                assert joint_tv == (3 * sum_mag + total_mag) / 4
                assert xor_tv == (sum_mag + total_mag) / 2
                assert xor_tv <= joint_tv <= Fraction(3, 2) * xor_tv
                distance_pairs += 1
    assert (admissible, rejected, distance_pairs) == (1067, 12812, 1256)
    print(f"three-label face: {admissible:,} admissible grid inputs, {rejected:,} "
          f"rejected inputs, {distance_pairs:,} joint and XOR distance pairs")


def three_label_fiber(p, r, q):
    """Return the triangle masses, diagonals and circulation interval, or None."""
    x, z, y = q[1], q[3], q[2]
    balance_0, balance_y = p[0] - r[0], p[2] - r[2]
    diagonal = ((p[0] + r[0] - x - y) / 2,
                (p[1] + r[1] - x - z) / 2,
                (p[2] + r[2] - z - y) / 2)
    lower = max(-x - balance_0, -z + balance_y, -y)
    upper = min(x - balance_0, z + balance_y, y)
    if min(diagonal) < 0 or lower > upper:
        return None
    return (x, z, y), diagonal, (lower, upper)


def three_label_table(p, r, masses, diagonal, circulation):
    x, z, y = masses
    d0, dx, dy = diagonal
    flow_0x = circulation + (p[0] - r[0])
    flow_xy = circulation - (p[2] - r[2])
    return (
        (d0, (x + flow_0x) / 2, (y - circulation) / 2, 0),
        ((x - flow_0x) / 2, dx, (z + flow_xy) / 2, 0),
        ((y + circulation) / 2, (z - flow_xy) / 2, dy, 0),
        (0, 0, 0, 0),
    )


def check_three_label_circulation():
    """Replay the exact triangle interval against the general cut reconstruction."""
    admissible, rejected, nontrivial, distance_pairs = 0, 0, 0, 0
    for denominator in range(1, 5):
        all_laws = [law(Fraction(weight, denominator) for weight in weights)
                    for weights in simplex_counts(denominator)]
        marginals = [weights for weights in all_laws if weights[3] == 0]
        for p, r in product(marginals, repeat=2):
            endpoints = []
            for q in all_laws:
                fiber = three_label_fiber(p, r, q)
                try:
                    witness = coupling["reconstruct"](p, r, q)
                except ValueError:
                    assert fiber is None
                    rejected += 1
                    continue
                assert fiber is not None
                masses, diagonal, (lower, upper) = fiber
                circulation = witness[2][0] - witness[0][2]
                assert lower <= circulation <= upper
                assert witness == three_label_table(p, r, masses, diagonal, circulation)
                for endpoint in {lower, upper}:
                    table = three_label_table(p, r, masses, diagonal, endpoint)
                    assert all(entry >= 0 for row in table for entry in row)
                    assert coupling["marginals"](table) == (p, r, q)
                    endpoints.append((masses, diagonal, endpoint, table))
                assert Fraction(3, 2) * (upper - lower) <= 3 * min(masses)
                if p == r:
                    assert (lower, upper) == (-min(masses), min(masses))
                admissible += 1
                nontrivial += lower < upper
            for (m, d, t, table), (other_m, other_d, other_t, other_table) in combinations(
                    endpoints, 2):
                cell_distance = sum(abs(a - b) for row_a, row_b in zip(table, other_table)
                                    for a, b in zip(row_a, row_b)) / 2
                edge_distance = sum(max(abs(a - b), abs(t - other_t))
                                    for a, b in zip(m, other_m)) / 2
                diagonal_distance = sum(abs(a - b) for a, b in zip(d, other_d)) / 2
                assert cell_distance == edge_distance + diagonal_distance
                distance_pairs += 1
    print(f"three-label circulation: {admissible:,} admissible inputs, {rejected:,} "
          f"rejected inputs, {nontrivial:,} positive-width intervals, "
          f"{distance_pairs:,} endpoint distance pairs")


def check_joint_character_readout():
    """Resolve the six correlations absent from fixed-marginal Bell readout."""
    characters = ((1, 1, 1, 1), *tuple(zip(*CHARACTERS)))
    labels = range(4)
    axes = tuple(product(labels, repeat=2))
    signs = {key: tuple(characters[key[0]][i] * characters[key[1]][j] for i, j in axes)
             for key in axes}
    extra = tuple((a, b) for a, b in axes if a and b and a != b)
    assert len(extra) == 6
    assert all(sum(a * b for a, b in zip(signs[key], signs[other])) == 16 * (key == other)
               for key, other in product(axes, repeat=2))

    def coefficients(table):
        return {key: sum(sign * entry for sign, entry in zip(signs[key], table)) for key in axes}

    def marginals(table):
        matrix = tuple(tuple(table[4 * i + j] for j in labels) for i in labels)
        return coupling["marginals"](matrix)

    def law_coefficients(laws):
        p, r, q = laws
        known = {(0, 0): sum(p)}
        for a in labels[1:]:
            for key, weights in (((a, 0), p), ((0, a), r), ((a, a), q)):
                known[key] = sum(sign * weight for sign, weight in zip(characters[a], weights))
        return known

    def invert_coefficients(known):
        return tuple(sum(value * signs[key][index] for key, value in known.items()) / 16
                     for index in range(16))

    samples = [tuple(Fraction(j == i) for j in range(16)) for i in range(16)]
    samples.append(tuple(Fraction(i + 1, 136) for i in range(16)))
    for table in samples:
        known = law_coefficients(marginals(table))
        observed = coefficients(table)
        assert all(observed[key] == value for key, value in known.items())
        readout = known | {key: observed[key] for key in extra}
        assert invert_coefficients(readout) == table

    for key in extra:
        plus = tuple(Fraction(1 + sign, 16) for sign in signs[key])
        minus = tuple(Fraction(1 - sign, 16) for sign in signs[key])
        assert marginals(plus) == marginals(minus) == ((Fraction(1, 4),) * 4,) * 3
        assert sum(abs(a - b) for a, b in zip(plus, minus)) / 2 == 1
        positive, negative = coefficients(plus), coefficients(minus)
        assert {index: positive[index] - negative[index] for index in axes
                if positive[index] != negative[index]} == {key: 2}
    print(f"joint Pauli readout: {len(samples)} exact inversions and "
          f"{len(extra)} indistinguishability controls with joint TV 1")

    check_readout_calibration(signs, extra)
    check_triangle_readout(signs)
    check_exact_readout_subsets(signs, extra)
    check_cyclic_readout_calibration(signs, extra)
    check_cyclic_fixed_law_diameter(signs, extra)
    check_fixed_cycle_fibers(signs, extra, law_coefficients, invert_coefficients)
    check_nonuniform_cycle_tolerance(signs, extra, marginals, law_coefficients, invert_coefficients)
    check_cyclic_pattern_mass(signs, extra)


def check_readout_calibration(signs, extra):
    """Certify the sharp joint TV bound for six equally calibrated correlations."""
    cell_signs = tuple(zip(*(signs[key] for key in extra)))
    corner_counts = {}
    for corner in product((-1, 1), repeat=len(extra)):
        absolute_sum = sum(abs(sum(e * sign for e, sign in zip(corner, cell)))
                           for cell in cell_signs)
        corner_counts[absolute_sum] = corner_counts.get(absolute_sum, 0) + 1
    assert corner_counts == {24: 32, 36: 32}
    constant = Fraction(max(corner_counts), 32)
    assert constant == Fraction(9, 8)

    epsilon = Fraction(1, 6)
    direction = tuple(map(sum, cell_signs))
    center = (Fraction(1, 16),) * 16
    plus = tuple(base + epsilon * change / 16 for base, change in zip(center, direction))
    minus = tuple(base - epsilon * change / 16 for base, change in zip(center, direction))
    uniform = (Fraction(1, 4),) * 4
    for table, target in ((plus, epsilon), (minus, -epsilon)):
        matrix = tuple(table[start:start + 4] for start in range(0, 16, 4))
        assert min(table) >= 0 and coupling["marginals"](matrix) == (uniform,) * 3
        for key in extra:
            assert sum(entry * sign for entry, sign in zip(table, signs[key])) == target
        assert sum(abs(a - b) for a, b in zip(table, center)) / 2 == constant * epsilon
    diameter = sum(abs(a - b) for a, b in zip(plus, minus)) / 2
    assert diameter == 2 * constant * epsilon

    positive = tuple(Fraction(max(change, 0), 18) for change in direction)
    negative = tuple(Fraction(max(-change, 0), 18) for change in direction)
    positive_matrix = tuple(positive[start:start + 4] for start in range(0, 16, 4))
    negative_matrix = tuple(negative[start:start + 4] for start in range(0, 16, 4))
    assert sum(positive) == sum(negative) == 1
    assert coupling["marginals"](positive_matrix) == coupling["marginals"](negative_matrix)
    assert sum(abs(a - b) for a, b in zip(positive, negative)) / 2 == 1
    for key in extra:
        assert sum((a - b) * sign for a, b, sign in zip(positive, negative, signs[key])) == 1 / constant
    print(f"Pauli readout calibration: {sum(corner_counts.values())} corners, "
          f"sharp TV factor {constant}, attained diameter {diameter} at error {epsilon}, "
          f"joint TV 1 at pairwise gap {1 / constant}")


def check_triangle_readout(signs):
    """Replay the one-correlation bound when the omitted label has small weight."""
    triangle = (0, -1, 1, 0, 1, 0, -1, 0, -1, 1, 0, 0, 0, 0, 0, 0)
    zero_marginals = ((0,) * 4,) * 3

    def matrix(table):
        return tuple(table[start:start + 4] for start in range(0, 16, 4))

    def correlation(table):
        return sum(entry * sign for entry, sign in zip(table, signs[1, 2]))

    def zero_gap_difference(outside_row, outside_column, corner):
        a, b, c = (Fraction(entry) for entry in outside_row)
        d, e, f = (Fraction(entry) for entry in outside_column)
        z = Fraction(corner)
        return (-z - a - d, z + b - d, a - b + d, d,
                a + d - f, -z - b - e, z + b - d - a + f, e,
                f + z - a, -z - b - f, -z - c - f, f,
                a, b, c, z)

    zero = (0, 0, 0)
    negative_units = [tuple(-int(i == j) for i in range(3)) for j in range(3)]
    transfers = [tuple(int(k == i) - int(k == j) for k in range(3))
                 for i, j in product(range(3), repeat=2) if i != j]
    boundaries = [(row, zero, 0) for row in transfers]
    boundaries += [(zero, column, 0) for column in transfers]
    boundaries += [(row, column, 1) for row, column in product(negative_units, repeat=2)]
    for outside_row, outside_column, corner in boundaries:
        difference = zero_gap_difference(outside_row, outside_column, corner)
        assert correlation(difference) == 0
        assert coupling["marginals"](matrix(difference)) == zero_marginals
        exterior_weight = (sum(map(abs, outside_row)) + sum(map(abs, outside_column))
                           + 2 * abs(corner))
        assert sum(map(abs, difference)) <= 6 * exterior_weight
    assert coupling["marginals"](matrix(triangle)) == zero_marginals
    assert correlation(triangle) == 4
    assert all(abs(sum(entry * sign for entry, sign in zip(triangle, signs[a, b]))) == 4
               for a, b in product(range(1, 4), repeat=2) if a != b)

    leakage = zero_gap_difference((1, -1, 0), zero, 0)
    assert sum(map(abs, leakage)) == 12
    assert all(a * b >= 0 for a, b in zip(triangle, leakage))
    deltas = tuple(map(Fraction, (0, "1/3", "2/3", "4/3", 2)))
    limits = tuple(map(Fraction, (0, "1/48", "1/12", "1/6", "1/3")))
    for delta, limit in product(deltas, limits):
        triangle_weight = min(1, 3 * delta / 4)
        leakage_weight = min(1 - triangle_weight, 6 * limit)
        difference = tuple(triangle_weight * Fraction(a, 3) + leakage_weight * b / 6
                           for a, b in zip(triangle, leakage))
        distance = sum(map(abs, difference)) / 2
        assert distance == min(1, 3 * delta / 4 + 6 * limit)
        first = [max(entry, 0) for entry in difference]
        second = [max(-entry, 0) for entry in difference]
        first[0] += 1 - distance
        second[0] += 1 - distance
        assert sum(first) == sum(second) == 1
        p, r, q = coupling["marginals"](matrix(first))
        assert (p, r, q) == coupling["marginals"](matrix(second))
        assert p[3] + r[3] <= limit
        assert abs(correlation(difference)) <= delta
    print(f"single Pauli readout: {len(boundaries)} boundary directions and "
          f"{len(deltas) * len(limits)} exact witnesses, sharp factors 3/4 and 6")


def kernel_direction(rows, size):
    matrix = [[Fraction(entry) for entry in row] for row in rows]
    pivots = []
    for column in range(size):
        row = len(pivots)
        pivot = next((i for i in range(row, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[row], matrix[pivot] = matrix[pivot], matrix[row]
        divisor = matrix[row][column]
        matrix[row] = [entry / divisor for entry in matrix[row]]
        for i, target in enumerate(matrix):
            if i != row:
                matrix[i] = [x - target[column] * y for x, y in zip(target, matrix[row])]
        pivots.append(column)
    if len(pivots) != size - 1:
        return None
    free = next(i for i in range(size) if i not in pivots)
    direction = [Fraction(0)] * size
    direction[free] = Fraction(1)
    for row, column in enumerate(pivots):
        direction[column] = -matrix[row][free]
    return tuple(direction)


def check_exact_readout_subsets(signs, extra):
    """Find sharp leakage factors for every nonempty set of exact readouts."""
    exterior = (3, 7, 11, 12, 13, 14, 15)

    def repeats_an_axis(pairs):
        return any(len({pair[side] for pair in pairs}) < len(pairs) for side in (0, 1))

    checked = 0
    for count in range(1, len(extra)):
        for observed in combinations(extra, count):
            hidden = tuple(key for key in extra if key not in observed)
            cell_signs = tuple(zip(*(signs[key] for key in hidden)))
            directions = {
                kernel_direction(tuple(cell_signs[i] for i in zeros), len(hidden))
                for zeros in combinations(exterior, len(hidden) - 1)
            } - {None}
            best_factor = Fraction(0)
            best_difference = ()
            for direction in directions:
                difference = tuple(sum(x * sign for x, sign in zip(direction, cell))
                                   for cell in cell_signs)
                exterior_weight = sum(abs(difference[i]) for i in exterior) + abs(difference[15])
                assert exterior_weight > 0
                factor = sum(map(abs, difference)) / exterior_weight
                if factor > best_factor:
                    best_factor, best_difference = factor, difference
            if count == 1 or (count == 2 and repeats_an_axis(observed)):
                assert best_factor == 6
            elif count == 2 or repeats_an_axis(hidden):
                assert best_factor == 4
            else:
                assert best_factor == 2

            positive_mass = sum(max(entry, 0) for entry in best_difference)
            for limit in map(Fraction, (0, "1/48", "1/6", "1/4", "1/2", 1)):
                distance = min(1, best_factor * limit)
                difference = tuple(distance * entry / positive_mass for entry in best_difference)
                first = [max(entry, 0) for entry in difference]
                second = [max(-entry, 0) for entry in difference]
                first[0] += 1 - distance
                second[0] += 1 - distance
                assert sum(first) == sum(second) == 1
                p, r, q = coupling["marginals"](tuple(tuple(first[i:i + 4]) for i in range(0, 16, 4)))
                assert (p, r, q) == coupling["marginals"](
                    tuple(tuple(second[i:i + 4]) for i in range(0, 16, 4)))
                assert sum(map(abs, difference)) / 2 == distance
                assert p[3] + r[3] == distance / best_factor <= limit
                assert all(sum(entry * sign for entry, sign in zip(difference, signs[key])) == 0
                           for key in observed)
            checked += 1
    print(f"exact Pauli readout subsets: {checked} proper nonempty subsets, "
          "best factors 6, 4, 2, 2, 2, 0 for one through six readings")


def check_cyclic_readout_calibration(signs, extra):
    """Certify noisy calibration for either directed cycle of three readings."""
    exterior = (3, 7, 11, 12, 13, 14, 15)
    cell_signs = tuple(zip(*(signs[key] for key in extra)))
    triangle = tuple(map(Fraction, (0, -1, 1, 0, 1, 0, -1, 0, -1, 1, 0, 0, 0, 0, 0, 0)))
    leakage = tuple(Fraction(x - y, 2) for x, y in zip(signs[1, 3], signs[2, 1]))
    assert all(a * b >= 0 for a, b in zip(triangle, leakage))
    probes = (Fraction(0), Fraction(1, 48), Fraction(1, 4), Fraction(1, 2), Fraction(1))

    def readout_gap(table, measured):
        return max(abs(sum(value * sign for value, sign in zip(table, signs[extra[k]])))
                   for k in measured)

    def exterior_weight(table):
        return sum(abs(table[i]) for i in exterior) + abs(table[15])

    rays_checked = 0
    witnesses_checked = 0
    for measured in ((0, 3, 4), (1, 2, 5)):
        for largest in measured:
            planes = [cell_signs[i] for i in exterior]
            planes += [tuple(int(k == largest) + sign * int(k == other) for k in range(6))
                       for other in measured if other != largest for sign in (-1, 1)]
            directions = {kernel_direction(rows, 6) for rows in combinations(planes, 5)} - {None}
            for direction in sorted(directions):
                if abs(direction[largest]) != max(abs(direction[k]) for k in measured):
                    continue
                table = tuple(sum(c * sign for c, sign in zip(direction, cell)) for cell in cell_signs)
                distance = sum(map(abs, table)) / 2
                delta = readout_gap(table, measured)
                assert distance <= Fraction(3, 4) * delta + exterior_weight(table)
                rays_checked += 1

        direction = leakage if measured == (0, 3, 4) else tuple(leakage[4*j + i]
                                                                 for i, j in product(range(4), repeat=2))
        assert readout_gap(triangle, measured) == 4
        assert readout_gap(direction, measured) == 0
        assert sum(map(abs, direction)) == 8
        assert exterior_weight(direction) == 4
        for delta, limit in product((*probes, Fraction(4, 3), Fraction(2)), probes):
            triangle_mass = min(1, Fraction(3, 4) * delta)
            leakage_mass = min(1 - triangle_mass, 2 * limit)
            signed_direction = direction if measured == (0, 3, 4) else tuple(-x for x in direction)
            difference = tuple(triangle_mass * a / 3 + leakage_mass * b / 4
                               for a, b in zip(triangle, signed_direction))
            distance = min(1, Fraction(3, 4) * delta + 2 * limit)
            first = [max(x, 0) for x in difference]
            second = [max(-x, 0) for x in difference]
            first[0] += 1 - distance
            second[0] += 1 - distance
            assert sum(first) == sum(second) == 1
            p, r, q = coupling["marginals"](tuple(tuple(first[i:i + 4]) for i in range(0, 16, 4)))
            assert (p, r, q) == coupling["marginals"](
                tuple(tuple(second[i:i + 4]) for i in range(0, 16, 4)))
            assert p[3] + r[3] == leakage_mass / 2 <= limit
            assert readout_gap(difference, measured) == Fraction(4, 3) * triangle_mass <= delta
            assert sum(map(abs, difference)) / 2 == distance
            witnesses_checked += 1
    print(f"cyclic Pauli readout calibration: {rays_checked} rays and {witnesses_checked} witnesses, "
          "sharp factors 3/4 and 2")


def check_cyclic_fixed_law_diameter(signs, extra):
    """Replay the exact cyclic diameter with all three common laws prescribed."""
    cells = coupling["CELLS"]
    cuts = coupling["CUTS"]
    uniform = (Fraction(1, 4),) * 4
    label_blocks = [tuple(index for index, (i, j) in enumerate(cells)
                          if (i, j, i ^ j)[axis] == label)
                    for axis, label in product(range(3), range(4))]
    cut_blocks = [tuple(index for index, (i, j) in enumerate(cells)
                        if (i in cut, j in cut) == bin_labels)
                  for cut in cuts for bin_labels in product((False, True), repeat=2)]
    blocks = label_blocks + cut_blocks

    def laws_of(entries):
        return coupling["marginals"](tuple(entries[i:i + 4] for i in range(0, 16, 4)))

    # Independent exact controls: neither the cut cells nor the individual atoms suffice alone.
    outside = cut_blocks[0]
    atom_limited = tuple(Fraction(i != 0, 12) for i, _ in cells)
    cut_limited = tuple(Fraction(index not in outside, 12) for index in range(16))
    mixed = tuple(Fraction(3, 5) * entry + Fraction(1, 40) for entry in cut_limited)
    assert min(sum(atom_limited[index] for index in block) for block in cut_blocks) == Fraction(1, 6)
    assert min(sum(laws_of(cut_limited), ())) == Fraction(1, 6)
    assert min(sum(laws_of(mixed), ())) == Fraction(1, 5)
    assert min(sum(mixed[index] for index in block) for block in cut_blocks) == Fraction(1, 10)

    law_samples = {laws_of(entries) for entries in (atom_limited, cut_limited, mixed)}
    law_samples.add((uniform,) * 3)
    for count in range(1, 4):
        for support in combinations_with_replacement(range(16), count):
            law_samples.add(laws_of(tuple(Fraction(support.count(index), count) for index in range(16))))

    directions_checked = 0
    witnesses_checked = 0
    for selected in ((0, 3, 4), (1, 2, 5)):
        hidden = [signs[key] for index, key in enumerate(extra) if index not in selected]
        for coefficients in product(range(-2, 3), repeat=3):
            direction = tuple(sum(c * sign for c, sign in zip(coefficients, column))
                              for column in zip(*hidden))
            positive_sum = sum(max(entry, 0) for entry in direction)
            for block in blocks:
                assert 4 * sum(max(direction[index], 0) for index in block) == positive_sum
                assert 4 * sum(max(-direction[index], 0) for index in block) == positive_sum
            directions_checked += 1

        split = hidden[0]
        for laws in sorted(law_samples):
            slacks = coupling["facet_slacks"](sum(laws, ()), 1)
            cell_masses = tuple(slack / 2 for slack in slacks[12:])
            diameter = 4 * min(*slacks[:12], *cell_masses)
            original = sum(coupling["reconstruct"](*laws), ())
            assert diameter == 4 * min(sum(original[index] for index in block) for block in blocks)

            residual_mass = 1 - diameter
            if residual_mass:
                residual_laws = tuple(tuple((value - diameter / 4) / residual_mass for value in law)
                                      for law in laws)
                padding = tuple(residual_mass * entry
                                for row in coupling["reconstruct"](*residual_laws) for entry in row)
            else:
                assert laws == (uniform,) * 3
                padding = (Fraction(0),) * 16
            left = tuple(pad + diameter * (sign == 1) / 8 for pad, sign in zip(padding, split))
            right = tuple(pad + diameter * (sign == -1) / 8 for pad, sign in zip(padding, split))
            assert all(entry >= 0 for entry in left + right)
            assert laws_of(left) == laws_of(right) == laws
            difference = tuple(a - b for a, b in zip(left, right))
            assert all(sum(sign * value for sign, value in zip(signs[extra[k]], difference)) == 0
                       for k in selected)
            assert sum(map(abs, difference)) / 2 == diameter
            witnesses_checked += 1
    print(f"fixed-law cyclic Pauli diameter: {directions_checked} signed directions and "
          f"{witnesses_checked} exact attaining pairs")


def check_fixed_cycle_fibers(signs, extra, law_coefficients, invert_coefficients):
    """Check compatibility, the simplex and the sharp diameter from the exact record."""
    cells = coupling["CELLS"]
    uniform = (Fraction(1, 16),) * 16
    sample_tables = {uniform, tuple(Fraction(i + 1, 136) for i in range(16))}
    for support in combinations_with_replacement(range(16), 3):
        sample_tables.add(tuple(Fraction(support.count(index), 3) for index in range(16)))

    def laws(entries):
        matrix = tuple(entries[offset:offset + 4] for offset in range(0, 16, 4))
        return coupling["marginals"](matrix)

    fibers_checked = 0
    corner_pair_checks = 0
    incompatible_checked = 0
    for selected in ((0, 3, 4), (1, 2, 5)):
        observed_keys = tuple(extra[k] for k in selected)
        observed = [signs[key] for key in observed_keys]
        assert set(zip(*observed)) == {(a, b, a * b) for a, b in product((-1, 1), repeat=2)}
        hidden = [signs[key] for index, key in enumerate(extra) if index not in selected]
        cell_blocks = tuple(zip(*hidden))
        blocks = sorted(set(cell_blocks))
        assert len(blocks) == 4
        memberships = {key: tuple(i for i, pattern in enumerate(cell_blocks) if pattern == key)
                       for key in blocks}
        assert all(len(group) == 4 for group in memberships.values())
        for group in memberships.values():
            assert {cells[index][0] for index in group} == set(range(4))
            assert {cells[index][1] for index in group} == set(range(4))
            assert {cells[index][0] ^ cells[index][1] for index in group} == set(range(4))
            assert all(sum(character[index] for index in group) == 0 for character in observed)

        def readouts(entries):
            return tuple(sum(value * sign for value, sign in zip(entries, character))
                         for character in observed)

        def signed_preimage(full_laws, readings):
            known = law_coefficients(full_laws) | dict(zip(observed_keys, readings))
            signed = invert_coefficients(known)
            assert laws(signed) == full_laws and readouts(signed) == readings
            return signed

        def block_minima(entries):
            return {key: min(entries[index] for index in group)
                    for key, group in memberships.items()}

        uniform_laws = laws(uniform)
        point = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
        shifted = (Fraction(0), Fraction(1), Fraction(0), Fraction(0))
        for full_laws, readings in (
            (uniform_laws, (1, 1, -1)),
            ((point, point, shifted), (1, 1, 1)),
            ((point, point, point), (-1, 1, 1)),
        ):
            signed = signed_preimage(full_laws, readings)
            assert sum(block_minima(signed).values()) < 0
            incompatible_checked += 1
        for index, value in enumerate((1, 1, -1)):
            separate_table = tuple(Fraction(sign == value, 8) for sign in observed[index])
            assert laws(separate_table) == uniform_laws
            assert readouts(separate_table)[index] == value

        observed_half = tuple(Fraction(sign == 1, 8) for sign in observed[0])
        assert laws(observed_half) == laws(uniform) and readouts(observed_half) != readouts(uniform)
        assert all(any(observed_half[index] == 0 for index in group)
                   for group in memberships.values())
        for base in sorted(sample_tables | {observed_half}):
            minima = block_minima(base)
            minima_sum = sum(minima.values())
            residual = tuple(value - minima[key] for value, key in zip(base, cell_blocks))
            signed = signed_preimage(laws(base), readouts(base))
            signed_minima = block_minima(signed)
            assert sum(signed_minima.values()) == minima_sum
            assert tuple(value - signed_minima[key] for value, key in zip(signed, cell_blocks)) == residual
            assert sum(residual) == 1 - 4 * minima_sum
            assert (minima_sum == 0) == (base == residual)
            if base == uniform:
                assert 4 * minima_sum == 1
            if base == observed_half:
                assert 4 * minima_sum == 0
            slacks = coupling["facet_slacks"](sum(laws(base), ()), 1)
            assert minima_sum <= min(*slacks[:12], *(slack / 2 for slack in slacks[12:]))

            corners = []
            for key in blocks:
                corner = tuple(value + minima_sum * (block == key)
                               for value, block in zip(residual, cell_blocks))
                assert all(value >= 0 for value in corner)
                assert laws(corner) == laws(base) and readouts(corner) == readouts(base)
                corner_minima = {group_key: min(corner[index] for index in group)
                                 for group_key, group in memberships.items()}
                assert tuple(value - corner_minima[block]
                             for value, block in zip(corner, cell_blocks)) == residual
                corners.append(corner)
            if minima_sum:
                barycentric = tuple(minima[key] / minima_sum for key in blocks)
                assert sum(barycentric) == 1
                assert tuple(sum(weight * value for weight, value in zip(barycentric, column))
                             for column in zip(*corners)) == base
            for left, right in combinations(corners, 2):
                assert sum(abs(a - b) for a, b in zip(left, right)) / 2 == 4 * minima_sum
                corner_pair_checks += 1
            fibers_checked += 1
    print(f"fixed cyclic Pauli fibers: {fibers_checked} exact fibers and {corner_pair_checks} corner-pair checks")
    print(f"cyclic Pauli compatibility: {fibers_checked} records recovered and "
          f"{incompatible_checked} incompatible controls rejected")
    check_uniform_cycle_tolerance()


def check_uniform_cycle_tolerance():
    """Verify the smallest worst-coordinate error needed for compatibility."""
    parity_signs = tuple((a, b, a * b) for a, b in product((-1, 1), repeat=2))
    grid = tuple(Fraction(i, 4) for i in range(-4, 5))

    def slack(signs, readings):
        return 1 + sum(sign * value for sign, value in zip(signs, readings))

    def nearest(readings):
        least_slack, least_signs = min((slack(signs, readings), signs)
                                      for signs in parity_signs)
        tolerance = max(Fraction(0), -least_slack / 3)
        projected = tuple(value + tolerance * sign
                          for value, sign in zip(readings, least_signs))
        return tolerance, projected

    exterior_count = 0
    for readings in product(grid, repeat=3):
        tolerance, projected = nearest(readings)
        assert all(slack(signs, projected) >= 0 for signs in parity_signs)
        assert max(abs(x - y) for x, y in zip(readings, projected)) == tolerance
        violated = [signs for signs in parity_signs if slack(signs, readings) < 0]
        if violated:
            violated_signs, = violated
            # Any compatible triple must raise this slack by the amount certified below.
            assert slack(violated_signs, readings) == -3 * tolerance
            assert slack(violated_signs, projected) == 0
            exterior_count += 1
        else:
            assert tolerance == 0

    extreme = (Fraction(1), Fraction(1), Fraction(-1))
    assert nearest(extreme) == (Fraction(2, 3), tuple(value / 3 for value in extreme))
    print(f"uniform cyclic Pauli tolerance: {len(grid) ** 3} exact records, "
          f"{exterior_count} exterior, sharp extreme radius 2/3")


def cycle_dot(left, right):
    return sum(a * b for a, b in zip(left, right))


@cache
def cycle_plane_intersections(normals):
    def cross(left, right):
        a, b, c = left
        d, e, f = right
        return b * f - c * e, c * d - a * f, a * e - b * d

    intersections = []
    for indices in combinations(range(len(normals)), 3):
        a, b, c = (normals[i] for i in indices)
        cofactors = cross(b, c), cross(c, a), cross(a, b)
        determinant = cycle_dot(a, cofactors[0])
        if determinant:
            sign = 1 if determinant > 0 else -1
            intersections.append((indices, tuple(zip(*cofactors)), sign, abs(determinant)))
    return intersections


def cycle_box_vertex(halfspaces, measured, radius):
    """Find a feasible point by exact intersection of independent boundary planes."""
    planes = {}
    for sign, axis in product((1, -1), range(3)):
        normal = tuple(sign * (k == axis) for k in range(3))
        bound = sign * measured[axis] - radius
        planes[normal] = max(bound, halfspaces.get(normal, bound))
    for normal, bound in halfspaces.items():
        planes.setdefault(normal, bound)
    if all(cycle_dot(normal, measured) >= bound for normal, bound in planes.items()):
        return measured

    denominator = lcm(*(bound.denominator for bound in planes.values()))
    integer_bounds = tuple(int(denominator * bound) for bound in planes.values())
    normals = tuple(planes)
    for indices, cofactors, sign, determinant in cycle_plane_intersections(normals):
        bounds = tuple(integer_bounds[i] for i in indices)
        numerator = tuple(sign * cycle_dot(bounds, row) for row in cofactors)
        if all(cycle_dot(normal, numerator) >= determinant * bound
               for normal, bound in zip(normals, integer_bounds)):
            return tuple(Fraction(value, determinant * denominator) for value in numerator)
    return None


def check_nonuniform_cycle_tolerance(signs, extra, marginals, law_coefficients, invert_coefficients):
    """Check single and paired certificates against an independent primal box search."""
    def probability_table(*rows):
        weights = sum(rows, ())
        total = sum(weights)
        return tuple(Fraction(value, total) for value in weights)

    strict_examples = (
        (probability_table((1, 0, 2, 1), (2, 0, 1, 4), (2, 1, 0, 0), (1, 0, 0, 0)),
         (Fraction(2, 5), Fraction(2, 3)), tuple(Fraction(value, 15) for value in (-1, -5, -1))),
        (probability_table((16, 0, 36, 16), (36, 0, 12, 68), (28, 20, 4, 0), (20, 0, 0, 0)),
         (Fraction(3, 8), Fraction(9, 16)), tuple(Fraction(value, 16) for value in (-1, -7, -1))),
    )
    uniform = (Fraction(1, 16),) * 16
    concentrated = (Fraction(1),) + (Fraction(0),) * 15
    boundary = probability_table((0, 1, 1, 0), (0, 0, 0, 0), (0, 0, 0, 0), (1, 0, 0, 0))
    rng = Random(8453)
    samples = [uniform, concentrated, boundary, *(table for table, _, _ in strict_examples)]
    samples.extend(probability_table(tuple(rng.randrange(10) for _ in range(16))) for _ in range(8))
    forward_controls = {}
    checked = smaller_boxes = improved = 0
    for direction, selected in enumerate(((0, 3, 4), (1, 5, 2))):
        observed_keys = tuple(extra[k] for k in selected)
        observed = tuple(signs[key] for key in observed_keys)
        cell_patterns = tuple(zip(*observed))
        reverse = (1, 5, 2) if direction == 0 else (0, 3, 4)
        hidden_patterns = tuple(zip(*(signs[extra[k]] for k in reverse)))
        blocks = tuple(tuple(i for i, pattern in enumerate(hidden_patterns) if pattern == hidden)
                       for hidden in CHARACTERS)
        assert all({cell_patterns[i] for i in block} == set(CHARACTERS) for block in blocks)
        strict_in_direction = 0
        for base in samples:
            calibration = marginals(base)
            coefficients = law_coefficients(calibration)
            offsets = invert_coefficients(coefficients)
            halfspaces = {}
            for selection in product(*blocks):
                normal = tuple(map(sum, zip(*(cell_patterns[i] for i in selection))))
                bound = -16 * sum(offsets[i] for i in selection)
                halfspaces[normal] = max(bound, halfspaces.get(normal, bound))
            assert len(halfspaces) == 35 and halfspaces.pop((0, 0, 0)) <= 0

            combined = {}
            axis_pairs = []
            for (a, b), (c, d) in combinations(halfspaces.items(), 2):
                sum_normal = tuple(x + y for x, y in zip(a, c))
                if sum(coordinate != 0 for coordinate in sum_normal) == 1:
                    axis_pairs.append((sum_normal, b + d))
                for ai, ci in zip(a, c):
                    if ai * ci >= 0:
                        continue
                    normal = tuple(abs(ci) * aj + abs(ai) * cj for aj, cj in zip(a, c))
                    bound = abs(ci) * b + abs(ai) * d
                    if any(normal):
                        combined[normal] = max(bound, combined.get(normal, bound))
                    else:
                        assert bound <= 0
            assert len(axis_pairs) == 48

            measurements = (
                tuple(cycle_dot(base, signs_for_axis) for signs_for_axis in observed),
                (0, -1, 0), (1, 1, -1), (-1, 1, 1),
                tuple(Fraction(rng.randrange(-8, 9), 8) for _ in range(3)),
            )
            for readings in measurements:
                measured = tuple(map(Fraction, readings))

                def violation(normal, bound):
                    return (bound - cycle_dot(normal, measured)) / sum(map(abs, normal))

                single = max(Fraction(0), *(violation(a, b) for a, b in halfspaces.items()))
                radius = max(single, *(violation(a, b) for a, b in combined.items()))
                axis_radius = max(single, *(violation(a, b) for a, b in axis_pairs))
                assert axis_radius == radius
                vertex = cycle_box_vertex(halfspaces, measured, axis_radius)
                assert vertex is not None
                assert max(abs(a - b) for a, b in zip(vertex, measured)) == radius
                if radius:
                    assert cycle_box_vertex(halfspaces, measured, radius * Fraction(99, 100)) is None
                    smaller_boxes += 1

                signed = invert_coefficients(coefficients | dict(zip(observed_keys, vertex)))
                minima = [min(signed[i] for i in block) for block in blocks]
                assert sum(minima) >= 0
                table = list(signed)
                for block, minimum in zip(blocks, minima):
                    for i in block:
                        table[i] -= minimum
                for i in blocks[0]:
                    table[i] += sum(minima)
                assert min(table) >= 0 and marginals(table) == calibration
                assert tuple(cycle_dot(table, signs_for_axis) for signs_for_axis in observed) == vertex
                if direction == 0 and measured == (0, -1, 0):
                    forward_controls[base] = single, radius
                checked += 1
                strict_in_direction += radius > single
        assert strict_in_direction > 0
        improved += strict_in_direction

    for base, expected, witness in strict_examples:
        assert forward_controls[base] == expected
        assert tuple(cycle_dot(base, signs[extra[k]]) for k in (0, 3, 4)) == witness
        assert max(abs(a - b) for a, b in zip(witness, (0, -1, 0))) == expected[1]
    print(f"nonuniform cyclic Pauli tolerance: {checked} exact attaining tables, "
          f"{smaller_boxes} smaller boxes infeasible, {improved} strict paired improvements")
    controls = ", ".join(f"{single} to {radius}" for single, radius in
                         (forward_controls[base] for base, _, _ in strict_examples))
    print(f"nonuniform cyclic Pauli necessity controls: {controls}")
    print(f"equal-weight cyclic Pauli axis pairs: {checked} radii agree, {len(axis_pairs)} pairs per calibration")


def check_cyclic_pattern_mass(signs, extra):
    """Certify the sharp mass of each observed sign pattern at fixed laws."""
    vertices = coupling["VERTICES"]
    vertex_slacks = coupling["VERTEX_SLACKS"]
    groups = []
    for selected in ((0, 3, 4), (1, 5, 2)):
        patterns = tuple(zip(*(signs[extra[k]] for k in selected)))
        for pattern in CHARACTERS:
            group = frozenset(i for i, signs_at_cell in enumerate(patterns)
                              if signs_at_cell == pattern)
            assert len(group) == 4
            # Every atomic or binary cut cell meets this pattern at one joint cell.
            assert all(sum(vertex_slacks[i][facet] > 0 for i in group) == 1
                       for facet in range(len(vertex_slacks[0])))
            groups.append(group)

    def attaining_mass(point, group):
        slacks = coupling["facet_slacks"](point, 1)
        caps = {i: min(slack / incidence
                      for slack, incidence in zip(slacks, vertex_slacks[i]) if incidence)
                for i in group}
        mass = sum(caps.values())
        remaining_mass = 1 - mass
        assert remaining_mass >= 0
        residual = tuple(value - sum(caps[i] * vertices[i][coordinate] for i in group)
                         for coordinate, value in enumerate(point))
        assert min(coupling["facet_slacks"](residual, remaining_mass)) >= 0
        if remaining_mass:
            normalized = tuple(value / remaining_mass for value in residual)
            padding = sum(coupling["reconstruct"](normalized[:4], normalized[4:8], normalized[8:]), ())
        else:
            assert not any(residual)
            padding = (0,) * len(vertices)
        entries = tuple(caps.get(i, 0) + remaining_mass * value for i, value in enumerate(padding))
        table = tuple(entries[i:i + 4] for i in range(0, 16, 4))
        assert all(value >= 0 for value in entries)
        assert sum(coupling["marginals"](table), ()) == point
        assert sum(entries[i] for i in group) == mass
        return mass

    # Enumerate tables on the doubled grid independently of the cut formulas.
    comparisons = 0
    for denominator in (1, 2, 3):
        grid = 2 * denominator
        maxima = {}
        for support in combinations_with_replacement(range(16), grid):
            counts = coupling["count_laws"](support)
            if any(count % 2 for count in counts):
                continue
            best = maxima.setdefault(counts, [0] * len(groups))
            for index, group in enumerate(groups):
                best[index] = max(best[index], sum(cell in group for cell in support))
        for counts, best in maxima.items():
            point = tuple(Fraction(count, grid) for count in counts)
            assert [attaining_mass(point, group) for group in groups] == [
                Fraction(count, grid) for count in best
            ]
            comparisons += len(groups)

    # The all-positive sign pattern has mass zero although atoms allow 1/3.
    counts = coupling["count_laws"]((1, 2, 12))
    boundary = tuple(Fraction(count, 3) for count in counts)
    atom_only = sum(min(value for value, incidence in zip(boundary, vertices[i]) if incidence)
                    for i in groups[0])
    assert atom_only == Fraction(1, 3)
    assert attaining_mass(boundary, groups[0]) == 0
    # A half mixture with the uniform laws gives full support and optimum 1/2.
    interior = tuple(value / 2 + Fraction(1, 8) for value in boundary)
    assert all(attaining_mass(interior, groups[index]) == Fraction(1, 2) for index in (0, 4))
    print(f"cyclic Pauli pattern mass: {comparisons:,} exact comparisons, "
          "atom-only bound 1/3 versus optimum 0, full-support optimum 1/2")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("weights", nargs="*", metavar="WEIGHT",
                        help="Four rational weights for p and four for r. Omit to replay the checks.")
    args = parser.parse_args()
    if not args.weights:
        check_examples()
        check_calibration_gaps()
        check_setting_dependence()
        check_xor_drift()
        check_three_label_face()
        check_three_label_circulation()
        check_joint_character_readout()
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
