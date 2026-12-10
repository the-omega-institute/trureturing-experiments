"""Exact schedule and finite-sample radius checks for signed phase readouts."""

from fractions import Fraction
from itertools import combinations, product
from math import isqrt, prod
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


WITNESS_SHOTS = 6000
WITNESS_MASS = Fraction(8, 25)
WITNESS_SCALE = Fraction(5, 2)
WITNESS_MEAN_SLACK = Fraction(33, 1000)
WITNESS_LOG = Fraction(371, 100)
WITNESS_SHOT_BOUND = WITNESS_SCALE * (1 + WITNESS_MASS) / WITNESS_SHOTS


def fixed_witness_interval(counts_by_midpoint):
    """Return the raw center, variance cap and outward-rounded radius."""
    if len(counts_by_midpoint) != 5:
        raise ValueError("Supply five (+1, -1, 0) count triples in midpoint order.")
    means = []
    for counts in counts_by_midpoint:
        if (len(counts) != 3 or any(type(count) is not int or count < 0 for count in counts)
                or sum(counts) != WITNESS_SHOTS):
            raise ValueError("Each count triple must have 6000 nonnegative integer counts in total.")
        plus, minus, _ = counts
        means.append(Fraction(plus - minus, WITNESS_SHOTS))

    center = 1 + WITNESS_SCALE * sum(means)
    lower = [min(WITNESS_MASS, max(0, abs(mean) - WITNESS_MEAN_SLACK)) for mean in means]
    variance_cap = (10 - WITNESS_SCALE**2 * sum(value**2 for value in lower)) / WITNESS_SHOTS
    radicand = 2 * WITNESS_LOG * variance_cap
    scale = 10**6
    scaled = radicand * scale**2
    index = isqrt(scaled.numerator // scaled.denominator)
    index += int(index**2 < scaled)
    radius = Fraction(index, scale) + WITNESS_SHOT_BOUND * WITNESS_LOG / 3
    return center, variance_cap, radius


def check_fixed_witness():
    shots, h = WITNESS_SHOTS, WITNESS_MASS
    assert 25 * shots == 150_000 and 5 * shots == 30_000
    assert 5 * WITNESS_SCALE**2 * h == 10
    assert WITNESS_SHOT_BOUND == Fraction(11, 20000)
    addend = WITNESS_SHOT_BOUND * WITNESS_LOG / 3
    assert addend == Fraction(4081, 6000000)
    mean_log = Fraction(93, 10)
    mean_linear = (1 + h) * mean_log / (3 * shots)
    assert WITNESS_MEAN_SLACK > mean_linear
    assert (WITNESS_MEAN_SLACK - mean_linear)**2 > 2 * h * mean_log / shots
    assert log_bounds(10000)[1] < mean_log
    assert log_bounds(Fraction(2000, 49))[1] < WITNESS_LOG

    # Contract the exact aligned vector against each of the 100 odd generators.
    def j(pair, i, k):
        return int((i, k) == pair) - int((k, i) == pair)

    for p, other in product(PAIRS, repeat=2):
        contraction = Fraction(sum(j(p, i, k) * j(other, i, k)
                                   for i, k in product(LABELS, repeat=2)), 5)
        assert contraction == Fraction(2, 5) * (p == other)
    assert WITNESS_SCALE == Fraction(2, 5) * Fraction(25, 4)
    assert WITNESS_SCALE / 25 == Fraction(1, 10)

    readout = run_path(str(Path(__file__).with_name("flat-product-phase-readout.py")))
    gram = readout["graph_state"](Fraction(1, 3), readout["constant_sign"])
    pt = readout["transpose_second"](gram)
    cell = readout["cell"]
    true_witness = Fraction(sum(pt[cell(i, i)][cell(k, k)]
                                for i, k in product(LABELS, repeat=2)), 5)
    assert true_witness == -Fraction(1, 3)
    expected_triple = (640, 1280, 4080)
    quad = readout["QUADRATURE"]
    for b in LABELS:
        matching = [p for p in PAIRS if midpoint(p) == b]
        assert len(matching) == 2
        plus, minus = (
            sum(readout["raw_probability"](gram, p, p, s, t, quad, quad) / 25
                for p in matching for s, t in product((-1, 1), repeat=2) if s * t == sign)
            for sign in (1, -1)
        )
        assert plus + minus == h
        assert (plus, minus, 1 - h) == tuple(Fraction(c, shots) for c in expected_triple)
    true_mean = Fraction(expected_triple[0] - expected_triple[1], shots)
    assert 1 + WITNESS_SCALE * 5 * true_mean == true_witness
    assert (10 - WITNESS_SCALE**2 * 5 * true_mean**2) / shots == Fraction(434, 45 * shots)

    balanced = (960, 960, 4080)
    records = [
        (expected_triple,) * 5,
        ((480, 1440, 4080),) * 2 + (expected_triple,) * 2 + (balanced,),
        (balanced,) * 5,
        ((shots, 0, 0),) * 5,
    ]
    results = [fixed_witness_interval(record) for record in records]
    for _, variance_cap, radius in results:
        root = radius - addend
        radicand = 2 * WITNESS_LOG * variance_cap
        assert (root - Fraction(1, 10**6))**2 < radicand <= root**2
    center, cap, radius = results[0]
    assert center == true_witness and cap == Fraction(2831159, 1728000000)
    assert (center - radius, center + radius) == (-Fraction(177709, 400000), -Fraction(266873, 1200000))
    assert results[1][0] == center and results[1][2] == Fraction(662269, 6000000) < radius
    assert results[2][1] == Fraction(10, shots)
    assert results[2][2] == Fraction(671317, 6000000) < Fraction(9, 80)
    assert results[3][1] == Fraction(34, 5 * shots)
    assert true_witness + 2 * Fraction(9, 80) == -Fraction(13, 120)
    print("Fixed aligned witness coefficients, 95 percent radius and fixture counts verified.")

def check_switch_orbit_identification():
    readout = run_path(str(Path(__file__).with_name("flat-product-phase-readout.py")))
    raw_probability = readout["raw_probability"]
    identity = readout["identity"]
    cell = readout["cell"]
    phase = readout["QUADRATURE"]
    edges = tuple(combinations(range(4), 2))
    bases = tuple(product(LABELS, repeat=2))
    local_pairs = {b: [edge for edge in PAIRS if midpoint(edge) == b] for b in LABELS}
    extra = tuple(basis for basis in bases if basis[0] != basis[1])
    coupling = Fraction(2, 5)
    state_laws = []

    for ppt, switch in product((False, True), product((-1, 1), repeat=3)):
        vertex_signs = (1, *switch)
        signs = {(i, k): vertex_signs[i] * vertex_signs[k] for i, k in edges}
        if ppt:
            signs[0, 1] *= -1
        raw = identity()
        for (i, k), sign in signs.items():
            a, b = cell(i, i+1), cell(k, k+1)
            c, d = cell(i, k+1), cell(k, i+1)
            raw[a][b] = raw[b][a] = coupling * sign
            raw[c][d] = raw[d][c] = -coupling * sign

        laws = {}
        for a, b in bases:
            law = []
            for left, right in product(local_pairs[a], local_pairs[b]):
                shifted = tuple(i+1 for i in left)
                active = signs.get(left, 0) if right == shifted else 0
                for u, v in product((-1, 1), repeat=2):
                    actual = raw_probability(raw, left, right, u, v, phase, phase) / 25
                    assert actual == (1 - u*v*coupling*active) / 25
                    law.append(actual)
            # One singleton on each side accounts for the nine remaining outcomes.
            for pair in local_pairs[b]:
                assert raw[cell(a, pair[0])][cell(a, pair[1])] == 0
                law.extend((Fraction(1, 25),) * 2)
            for pair in local_pairs[a]:
                assert raw[cell(pair[0], b)][cell(pair[1], b)] == 0
                law.extend((Fraction(1, 25),) * 2)
            law.append(Fraction(raw[cell(a, b)][cell(a, b)], 25))
            assert len(law) == 25 and sum(law) == 1
            laws[a, b] = tuple(law)
        assert all(laws[b, b] == (Fraction(1, 25),) * 25 for b in LABELS)
        state_laws.append((ppt, laws))

    differences = {
        frozenset(basis for basis in extra if left[basis] != right[basis])
        for left_ppt, left in state_laws for right_ppt, right in state_laws
        if left_ppt and not right_ppt
    }
    assert len(differences) == 8
    optimal = {
        schedule for size in range(4) for schedule in combinations(extra, size)
        if all(set(schedule) & difference for difference in differences)
    }
    assert optimal == {
        ((0, 1), (3, 4), (4, 0)),
        ((1, 2), (3, 4), (4, 0)),
        ((2, 3), (3, 4), (4, 0)),
    }
    for schedule in optimal:
        signatures = {tuple(laws[basis] for basis in schedule) for _, laws in state_laws}
        assert len(signatures) == 16
    print("All 16 shift-orbit laws verified, with exactly three optimal triples of extra settings.")


def integer_score_coefficients(low, zero, high, counts):
    coefficients = [1]
    rows = {0: coefficients} if 0 in counts else {}
    denominator = low + zero + high
    for n in range(1, max(counts) + 1):
        next_coefficients = [0] * (2*n + 1)
        for j, weight in enumerate(coefficients):
            next_coefficients[j] += low * weight
            next_coefficients[j+1] += zero * weight
            next_coefficients[j+2] += high * weight
        coefficients = next_coefficients
        assert sum(coefficients) == denominator**n
        if n in counts:
            rows[n] = coefficients
    return rows


def integer_score_statistics(low, zero, high, counts):
    rows = integer_score_coefficients(low, zero, high, counts)
    statistics = []
    for n in counts:
        coefficients = rows[n]
        signed = sum(coefficients[n+1:]) - sum(coefficients[:n])
        tied = coefficients[n]
        near = coefficients[n+1] - coefficients[n-1]
        statistics.append((signed, tied, near))
    return tuple(statistics)


def integer_score_reliabilities(low, zero, high, counts):
    return tuple(signed for signed, _, _ in integer_score_statistics(low, zero, high, counts))


def check_three_setting_minimax_threshold():
    a167, a168 = integer_score_reliabilities(6, 105, 14, (167, 168))
    assert 10 * a167**2 * a168 < 9 * 125**502
    assert 10 * a167 * a168**2 > 9 * 125**503
    print("Three-setting worst-state error crosses 1/20 strictly between 502 and 503 copies.")



def check_triangle_calibration_drift():
    lower = Fraction(74421419721156, 10**19)
    upper = Fraction(74421419721157, 10**19)
    assert 0 < lower < upper < Fraction(4, 125)
    for radius, expected_sign in ((lower, 1), (upper, -1)):
        numerator, denominator = radius.as_integer_ratio()
        weights = (6*denominator + 125*numerator, 105*denominator,
                   14*denominator - 125*numerator)
        a167, a168 = integer_score_reliabilities(*weights, (167, 168))
        gap = 10*a167*a168**2 - 9*(125*denominator)**503
        assert expected_sign * gap > 0

        flip = 125*radius/8
        for sign in (-1, 1):
            before = {(u, v): (1 - Fraction(2, 5)*u*v*sign)/25
                      for u, v in product((-1, 1), repeat=2)}
            after = {(u, v): (1-flip)*probability + flip*before[-u, v]
                     for (u, v), probability in before.items()}
            assert sum(abs(after[outcome]-old) for outcome, old in before.items())/2 == radius
            low = sum(probability for (u, v), probability in after.items() if u*v*sign == 1)
            high = sum(probability for (u, v), probability in after.items() if u*v*sign == -1)
            assert (low, 1-low-high, high) == (Fraction(6, 125)+radius,
                                              Fraction(105, 125), Fraction(14, 125)-radius)
    print("The 503-shot triangle TV cutoff lies strictly between the two rational endpoints.")



def check_adaptive_triangle_allocation():
    a165, a166, a167 = integer_score_statistics(6, 105, 14, (165, 166, 167))
    pilot = (a165, a166, a166)
    signed = tuple(row[0] for row in pilot)
    tied = tuple(row[1] for row in pilot)
    near = tuple(row[2] for row in pilot)
    pilot_product = prod(signed)
    one_tie = sum(tied[i]*prod(signed[j] for j in range(3) if j != i) for i in range(3))
    two_ties = sum(signed[i]*prod(tied[j] for j in range(3) if j != i) for i in range(3))
    no_tie_near = pilot_product - prod(a - c for a, c in zip(signed, near, strict=True))
    reliability = 125**2*pilot_product + 1840*one_tie + 64*two_ties + 168*no_tie_near
    total = 125**499
    assert 10*reliability > 9*total
    error = Fraction(total - reliability, 2*total)
    assert Fraction(4994042660279230, 10**17) < error < Fraction(4994042660279231, 10**17)

    r = Fraction(a167[0], 125**167)
    first_increment = Fraction(8*a167[1], 125**168)
    assert 0 < first_increment < r
    fixed_reliability = r*(r + first_increment)**2
    adaptive_reliability = r**3 + 3*r**2*first_increment
    assert adaptive_reliability - fixed_reliability == r*first_increment*(r-first_increment) > 0
    print("The 499-copy adaptive experiment has exact worst-state risk below 1/20.")



def check_score_binned_adaptive_allocation():
    def bayes_masses(pilot_count, continuation_count, rows):
        pilot = rows[pilot_count]
        tail = sum(pilot[pilot_count+s] - pilot[pilot_count-s]
                   for s in range(continuation_count, pilot_count+1))
        table = []
        for k in range(continuation_count+1):
            continuation = rows[k]
            row = []
            for s in range(continuation_count):
                difference = sum(abs(pilot[pilot_count+s]*continuation[k+x]
                                     - pilot[pilot_count-s]*continuation[k-x])
                                 for x in range(-k, k+1))
                if s == 0:
                    assert difference % 2 == 0
                    difference //= 2
                row.append(difference)
            row.append(tail * 125**k)
            combined = rows[pilot_count+k]
            center = pilot_count+k
            assert sum(row) == sum(combined[center+1:]) - sum(combined[:center])
            table.append(row)
        return table

    cases = (
        ((164, 165, 165), 3, 4994404889780859),
        ((158, 158, 158), 10, 4977018722380556),
        ((115, 116, 116), 60, 4985471722855442),
    )
    for counts, h, lower in cases:
        assert counts[1] == counts[2]
        required = set(range(h+1))
        required.update(n+k for n in counts for k in range(h+1))
        rows = integer_score_coefficients(6, 105, 14, required)
        first = bayes_masses(counts[0], h, rows)
        paired = bayes_masses(counts[1], h, rows)
        reliability = 0
        for t in range(h+1):
            for u in range(t, h+1):
                pair_maxima = [max(paired[j][t]*paired[budget-j][u]
                                   for j in range(budget+1))
                               for budget in range(h+1)]
                for s in range(h+1):
                    best = max(first[k][s]*pair_maxima[h-k] for k in range(h+1))
                    reliability += (1 + (t != u))*best
        total = 125**(sum(counts)+h)
        assert 10*reliability > 9*total
        assert lower*2*total < (total-reliability)*10**17 < (lower+1)*2*total
    print("Exact pilot-bin allocation certificates pass at 497, 484 and 407 copies.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    check_score_schedule()
    check_conjugate_scores_and_pilot()
    check_exact_flat_radii()
    check_fixture_copy_counts()
    check_fixed_witness()
    check_switch_orbit_identification()
    check_three_setting_minimax_threshold()
    check_triangle_calibration_drift()
    check_adaptive_triangle_allocation()
    check_score_binned_adaptive_allocation()
