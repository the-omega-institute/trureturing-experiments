"""Exact Neyman–Pearson transfer for the R113 stationary comparison laws."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb

SHOTS = 279
ROW_DENOMINATOR = 10**14
TARGET = Fraction(1, 20)
TARGET_RADIUS = Fraction(6153, 125000000)
REFERENCE_RADIUS = Fraction(5280912573, 10**14)
REFERENCE_LOWER = TARGET + Fraction(
    4077604583422684666066025840905134293,
    5459055654197309867032576000000000000000000000000000,
)
GRID = 10**18

# Prior masses are over the z strata. Each stratum still has 8 fixtures.
DIRECTIONS = {
    "uniform": (1, ((1, 1),), (34, 22, 0)),
    "tilted_z": (20000, ((9999, 10000), (10001, 10000)), (21, 18, 1)),
}


def row(k, radius):
    if k == 0:
        return (Fraction(0), Fraction(0), Fraction(1))
    return (
        k * Fraction(14, 125) - radius,
        k * Fraction(6, 125) + radius,
        1 - k * Fraction(20, 125),
    )


def row_ratios(k):
    return tuple(
        (p, q / p)
        for p, q in zip(row(k, TARGET_RADIUS), row(k, REFERENCE_RADIUS))
        if p
    )


def check_row_convex_order():
    distributions = [row_ratios(k) for k in range(3)]
    for law in distributions:
        assert sum(p for p, ratio in law) == 1
        assert sum(p * ratio for p, ratio in law) == 1
    knots = sorted({ratio for law in distributions for p, ratio in law})

    def call(law, threshold):
        return sum(p * max(0, ratio - threshold) for p, ratio in law)

    # Each call is affine between these knots. Beyond them, equal means
    # and unit mass give equality in either outer interval.
    for knot in knots:
        assert call(distributions[1], knot) >= call(distributions[0], knot)
        assert call(distributions[1], knot) >= call(distributions[2], knot)
    return [str(knot) for knot in knots]


def integer_row(radius):
    integers = [p * ROW_DENOMINATOR for p in row(1, radius)]
    assert all(p.denominator == 1 for p in integers)
    assert sum(integers) == ROW_DENOMINATOR
    return [int(p) for p in integers]


def truncated_decimal(value):
    scaled = value * GRID
    floor = scaled.numerator // scaled.denominator
    return Fraction(floor, GRID), Fraction(floor + 1, GRID)


def decimal_display(value):
    with localcontext() as context:
        context.prec = 60
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def certify(name, old_bounds, p_row, q_row):
    prior_denominator, priors, pivot = DIRECTIONS[name]
    assert sum(p for p, q in priors) == sum(q for p, q in priors) == prior_denominator
    shared_denominator = prior_denominator * ROW_DENOMINATOR**SHOTS
    p_powers = [[number**i for i in range(SHOTS + 1)] for number in p_row]
    q_powers = [[number**i for i in range(SHOTS + 1)] for number in q_row]

    def row_weights(i, j):
        neutral = SHOTS - i - j
        p = p_powers[0][i] * p_powers[1][j] * p_powers[2][neutral]
        q = q_powers[0][i] * q_powers[1][j] * q_powers[2][neutral]
        return p, q

    pi, pj, prior_index = pivot
    pivot_p, pivot_q = row_weights(pi, pj)
    prior_p, prior_q = priors[prior_index]
    threshold = Fraction(prior_q * pivot_q, prior_p * pivot_p)

    p_above = q_above = q_equal = p_equal = p_all = q_all = 0
    above_states = equal_states = 0
    choose_agreements = [comb(SHOTS, i) for i in range(SHOTS + 1)]
    for i in range(SHOTS + 1):
        choose_disagreements = 1
        for j in range(SHOTS + 1 - i):
            p_row_weight, q_row_weight = row_weights(i, j)
            multiplicity = choose_agreements[i] * choose_disagreements
            p_mass = multiplicity * p_row_weight
            q_mass = multiplicity * q_row_weight
            p_all += p_mass
            q_all += q_mass
            for prior_p, prior_q in priors:
                p = prior_p * p_mass
                q = prior_q * q_mass
                cmp = q * threshold.denominator - p * threshold.numerator
                if cmp > 0:
                    p_above += p
                    q_above += q
                    above_states += 1
                elif cmp == 0:
                    p_equal += p
                    q_equal += q
                    equal_states += 1
            choose_disagreements = choose_disagreements * (SHOTS - i - j) // (j + 1)

    assert prior_denominator * p_all == prior_denominator * q_all == shared_denominator
    p_tail = Fraction(p_above, shared_denominator)
    q_tail = Fraction(q_above, shared_denominator)
    q_tie = Fraction(q_equal, shared_denominator)
    assert q_tie == threshold * Fraction(p_equal, shared_denominator)
    assert q_tail < REFERENCE_LOWER < q_tail + q_tie
    relaxed_minimum = p_tail + (REFERENCE_LOWER - q_tail) / threshold
    hinge = q_tail - threshold * p_tail
    assert hinge >= 0
    assert relaxed_minimum == (REFERENCE_LOWER - hinge) / threshold

    floor, ceiling = truncated_decimal(relaxed_minimum)
    old_grid = Fraction(old_bounds[name]["strict_support_lower"])
    old_chi2 = Fraction(old_bounds[name]["joint_chi2_upper"])
    assert old_grid < floor < relaxed_minimum < ceiling < TARGET
    # The improvement also holds over the unrounded R113 chi-square root.
    assert floor < REFERENCE_LOWER < Fraction(1, 2)
    assert (REFERENCE_LOWER - floor)**2 < floor * (1 - floor) * old_chi2
    return {
        "threshold_pivot_agree_disagree_prior_index": pivot,
        "threshold_formula": "prior_Q/prior_P * (q_agree/p_agree)^agree * (q_disagree/p_disagree)^disagree",
        "threshold_decimal": decimal_display(threshold),
        "prior_denominator": prior_denominator,
        "prior_numerators_P_Q_by_stratum": priors,
        "tail_mass_denominator_formula": f"{prior_denominator} * (10^14)^279",
        "strict_tail_numerator_P": str(p_above),
        "strict_tail_numerator_Q": str(q_above),
        "tie_numerator_Q": str(q_equal),
        "terminal_states": len(priors) * comb(SHOTS + 2, 2),
        "strict_tail_states": above_states,
        "tie_states": equal_states,
        "exact_minimum_formula": "P(Z>t) + (reference_lower - Q(Z>t))/t",
        "strict_enclosure_of_exact_relaxed_minimum": [str(floor), str(ceiling)],
        "strict_support_lower_decimal": decimal_display(floor),
        "exact_relaxed_minimum_decimal_approximation": decimal_display(relaxed_minimum),
        "improvement_over_published_R113_at_least": str(floor - old_grid),
        "improvement_over_unrounded_R113_chi_square_root_checked": True,
        "exact_relaxed_minimum_strictly_below_target_checked": True,
    }


def verify_lattice(reference, reference_lower, support_bounds):
    assert REFERENCE_RADIUS == reference
    assert REFERENCE_LOWER == reference_lower
    p_row = integer_row(TARGET_RADIUS)
    q_row = integer_row(REFERENCE_RADIUS)
    check_row_convex_order()
    return {
        name: certify(name, support_bounds, p_row, q_row)
        for name in DIRECTIONS
    }
