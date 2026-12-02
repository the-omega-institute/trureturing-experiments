"""Minimum fair-bit budget and the counts forced on every optimal five-bit selection.

From the replay directory, use python-flint 0.9.0 and run
    python3 native-binary-decisions/shell_triangle_preselection_bits.py .
"""

from fractions import Fraction
from math import lcm

import shell_triangle_fair_budget as bounds
from shell_triangle_count_bits import conditional_readings, MAX_EXPOSURES


def check_five_bit_counts(settings):
    """Bound the ticket counts and their lengths for every passing five-bit menu."""
    # Each row bounds L from above and D from below, in exact half-window units.
    assert set(settings) == {17, 18, 19}
    max_l = {k: max(score for _, score, _ in rows) for k, rows in settings.items()}
    min_d = {k: min(excess for _, _, excess in rows) for k, rows in settings.items()}
    survivors = []
    for n17 in range(33):
        for n19 in range(33 - n17):
            counts = {17: n17, 18: 32 - n17 - n19, 19: n19}
            if (sum(counts[k] * max_l[k] for k in counts) > 0
                    and sum(counts[k] * min_d[k] for k in counts) < 0):
                survivors.append((n17, counts[18], n19))
    assert survivors == [(3, 29, 0)], survivors
    print("five-bit ticket counts for 17, 18 and 19 destructive readings", survivors[0])

    # A pass has positive total L - D/200. Each missing exposure on a
    # count-18 ticket reduces the upper bound by at least the minimum slope.
    def upper_scores(k):
        return {n: score - excess / 200 for n, score, excess in settings[k]}
    scores17 = upper_scores(17)
    scores18 = upper_scores(18)
    top = scores18[MAX_EXPOSURES]
    penalty = min((top - score) / (MAX_EXPOSURES - n) for n, score in scores18.items()
                  if n < MAX_EXPOSURES)
    available = 3 * max(scores17.values()) + 29 * top
    assert penalty > 0 and 0 < available < 18 * penalty
    print("total exposure shortfall on the 29 count-18 tickets is at most 17")


def exclude_sixteen_tickets():
    # For destructive count k, the two columns bound E[B*(U_hi-U)] and
    # E[B*(J-J_lo)], scaled by the same fixed-point multiplier.
    rows = []
    for k in range(bounds.BOUND + 1):
        scores = bounds.base_scores(k)
        rows.append((scores[1], scores[2]))
    while len(rows) > MAX_EXPOSURES + 1:
        rows = bounds.reduce_degree(rows)

    up_half = (Fraction("0.003733")**2 - Fraction("0.003731")**2) / 2
    cp_half = Fraction("0.00000001")
    up_weight = Fraction("1.04") / up_half
    cp_weight = 1 / cp_half
    denominator = lcm(up_weight.denominator, cp_weight.denominator)
    up_coeff = int(up_weight * denominator)
    cp_coeff = int(cp_weight * denominator)
    scale = bounds.FIXED_POINT_SCALE
    unit = scale * denominator
    assert up_coeff == up_weight * denominator and cp_coeff == cp_weight * denominator

    # A successful multiset must have positive total separator and negative total D,
    # where D is the negative of the upper up-window margin in half-window units.
    ceiling = Fraction("0.000043")
    cutoff = -15 * ceiling
    bad17 = Fraction("-0.000353")
    floor17 = Fraction("-0.03432")
    floor18 = Fraction("0.00288")
    assert 2 * bad17 + 14 * ceiling < 0
    assert floor17 + 15 * floor18 > 0
    five_bit_settings = {}
    tested = 0
    counts = set()
    while rows:
        for k, (up, cp) in enumerate(rows):
            tested += 1
            separator = up_coeff * up + cp_coeff * cp
            assert separator < ceiling.numerator * unit // ceiling.denominator
            # With 32 tickets, 31 other tickets can contribute at most 31 ceilings.
            if separator * ceiling.denominator > -31 * ceiling.numerator * unit:
                length = len(rows) - 1
                five_bit_settings.setdefault(k, []).append(
                    (length, Fraction(separator, unit), Fraction(-up, scale) / up_half))
            # One arm this far below zero makes the sum of sixteen nonpositive,
            # even if every other ticket receives the global maximum.
            if separator * cutoff.denominator <= cutoff.numerator * unit:
                continue
            assert k in (17, 18)
            counts.add(k)
            if k == 17:
                assert separator * bad17.denominator < bad17.numerator * unit
            floor = floor17 if k == 17 else floor18
            assert -up * up_half.denominator * floor.denominator > floor.numerator * scale * up_half.numerator
        rows = bounds.reduce_degree(rows)
    assert tested == (MAX_EXPOSURES + 1) * (MAX_EXPOSURES + 2) // 2
    assert counts == {17, 18}
    # With at least two 17-report tickets the separator fails. With at most
    # one, total D is positive. Repeating tickets covers every smaller bit budget.
    print("exact-count settings checked", tested, "sixteen tickets excluded")
    check_five_bit_counts(five_bit_settings)


if __name__ == "__main__":
    conditional_readings()
    exclude_sixteen_tickets()
