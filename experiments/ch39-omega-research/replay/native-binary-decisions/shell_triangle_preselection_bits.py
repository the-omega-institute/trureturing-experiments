"""Least fair-bit budget at 3008 exposures with unrestricted exact-count preselection.

From the replay directory, use python-flint 0.9.0 and run
    python3 native-binary-decisions/shell_triangle_preselection_bits.py .
"""

from fractions import Fraction
from math import lcm

import shell_triangle_fair_budget as bounds
from shell_triangle_count_bits import conditional_readings, MAX_EXPOSURES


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
    tested = 0
    counts = set()
    while rows:
        for k, (up, cp) in enumerate(rows):
            tested += 1
            separator = up_coeff * up + cp_coeff * cp
            assert separator < ceiling.numerator * unit // ceiling.denominator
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


if __name__ == "__main__":
    conditional_readings()
    exclude_sixteen_tickets()
