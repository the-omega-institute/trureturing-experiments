"""Replay the exact Pell threshold bracket in ch39-folded-pell-threshold.md."""

from fractions import Fraction
from math import comb, gcd
from pathlib import Path
from runpy import run_path


CEILING = Fraction(14, 5)
RELAXED_RETENTION = Fraction(40499, 50000)
HISTORY_RETENTION = Fraction(8107, 10000)
ROOT_LOWER = Fraction(183913, 10**6)
ROOT_UPPER = Fraction(183914, 10**6)
WITNESS_STRENGTH = Fraction(37, 200)
ALPHA = Fraction(5, 7)
MULTIPLIER = Fraction(29, 500)
# Ascending coefficients of the primitive part after removing the factor eta.
PRIMITIVE = (
    288000000, -3729760000, 19270681600, -56631537216, 108539159296,
    -145073270720, 140005613024, -99097031348, 51515884928, -19430564918,
    5166785886, -917589179, 97831200, -4787200,
)


def evaluate(coefficients, argument):
    result = 0
    for coefficient in reversed(coefficients):
        result = result * argument + coefficient
    return result


def check_witness():
    here = Path(__file__).resolve().parent
    folded = run_path(str(here / "ch39-folded-pell-preparation.py"))
    pinching = run_path(str(here / "ch39-folded-pell-positive-pinching.py"))
    gates, recipes = folded["folded_controls"]()
    left = tuple(Fraction(s, 2) for s in (1, -1, -1, 1))
    right = tuple(Fraction(s, 2) for s in (1, -1, 1, 1))
    gate = gates[left, right]
    assert gate == ((1, 1, -1, -1), (1, 1, 1, 1), (-1, 1, 1, -1), (-1, 1, -1, 1))
    four_identity = tuple(
        tuple(4 if i == j else 0 for j in range(4)) for i in range(4)
    )
    assert pinching["multiply"](gate, gate) == four_identity
    parities = tuple(folded["pullback"](gates[u, v], signs) for u, v, signs in recipes)
    bell = tuple(
        tuple(zz + zx + xz - xx for zz, zx, xz, xx in zip(*rows, strict=True))
        for rows in zip(*parities, strict=True)
    )
    assert pinching["rotate"](bell, gate) == tuple(
        tuple(4 * value for value in row) for row in bell
    )
    seed = (2, 1, 1, -2)
    initial = tuple(tuple(a * b for b in seed) for a in seed)
    assert pinching["score"](initial, bell) == CEILING

    def depth_three_terms(eta):
        payload = initial
        for _ in range(3):
            payload = pinching["square_pinched"](payload, gate, 1, 1 - eta)
        numerator = pinching["trace"](pinching["multiply"](bell, payload))
        return numerator, pinching["trace"](payload)

    polynomial_degree = 0
    for _ in range(3):
        polynomial_degree = 2 * (polynomial_degree + 1)
    assert len(PRIMITIVE) == polynomial_degree and gcd(*PRIMITIVE) == 1

    numerator, denominator = depth_three_terms(1)
    content = Fraction(5 * numerator - 14 * denominator, evaluate(PRIMITIVE, 1))
    assert content.denominator == 1 and content > 0
    # Both polynomials have degree at most 14. Fifteen distinct evaluations
    # prove equality. The nodes beyond 1 are algebraic evaluations.
    for eta in range(polynomial_degree + 1):
        numerator, denominator = depth_three_terms(eta)
        assert 5 * numerator - 14 * denominator == content * eta * evaluate(PRIMITIVE, eta)

    degree = len(PRIMITIVE) - 1
    # Coefficients of (1+t)^degree * P(t/(1+t)), in ascending order.
    transformed = [
        sum(PRIMITIVE[i] * comb(degree - i, power - i) for i in range(power + 1))
        for power in range(degree + 1)
    ]
    assert all(transformed)
    signs = "".join("+" if coefficient > 0 else "-" for coefficient in transformed)
    assert signs == "++------------"
    assert evaluate(PRIMITIVE, ROOT_LOWER) > 0 > evaluate(PRIMITIVE, ROOT_UPPER)
    numerator, denominator = depth_three_terms(Fraction(1, 10))
    assert numerator / denominator == Fraction(62498155224126739248, 22197028796061236239)
    print(f"Depth-three polynomial identity verified with content {content}.")
    print(f"Transformed signs {signs}. Unique interior root in ({ROOT_LOWER}, {ROOT_UPPER}).")

    # G swaps the two quaternion labels of H. The inverse is a native address too.
    gate_g = gates[right, left]
    inverse_left = tuple(Fraction(s, 2) for s in (1, -1, -1, -1))
    inverse_right = tuple(Fraction(s, 2) for s in (1, -1, 1, -1))
    gate_g_inverse = gates[inverse_left, inverse_right]
    assert pinching["multiply"](gate_g_inverse, gate_g) == four_identity
    retention = 1 - WITNESS_STRENGTH
    payload = initial
    for beat_gate in (gate, gate, gate, gate, gate_g, gate_g_inverse):
        # The integer pinch weights and doubled gates contribute only positive scales.
        payload = pinching["square_pinched"](
            payload, beat_gate, retention.denominator, retention.numerator
        )
    excess = pinching["score"](payload, bell) - CEILING
    lower, upper = 118836248, 118836249
    assert Fraction(lower, 10**12) < excess < Fraction(upper, 10**12)
    print(f"Six-beat witness at eta = {WITNESS_STRENGTH} verifies "
          f"{lower}/10^12 < S - 14/5 < {upper}/10^12.")


def block_ratio(retention):
    return (1 - retention) / (1 + retention)


def square_completion(retention):
    e = block_ratio(retention)
    k = 1 - e
    j = 1 + e**2
    weight_w = k**2 + MULTIPLIER
    weight_v = j + MULTIPLIER
    center_w = ALPHA * k / weight_w
    center_v = ALPHA / weight_v
    residue = j - MULTIPLIER - weight_w * center_w**2 - weight_v * center_v**2
    return residue, weight_w, weight_v, center_w, center_v


def check_certificate():
    relaxed_residue, *_ = square_completion(RELAXED_RETENTION)
    assert relaxed_residue > Fraction(2, 10**6)
    parameter = Fraction(44, 115)
    w = (1 - parameter**2) / (1 + parameter**2)
    v = 2 * parameter / (1 + parameter**2)
    assert w >= 0 and v >= 0 and w**2 + v**2 == 1
    stronger_retention = Fraction(81, 100)
    e = block_ratio(stronger_retention)
    u = (1 - e) * w
    relaxed_score = 4 * (u + v) / (u**2 + (1 + e**2) * (1 + v**2))
    assert relaxed_score - CEILING == Fraction(94133578, 35875082123215)

    rho, weight_w, weight_v, center_w, center_v = square_completion(HISTORY_RETENTION)
    w_min, w_max = Fraction(18, 25), Fraction(77, 100)
    v_min, v_max = Fraction(13, 20), Fraction(7, 10)
    assert w_min < center_w < w_max and v_min < center_v < v_max
    assert Fraction(3, 5) < v_min  # The depth-one seed is outside the rectangle.
    edge_margins = (
        *(rho + weight_w * (edge - center_w)**2 for edge in (w_min, w_max)),
        *(rho + weight_v * (edge - center_v)**2 for edge in (v_min, v_max)),
    )
    assert min(edge_margins) > Fraction(19, 100000)

    e_min, e_max = Fraction(1, 10), Fraction(11, 100)
    assert e_min <= block_ratio(HISTORY_RETENTION) <= block_ratio(RELAXED_RETENTION) <= e_max
    previous_rows_12 = 2 * e_min * (1 - v_max) * (1 - e_max) * e_min**2 / 2
    assert previous_rows_12 == Fraction(267, 10**6)
    assert rho + previous_rows_12 > Fraction(10, 100000)

    entry_v_min = v_min - e_max * (1 - v_min)
    radius_floor = Fraction(7, 10)
    assert entry_v_min == Fraction(1223, 2000)
    assert w_min**2 + entry_v_min**2 > (2 * radius_floor / (1 + radius_floor**2))**2
    contraction_deficit = Fraction(13, 25)
    assert 1 / HISTORY_RETENTION**2 - 1 > contraction_deficit
    pre_square_v_min = entry_v_min * (1 + radius_floor**2) / 2
    ellipse_deficit = contraction_deficit * pre_square_v_min**2
    assert 0 < ellipse_deficit < 1
    previous_row_3 = MULTIPLIER / (1 + e_max) * (ellipse_deficit / (2 - ellipse_deficit))**2
    assert rho + previous_row_3 > Fraction(7, 10**6)

    certified_strength = 1 - HISTORY_RETENTION
    assert certified_strength == Fraction(1893, 10000)
    assert ROOT_UPPER < WITNESS_STRENGTH < certified_strength
    bracket_width = certified_strength - WITNESS_STRENGTH
    assert bracket_width == Fraction(43, 10000)
    print("Positive certificate margins verified for the relaxed cone, all four rectangle")
    print("edges, and both preceding-pinch cases.")
    print(f"Ceiling certified from eta = {certified_strength}. Bracket width = {bracket_width}.")


if __name__ == "__main__":
    check_witness()
    check_certificate()
