"""Replay the exact Pell threshold bracket in ch39-folded-pell-threshold.md."""

from fractions import Fraction
from hashlib import sha256
from itertools import product, zip_longest
from math import comb, gcd
from pathlib import Path
from runpy import run_path


CEILING = Fraction(14, 5)
RELAXED_RETENTION = Fraction(40499, 50000)
HISTORY_RETENTION = Fraction(8107, 10000)
REFINED_RETENTION = Fraction(1623, 2000)
TWO_PREDECESSOR_RETENTION = Fraction(16257, 20000)
REVISED_RETENTION = Fraction(10161, 12500)
EXTENDED_RETENTION = Fraction(2032201, 2500000)
ROOT_LOWER = Fraction(183913, 10**6)
ROOT_UPPER = Fraction(183914, 10**6)
WITNESS_STRENGTH = Fraction(37, 200)
SIX_BEAT_LOWER = Fraction(185294383139, 10**12)
SIX_BEAT_UPPER = Fraction(185294383140, 10**12)
SEVENTEEN_BEAT_STRENGTH = Fraction(46767, 250000)
INTERVAL_SCALE = 10**30
ALPHA = Fraction(5, 7)
MULTIPLIER = Fraction(29, 500)
TWO_PREDECESSOR_MULTIPLIER = Fraction(307, 5000)
BLOCK_RATIO_CAP = Fraction(21, 200)
TRACE_CAP = Fraction(2, 125)
ROW_3_CAP = 2 * TRACE_CAP**2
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


def add_polynomials(*terms):
    return tuple(sum(coefficients) for coefficients in zip_longest(*terms, fillvalue=0))


def scale_polynomial(factor, polynomial):
    return tuple(factor * coefficient for coefficient in polynomial)


def multiply_polynomials(left, right):
    coefficients = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            coefficients[i + j] += a * b
    return tuple(coefficients)


def six_beat_polynomials(retained_rows):
    # Ascending coefficients in T = eta/(1-eta), starting from 2ww^T.
    k, x, a, b, z = ((value,) for value in (5, 4, 3, 3, 5))
    add, scale, mul = add_polynomials, scale_polynomial, multiply_polynomials
    for row in retained_rows:
        k = mul(k, (1, 1))
        if row == 1:
            a = mul(a, (1, 1))
        elif row == 2:
            b = mul(b, (1, 1))
        else:
            assert row == 3
            x, z = mul(x, (1, 1)), mul(z, (1, 1))
        x_squared = mul(x, x)
        k, x, a, b, z = (
            add(mul(k, k), scale(2, x_squared), mul(a, a), mul(b, b), mul(z, z)),
            scale(2, mul(x, add(k, z))),
            scale(2, add(mul(k, a), mul(b, z))),
            scale(2, add(mul(k, b), mul(a, z))),
            scale(2, add(mul(k, z), x_squared, mul(a, b))),
        )
    return k, add(scale(2, x), a, b)


def native_rows_and_endpoint(word, parities, folded, pinching):
    frame = folded["IDENTITY"]
    rotate = pinching["rotate"]
    w = ((0, -1), (1, 0))  # XZ on one bit.
    q_axis = tuple(
        tuple(-w[i // 2][j // 2] * w[i % 2][j % 2] for j in range(4))
        for i in range(4)
    )
    row_axes = (parities[0], parities[3], q_axis)
    retained_rows = []
    for gate in word:
        frame = folded["compose"](gate, frame)
        transported = [rotate(axis, frame) for axis in row_axes]
        diagonal_rows = [
            row for row, axis in enumerate(transported, 1)
            if all(i == j or axis[i][j] == 0 for i in range(4) for j in range(4))
        ]
        assert len(diagonal_rows) == 1
        retained_rows.append(diagonal_rows[0])
    return tuple(retained_rows), frame


def check_six_beat_crossing(word, initial, bell, parities, folded, pinching):
    retained_rows, frame = native_rows_and_endpoint(word, parities, folded, pinching)
    assert retained_rows == (2, 1, 2, 1, 3, 1) and frame == folded["IDENTITY"]

    k, numerator = six_beat_polynomials(retained_rows)
    degree = 2 ** (len(word) + 1) - 2
    assert degree == 126 and len(k) == degree + 1 and len(numerator) <= degree + 1
    assert all(coefficient > 0 for coefficient in k)
    assert all(coefficient >= 0 for coefficient in numerator)

    doubled_seed = tuple(tuple(2 * value for value in row) for row in initial)
    matrix_scale = 4 * 16 ** (2 ** len(word) - 1)
    multiply, trace, step = (pinching[name] for name in ("multiply", "trace", "square_pinched"))

    def native_terms(diagonal_weight, off_diagonal_weight):
        payload = doubled_seed
        for gate in word:
            payload = step(payload, gate, diagonal_weight, off_diagonal_weight)
        return trace(payload), trace(multiply(bell, payload))

    # Both pairs of polynomials have degree at most 126. These exact evaluations
    # check the trace and Bell contraction as identities in T.
    for argument in range(degree + 1):
        assert native_terms(1 + argument, 1) == (
            matrix_scale * evaluate(k, argument),
            matrix_scale * evaluate(numerator, argument),
        )

    excess = add_polynomials(scale_polynomial(5, numerator), scale_polynomial(-14, k))
    assert excess[0] == 0
    assert all(coefficient > 0 for coefficient in excess[1:11])
    assert all(coefficient < 0 for coefficient in excess[11:])
    content = gcd(*excess)
    assert content == 2**33
    primitive = ",".join(str(coefficient // content) for coefficient in excess).encode("ascii")
    expected_hash = "f7bfc10cd7f398e38307082994fb6c133c5301bc644f2c3cef18fe3c5d2b7a1b"
    assert sha256(primitive).hexdigest() == expected_hash

    for eta, lower, upper in ((SIX_BEAT_LOWER, 559, 560), (SIX_BEAT_UPPER, -3487, -3486)):
        argument = eta / (1 - eta)
        margin = Fraction(evaluate(excess, argument), 5 * evaluate(k, argument))
        denominator, signed_trace = native_terms(eta.denominator, eta.denominator - eta.numerator)
        assert margin == Fraction(signed_trace, denominator) - CEILING
        assert Fraction(lower, 10**16) < margin < Fraction(upper, 10**16)

    full_trace, full_score = native_terms(1, 0)
    assert full_trace > 0 and full_score == 0
    print(f"Six-beat polynomial of degree {degree} has one positive sign change. "
          f"Unique interior crossing in ({SIX_BEAT_LOWER}, {SIX_BEAT_UPPER}).")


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
    word = (gate, gate, gate, gate, gate_g, gate_g_inverse)
    retention = 1 - WITNESS_STRENGTH
    payload = initial
    for beat_gate in word:
        # The integer pinch weights and doubled gates contribute only positive scales.
        payload = pinching["square_pinched"](
            payload, beat_gate, retention.denominator, retention.numerator
        )
    excess = pinching["score"](payload, bell) - CEILING
    lower, upper = 118836248, 118836249
    assert Fraction(lower, 10**12) < excess < Fraction(upper, 10**12)
    print(f"Six-beat witness at eta = {WITNESS_STRENGTH} verifies "
          f"{lower}/10^12 < S - 14/5 < {upper}/10^12.")
    check_six_beat_crossing(word, initial, bell, parities, folded, pinching)
    check_seventeen_beat_witness(gates, bell, parities, folded, pinching)


def weighted_square(state, retained_row, retention):
    x, a, b, z = state
    on, off = retention.denominator, retention.numerator
    k = INTERVAL_SCALE * on
    x *= on if retained_row == 3 else off
    a *= on if retained_row == 1 else off
    b *= on if retained_row == 2 else off
    z *= on if retained_row == 3 else off
    return (
        k**2 + 2*x**2 + a**2 + b**2 + z**2,
        2*x*(k + z),
        2*(k*a + b*z),
        2*(k*b + a*z),
        2*(k*z + x**2 + a*b),
    )


def check_seventeen_beat_witness(gates, bell, parities, folded, pinching):
    # Lexicographic J.5 order of (i, j, k) signs at scalar part 1/2.
    addresses = tuple((Fraction(1, 2), *(Fraction(sign, 2) for sign in signs))
                      for signs in product((-1, 1), repeat=3))
    labels = (
        (0, 1), (0, 0), (0, 0), (0, 0), (1, 0),
        (0, 0), (0, 0), (0, 0), (0, 0), (0, 0), (0, 0), (0, 0), (0, 0),
        (1, 1), (1, 1), (1, 3), (3, 1),
    )
    word = tuple(gates[addresses[left], addresses[right]] for left, right in labels)
    rows, endpoint = native_rows_and_endpoint(word, parities, folded, pinching)
    assert rows == (3,)*4 + (1,)*11 + (3, 2)
    assert endpoint == ((-1, -1, 1, 1), (-1, -1, -1, -1),
                        (1, -1, -1, 1), (1, -1, 1, -1))
    assert pinching["rotate"](bell, endpoint) == tuple(
        tuple(4 * value for value in row) for row in bell
    )

    # The finite Pauli check gives normalized seed coordinates (4, 3, 3, 5)/5.
    lower = upper = tuple(INTERVAL_SCALE * value // 5 for value in (4, 3, 3, 5))
    retention = 1 - SEVENTEEN_BEAT_STRENGTH
    for row in rows:
        low_scalar, *low = weighted_square(lower, row, retention)
        high_scalar, *high = weighted_square(upper, row, retention)
        assert 0 < low_scalar <= high_scalar
        # The square polynomials increase on the nonnegative orthant.
        # Divide by the opposite trace bound and round endpoints outward.
        lower = tuple(INTERVAL_SCALE * value // high_scalar for value in low)
        upper = tuple((INTERVAL_SCALE * value + low_scalar - 1) // low_scalar
                      for value in high)

    excess_low, excess_high = (
        Fraction(2*x + a + b, INTERVAL_SCALE) - CEILING for x, a, b, _ in (lower, upper)
    )
    assert excess_low == Fraction(674946034950692230879133, INTERVAL_SCALE)
    assert excess_high == Fraction(674946034950692298502273, INTERVAL_SCALE)
    assert 0 < Fraction(674946, 10**12) < excess_low <= excess_high < Fraction(674947, 10**12)
    print(f"Seventeen-beat native witness at eta = {SEVENTEEN_BEAT_STRENGTH} verifies "
          "674946/10^12 < S - 14/5 < 674947/10^12.")


def block_ratio(retention):
    return (1 - retention) / (1 + retention)


def square_completion(retention, multiplier=MULTIPLIER):
    e = block_ratio(retention)
    k = 1 - e
    j = 1 + e**2
    weight_w = k**2 + multiplier
    weight_v = j + multiplier
    center_w = ALPHA * k / weight_w
    center_v = ALPHA / weight_v
    residue = j - multiplier - weight_w * center_w**2 - weight_v * center_v**2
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
    print(f"Earlier ceiling certificate starts at eta = {certified_strength}. "
          f"Width from the single-point witness = {bracket_width}.")


def check_refined_certificate():
    rho, weight_w, weight_v, center_w, center_v = square_completion(REFINED_RETENTION)
    w_min, w_max = Fraction(1447, 2000), Fraction(191, 250)
    v_min, v_max = Fraction(6503, 10000), Fraction(6863, 10000)
    assert w_min < center_w < w_max and v_min < center_v < v_max
    assert Fraction(3, 5) < v_min  # The depth-one seed is outside the rectangle.
    edge_margins = (
        *(rho + weight_w * (edge - center_w)**2 for edge in (w_min, w_max)),
        *(rho + weight_v * (edge - center_v)**2 for edge in (v_min, v_max)),
    )
    assert min(edge_margins) > Fraction(3, 10**7)
    assert rho > -Fraction(345, 10**6)

    e_min, e_max = Fraction(13, 125), Fraction(21, 200)
    assert e_min < block_ratio(REFINED_RETENTION) < block_ratio(HISTORY_RETENTION) < e_max
    t_cutoff = Fraction(27, 5000)
    assert e_min**2 / 2 > t_cutoff
    large_t_margin = (2 * e_min * (1 - v_max) * (1 - e_max**2) * t_cutoff
                      / (1 + e_max * t_cutoff))
    assert large_t_margin > Fraction(348, 10**6)

    entry_v_min = v_min - e_max * t_cutoff * (1 - v_min)
    radius_floor = Fraction(789, 1000)
    assert entry_v_min > 0
    assert w_min**2 + entry_v_min**2 > (2 * radius_floor / (1 + radius_floor**2))**2
    pre_square_v_min = entry_v_min * (1 + radius_floor**2) / 2
    ellipse_deficit = (1 / REFINED_RETENTION**2 - 1) * pre_square_v_min**2
    assert 0 < ellipse_deficit < 1
    small_t_margin = (MULTIPLIER * (ellipse_deficit / (2 - ellipse_deficit))**2
                      / (1 + e_max * t_cutoff))
    assert small_t_margin > Fraction(350, 10**6)

    certified_strength = 1 - REFINED_RETENTION
    assert certified_strength == Fraction(377, 2000)
    assert ROOT_UPPER < WITNESS_STRENGTH < SIX_BEAT_LOWER < SIX_BEAT_UPPER < certified_strength
    bracket_width = certified_strength - SIX_BEAT_LOWER
    assert bracket_width == Fraction(3205616861, 10**12)
    print("Refined certificate margins verified on all four edges and both minus-block ranges.")
    print(f"Refined baseline ceiling starts at eta = {certified_strength}. "
          f"Width from the six-beat root < {bracket_width}.")


def check_short_and_side_predecessors(retention, completed_square):
    e0 = block_ratio(retention)
    k0 = 1 - e0
    e_max, trace_cap, row_3_cap = BLOCK_RATIO_CAP, TRACE_CAP, ROW_3_CAP
    assert 0 < e0 <= block_ratio(TWO_PREDECESSOR_RETENTION) < block_ratio(REFINED_RETENTION) < e_max
    assert e_max**2 + Fraction(5, 2) * e_max * trace_cap + 2 * trace_cap**2 < trace_cap
    assert row_3_cap < trace_cap

    rho, weight_w, weight_v, center_w, center_v = completed_square
    assert weight_w > 0 and weight_v > 0
    seed_v = Fraction(3, 5)
    assert center_v > seed_v and rho + weight_v * (seed_v - center_v)**2 > 0
    assert 2 * retention < 1 + Fraction(4, 5)**2

    # Penultimate row 1 or 2. Use its radial deficit and signed minus block.
    w_floor, v_ceiling = Fraction(71, 100), Fraction(7, 10)
    assert center_w > w_floor and center_v < v_ceiling
    assert rho + weight_w * (w_floor - center_w)**2 > 0
    assert rho + weight_v * (v_ceiling - center_v)**2 > 0
    contraction_12 = 1 / k0**2 - 1
    radial_floor = Fraction(57, 1000)
    assert contraction_12 * w_floor**2 > 2 * radial_floor * (1 + radial_floor)
    radial_margin = TWO_PREDECESSOR_MULTIPLIER * radial_floor**2
    minus_margin = e0**3 * (1 - e_max**2) * (1 - v_ceiling**2)
    row_12_margin = rho + (radial_margin + minus_margin) / (1 + e_max * trace_cap)
    assert row_12_margin > Fraction(1, 20000)


def check_two_predecessor_certificate():
    retention = TWO_PREDECESSOR_RETENTION
    multiplier = TWO_PREDECESSOR_MULTIPLIER
    completed_square = square_completion(retention, multiplier)
    check_short_and_side_predecessors(retention, completed_square)
    rho, weight_w, weight_v, center_w, center_v = completed_square
    contraction_12 = 1 / (1 - block_ratio(retention))**2 - 1

    # Penultimate row 3. Add its tangent to Q, keeping the older radial deficit.
    contraction_3 = 1 / retention**2 - 1
    radial_ceiling = Fraction(21, 200)
    tangent_at = Fraction(2, 3)
    trace_factor = 1 + BLOCK_RATIO_CAP * ROW_3_CAP
    h = multiplier / (trace_factor * (2 + 1 / radial_ceiling))
    slope = 2 * h * contraction_3 * tangent_at * trace_factor
    intercept = -h * (contraction_3 * (2 * tangent_at * BLOCK_RATIO_CAP * ROW_3_CAP
                                     + tangent_at**2)
                      + radial_ceiling)
    center_v_3 = center_v - slope / (2 * weight_v)
    rho_3 = rho + weight_v * (center_v**2 - center_v_3**2) + intercept

    w_floor, v_floor = Fraction(147, 200), Fraction(33, 50)
    assert center_w > w_floor and center_v_3 > v_floor
    assert rho_3 + weight_w * (w_floor - center_w)**2 > 0
    assert rho_3 + weight_v * (v_floor - center_v_3)**2 > 0
    assert rho + multiplier * radial_ceiling**2 / trace_factor > 0

    entry_v_floor = trace_factor * v_floor - BLOCK_RATIO_CAP * ROW_3_CAP
    older_radial_floor = Fraction(113, 2000)
    older_radial_bound = 2 * older_radial_floor * (1 + radial_ceiling + older_radial_floor)
    assert entry_v_floor > 0
    assert contraction_12 * w_floor**2 > older_radial_bound
    assert contraction_3 * (entry_v_floor / retention)**2 > older_radial_bound
    assert rho_3 + h * older_radial_floor**2 > Fraction(2, 10**6)

    certified_strength = 1 - retention
    assert certified_strength == Fraction(3743, 20000)
    assert SIX_BEAT_UPPER < SEVENTEEN_BEAT_STRENGTH < certified_strength < 1 - REFINED_RETENTION
    assert certified_strength - SEVENTEEN_BEAT_STRENGTH == Fraction(82, 10**6)
    print("Two-predecessor certificate margins verified for the trace cap, "
          "short words, and all preceding-row cases.")
    print(f"Landed ceiling starts at eta = {certified_strength}. "
          "Its distance from the strict witness is 82/10^6.")


def check_suffix_comparison(retention):
    multiplier = TWO_PREDECESSOR_MULTIPLIER
    completed_square = square_completion(retention, multiplier)
    check_short_and_side_predecessors(retention, completed_square)
    rho, weight_w, weight_v, center_w, center_v = completed_square
    e0, e_max = block_ratio(retention), BLOCK_RATIO_CAP
    contraction_12 = 1 / (1 - e0)**2 - 1
    contraction_3 = 1 / retention**2 - 1
    shift = e_max * ROW_3_CAP
    trace_factor = 1 + shift
    radial_weight = multiplier / trace_factor
    assert trace_factor * Fraction(3, 5) - shift > 0

    # Use both radial constraints, then minimize in the two radial deficits.
    h, m = Fraction(53, 10000), Fraction(3, 12500)
    radial_s = radial_weight - 2*h
    radial_z = h - 2*m
    determinant = radial_s * radial_z - m**2
    assert h > 0 and m > 0 and radial_s > 0 and determinant > 0
    radial_cost = (radial_z*h**2 + 2*h*m**2 + radial_s*m**2) / determinant

    def reduced_square(alpha, beta):
        weight_w_new = weight_w + alpha
        weight_v_new = weight_v + beta * trace_factor**2
        center_w_new = weight_w * center_w / weight_w_new
        center_v_new = (weight_v * center_v + beta * trace_factor * shift) / weight_v_new
        minimum = (rho + weight_w * center_w**2 + weight_v * center_v**2
                   + beta * shift**2 - weight_w_new * center_w_new**2
                   - weight_v_new * center_v_new**2 - radial_cost)
        assert weight_w_new > 0 and weight_v_new > 0
        return minimum, weight_w_new, weight_v_new, center_w_new, center_v_new

    older_row_3_minimum, *_ = reduced_square(0, contraction_3 * (h + m / retention**2))
    assert older_row_3_minimum > 0
    minimum, side_weight_w, side_weight_v, side_center_w, side_center_v = reduced_square(
        m * contraction_12, h * contraction_3
    )
    w_floor = Fraction(147, 200)
    v_floor, v_ceiling = Fraction(33, 50), Fraction(67, 100)
    assert side_center_w > w_floor and v_floor < side_center_v < v_ceiling
    assert minimum + side_weight_w * (w_floor - side_center_w)**2 > 0
    assert all(minimum + side_weight_v * (edge - side_center_v)**2 > 0
               for edge in (v_floor, v_ceiling))

    entry_v_floor = trace_factor * v_floor - shift
    s_floor, s_ceiling = Fraction(1, 10), Fraction(53, 500)
    z_ceiling, b_floor, y_floor = Fraction(11, 100), Fraction(1, 20), Fraction(2, 3)
    assert rho + radial_weight * s_ceiling**2 > 0
    assert contraction_3 * entry_v_floor**2 > 2*s_floor*(1 + s_floor)
    assert z_ceiling**2 > 2*s_ceiling*(1 + s_ceiling) - contraction_3 * entry_v_floor**2
    assert contraction_12 * (w_floor / (1 + s_ceiling))**2 > 2*b_floor*(1 + b_floor)
    assert entry_v_floor / (retention * (1 + s_ceiling + z_ceiling)) > y_floor

    # The older side-row square creates a signed minus block. Row 3 preserves
    # its sign in that orientation. The last row either keeps or reverses it.
    older_trace_floor = (1 + b_floor) * e0**2 * (1 + y_floor**2) / 2
    older_signed_floor = (1 + b_floor) * (e0**2 * y_floor
                                         - e_max * (1 - y_floor) * TRACE_CAP - TRACE_CAP**2)
    assert older_trace_floor > 0 and older_signed_floor > 0
    c_min = TWO_PREDECESSOR_RETENTION
    trace_floor = (1 + s_floor) * (older_trace_floor**2 + (c_min * older_signed_floor)**2) / 2
    signed_floor = (1 + s_floor) * c_min * older_trace_floor * older_signed_floor
    gamma = 2 * e0 * (1 - e_max**2) / trace_factor
    same_row_margin = minimum + gamma * (trace_floor + v_floor * signed_floor)
    assert same_row_margin > 0

    # Opposite side rows. Keep the minus square's residual and the distinct
    # variance of the last-pinch disk average along with its radial term.
    minus_margin = gamma * (1 - v_ceiling**2) * (1 + s_floor) * older_trace_floor**2 / 2
    variance_margin = (multiplier * e0 * trace_floor / trace_factor**2
                       * (w_floor**2 + (entry_v_floor + signed_floor / ROW_3_CAP)**2))
    return trace_floor, signed_floor, same_row_margin, minimum + minus_margin + variance_margin


def check_near_threshold_suffix():
    structural_retention = 1 - SEVENTEEN_BEAT_STRENGTH
    assert TWO_PREDECESSOR_RETENTION < REVISED_RETENTION < EXTENDED_RETENTION < structural_retention

    trace_floor, signed_floor, same_row_margin, _ = check_suffix_comparison(structural_retention)
    assert trace_floor > Fraction(51667097, 10**12)
    assert signed_floor > Fraction(47620758, 10**12)
    assert same_row_margin > Fraction(476292, 10**12)
    print("Only chronological suffixes 132 and 231 can reach |S| >= 14/5 on the structural interval.")
    print("Incoming final-pinch bounds verified: t > 51667097/10^12, d < -47620758/10^12.")

    for retention, margin_floor in ((REVISED_RETENTION, 174788), (EXTENDED_RETENTION, 80448)):
        *_, margin = check_suffix_comparison(retention)
        assert margin > Fraction(margin_floor, 10**12)
        print(f"At C = {retention}, the opposite-row contradiction margin exceeds {margin_floor}/10^12.")

    revised_strength = 1 - REVISED_RETENTION
    certified_strength = 1 - EXTENDED_RETENTION
    assert revised_strength == Fraction(2339, 12500)
    assert certified_strength == Fraction(467799, 2500000)
    assert revised_strength - SEVENTEEN_BEAT_STRENGTH == Fraction(13, 250000)
    assert certified_strength - SEVENTEEN_BEAT_STRENGTH == Fraction(129, 2500000)
    print(f"{SEVENTEEN_BEAT_STRENGTH} < eta_sup <= {certified_strength}. "
          "Bracket width < 129/2500000 by continuity of the strict witness.")


if __name__ == "__main__":
    check_witness()
    check_certificate()
    check_refined_certificate()
    check_two_predecessor_certificate()
    check_near_threshold_suffix()
