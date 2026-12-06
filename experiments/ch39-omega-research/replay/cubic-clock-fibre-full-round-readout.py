"""Check the complete round return of the equal-length cubic fibre."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

from flint import acb, arb, ctx
from sympy import Matrix, expand, rem, simplify, sqrt, symbols


def check_quaternion_formula(hamilton):
    unit = (1, 0, 0, 0)
    first = symbols("a0:4", real=True)
    middle = symbols("b0:4", real=True)
    last = symbols("c0:4", real=True)

    def conjugate(value):
        return (value[0], *(-component for component in value[1:]))

    def with_unit(value):
        return (1 + value[0], *value[1:])

    def dot(left, right):
        return sum(a * b for a, b in zip(left, right))

    def reduce_on_spheres(expression):
        for vector in (first, middle, last):
            expression = rem(expand(expression), dot(vector, vector) - 1, vector[0])
        return expand(expression)

    step_1 = with_unit(first)
    step_2 = with_unit(hamilton(middle, conjugate(first)))
    step_3 = with_unit(hamilton(last, conjugate(middle)))
    step_4 = with_unit(conjugate(last))
    numerator = unit
    for step in (step_1, step_2, step_3, step_4):
        numerator = hamilton(step, numerator)

    c1, c2, c3 = first[0], dot(first, middle), dot(middle, last)
    endpoint_cosine, cross_1, cross_2 = last[0], middle[0], dot(first, last)
    sum_term = (1 + c1 + c2 + c3 + endpoint_cosine + cross_1 + cross_2
                + c1 * c3 + c2 * endpoint_cosine - cross_1 * cross_2)
    assert reduce_on_spheres(numerator[0] - 2 * sum_term) == 0
    signed_volume = -Matrix((first[1:], middle[1:], last[1:])).det()
    projected = hamilton(conjugate(last), numerator)[0] - endpoint_cosine * numerator[0]
    assert reduce_on_spheres(projected + 2 * (1 + endpoint_cosine) * signed_volume) == 0


def check_gate_prefixes(hamilton, odd_trace_row):
    ctx.prec = 160
    logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]

    def unsigned_projection(row):
        pair = tuple(row[:2])
        return max(pair, tuple(-part for part in pair))

    first_seen = {}
    for index, zero in enumerate(acb.zeta_zeros(1, 22), 1):
        row = [part / 2 for part in odd_trace_row(zero, logs)]
        first_seen.setdefault(unsigned_projection(row), index)
        if index in (1, 13, 22):
            signs = [1 if (zero.imag * phase).cos() > 0 else -1 for phase in logs]
            a, b, c, d = [(1, *signs[offset:offset + 3]) for offset in (0, 3, 6, 9)]
            factors = hamilton(c, a), hamilton(d, b)
            coordinate = 1 if index == 22 else 2
            assert any(abs(factor[coordinate]) == 4 and
                       all(value == 0 for k, value in enumerate(factor) if k != coordinate)
                       for factor in factors)
            if index != 1:
                assert any(abs(factor[0]) == 4 and factor[1:] == (0, 0, 0) for factor in factors)
    assert first_seen == {
        (0, 1): 1, (1, 0): 2, (0, 0): 3, (1, 1): 4,
        (1, -1): 12, (0, 2): 13, (2, 0): 22,
    }

    trigrams = [(1, *signs) for signs in product((-1, 1), repeat=3)]
    factors = {hamilton(left, right) for left, right in product(trigrams, repeat=2)}
    actual_projections = set()
    for left, right in product(factors, repeat=2):
        row = tuple(Fraction(-(left[0] * y + right[0] * x), 8)
                    for x, y in zip(left[1:], right[1:]))
        assert abs(row[2]) <= 2
        actual_projections.add(unsigned_projection(row))
    assert actual_projections == set(first_seen)


def diagonal_offset(left, right):
    row = tuple(Fraction(-(left[0] * right[k] + right[0] * left[k]), 8) for k in (1, 2, 3))
    if abs(row[0]) != 1 or abs(row[1]) != 1:
        return None
    diagonal = row[0] * row[1]
    axial = row[0] * row[2]
    signed_even = 2 * row[0] * (
        Fraction((left[1] + diagonal * left[2]) * (right[1] + diagonal * right[2]), 32)
        - Fraction(left[0] * right[0], 16)
    )
    return diagonal, axial, signed_even


def check_active_diagonal_gates(hamilton):
    trigrams = [(1, *signs) for signs in product((-1, 1), repeat=3)]
    factors = {hamilton(left, right) for left, right in product(trigrams, repeat=2)}
    offsets = {diagonal_offset(left, right) for left, right in product(factors, repeat=2)}
    theoretical_extreme = set(product((-1, 1), (-1, 1), (-1, 1)))
    assert {entry for entry in offsets if entry and abs(entry[2]) == 1} == theoretical_extreme
    assert all(abs(entry[1]) <= 1 and abs(entry[2]) <= 1 for entry in offsets if entry)

    ctx.prec = 160
    logs = [arb(p).log() for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
    first = {}
    extreme_rows = {}
    for index, zero in enumerate(acb.zeta_zeros(1, 142), 1):
        cosines = [(zero.imag * phase).cos() for phase in logs]
        assert all(not value.contains(0) for value in cosines)
        signs = [1 if value > 0 else -1 for value in cosines]
        a, b, c, d = [(1, *signs[offset:offset + 3]) for offset in (0, 3, 6, 9)]
        left, right = hamilton(c, a), hamilton(d, b)
        row = tuple(Fraction(-(left[0] * right[k] + right[0] * left[k]), 8) for k in (1, 2, 3))
        if all(abs(value) == 1 for value in row) or max(map(abs, row)) == 2:
            extreme_rows.setdefault(max(row, tuple(-value for value in row)), index)
        entry = diagonal_offset(left, right)
        if entry in theoretical_extreme:
            first.setdefault(entry, index)
    assert first == {
        (-1, -1, -1): 12, (-1, -1, 1): 59, (-1, 1, -1): 19, (-1, 1, 1): 79,
        (1, -1, -1): 118, (1, -1, 1): 5, (1, 1, -1): 20, (1, 1, 1): 18,
    }
    assert extreme_rows == {
        (1, 1, -1): 5, (1, -1, -1): 12, (0, 2, 0): 13, (1, 1, 1): 18,
        (1, -1, 1): 19, (2, 0, 0): 22, (0, 0, 2): 142,
    }


def check_calibrated_coefficients():
    u, p, eta = symbols("u p eta", real=True)
    # The x^12 terms in the difference of the Spin scalar and the identity trace.
    scalar_gap = 2 * sqrt(2) * (-u**2 / sqrt(2)) / 8
    assert simplify(scalar_gap + u**2 / 4) == 0
    assert simplify(8 * scalar_gap + 2 * u**2) == 0
    radial_gap = -2 * scalar_gap  # The sum of the two transverse norms is x^2 + o(x^2).
    assert simplify(sqrt(2) * radial_gap - u**2 / sqrt(2)) == 0
    # The two factors in four times the squared normalised volume have orders x^2 and x^6.
    volume_square_gap = (4 * u**2 - 4 * (u**2 + 2 * p**2)) / 4
    assert simplify(volume_square_gap + 2 * p**2) == 0
    # The signed normalised volume starts with -x^4 in the ordered cubic chart.
    round_axial_gap = volume_square_gap / 8
    assert simplify(round_axial_gap + p**2 / 4) == 0
    e1, e2, e3 = (Matrix.eye(3)[:, j] for j in range(3))
    closure_rotation = -(1 - eta) * e3 / 3
    departure = -e2
    mounting_derivative = -u * e1 / 2
    induced_odd_gap = mounting_derivative.dot(closure_rotation.cross(departure)) / 2
    assert simplify(induced_odd_gap - (1 - eta) * u / 12) == 0
    ratio = symbols("r", real=True)
    first_coordinate = (sqrt(2 - ratio**2) + ratio) / 2
    second_coordinate = (sqrt(2 - ratio**2) - ratio) / 2
    assert simplify(first_coordinate**2 + second_coordinate**2 - 1) == 0
    assert simplify(2 * first_coordinate - first_coordinate - second_coordinate - ratio) == 0


def check_cross_overlap_inversion():
    a, b, c, middle, endpoint = symbols("a b c C H")
    total, product_value = a + b, a * b
    measured = total - product_value
    constant = (1 - endpoint**2) * (1 - middle**2) - 2 * endpoint * c**2 * middle + c**4 - 2 * c**2
    mixing = 1 - endpoint * middle - c**2
    slope = 2 * (c * (endpoint + middle) + mixing - measured)
    gram = Matrix([
        [1, c, a, endpoint],
        [c, 1, middle, b],
        [a, middle, 1, c],
        [endpoint, b, c, 1],
    ])
    residual = gram.det() - constant + 2 * mixing * measured - measured**2 - slope * total
    assert expand(residual) == 0
    assert expand(slope - 2 * ((1 - a) * (1 - b) - (c - endpoint) * (c - middle))) == 0


if __name__ == "__main__":
    source = run_path(str(Path(__file__).with_name("matched-return-odd-zero.py")))
    check_quaternion_formula(source["hamilton"])
    check_gate_prefixes(source["hamilton"], source["odd_trace_row"])
    check_active_diagonal_gates(source["hamilton"])
    check_calibrated_coefficients()
    check_cross_overlap_inversion()
    print("Verified both whole-loop Spin components, the raw gate prefix projections, and the leading constants.")
