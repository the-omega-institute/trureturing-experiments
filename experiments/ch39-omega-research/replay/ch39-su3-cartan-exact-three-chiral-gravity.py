#!/usr/bin/env python3
"""Exact Cartan, metric and index data for the ch39 flat T^4 solution."""

import json
from fractions import Fraction
from itertools import combinations, permutations, product


AXES = tuple(range(4))
PAIRS = tuple(combinations(AXES, 2))
ORDER = (0, 3, 1, 2)
Z = ((1, 0, 0, 0, 0, 1), (0, 1, 0, 0, -1, -1), (-1, -1, 0, 0, 1, 0))
A = ((2, 1), (1, 2))
B = tuple(tuple(Fraction(x, 3) for x in row) for row in A)
SM_WEIGHTS = {
    "Q+": (0, 1),
    "Q-": (1, -1),
    "L+": (-2, 1),
    "L-": (-1, -1),
    "u^c": (-2, 0),
    "d^c": (1, 0),
    "e^c": (3, 0),
}


def sign(indices):
    return (-1) ** sum(i > j for i, j in combinations(indices, 2))


def wedge_sign(left, right):
    return 0 if set(left) & set(right) else sign(left + right)


def cup(left, right):
    return sum(
        a * b * wedge_sign(i, j)
        for i, a in zip(PAIRS, left)
        for j, b in zip(PAIRS, right)
    )


def det(matrix):
    n = len(matrix)
    total = 0
    for order in permutations(range(n)):
        term = sign(order)
        for i, j in enumerate(order):
            term *= matrix[i][j]
        total += term
    return total


def transpose(matrix):
    return tuple(zip(*matrix))


def mul(left, right):
    return tuple(
        tuple(sum(a * b for a, b in zip(row, col)) for col in transpose(right))
        for row in left
    )


def inverse2(matrix):
    (a, b), (c, d) = matrix
    denominator = det(matrix)
    return tuple(tuple(Fraction(x, denominator) for x in row) for row in ((d, -b), (-c, a)))


def blocks(left, right):
    return tuple(row + (0, 0) for row in left) + tuple((0, 0) + row for row in right)


def skew(form):
    entries = dict(zip(PAIRS, form))
    return tuple(
        tuple(entries.get((i, j), 0) - entries.get((j, i), 0) for j in AXES)
        for i in AXES
    )


def hodge2(form, inverse_metric, volume):
    # Raise the input indices and contract with the oriented volume form.
    raised = mul(mul(inverse_metric, skew(form)), inverse_metric)
    return tuple(
        volume * sum(wedge_sign((i, j), out) * raised[i][j] for i, j in PAIRS)
        for out in PAIRS
    )


def stress(form, metric, inverse_metric):
    # Divide out (2*pi)^2 and use the defining trace on a diagonal line.
    matrix = skew(form)
    contracted = mul(mul(matrix, inverse_metric), transpose(matrix))
    quarter_square = sum(
        inverse_metric[i][j] * contracted[i][j] for i, j in product(AXES, repeat=2)
    ) / 4
    return tuple(
        tuple(contracted[i][j] - quarter_square * metric[i][j] for j in AXES)
        for i in AXES
    )


def clifford_product(left, right):
    overlap = set(left) & set(right)
    remaining = tuple(sorted(set(left) ^ set(right)))
    return sign(left + right) * (-1) ** len(overlap), remaining


def index(form):
    return Fraction(cup(form, form), 2)


def check_connection():
    # Potential divided by -2*pi*i is sum z_ij x_i dx_j.
    half_skew_matrices = []
    for form in Z:
        components = dict(zip(PAIRS, form))
        matrix = tuple(tuple(components.get((i, j), 0) for j in AXES) for i in AXES)
        derivative = tuple(matrix[i][j] - matrix[j][i] for i, j in PAIRS)
        assert derivative == form
        # For lattice generators e_i,e_j the cocycle defect exponent in
        # units of 2*pi*i is matrix[i][j], which suffices by bilinearity.
        assert all(isinstance(x, int) for row in matrix for x in row)
        half_skew_matrices.append(matrix)
    for i, j in product(AXES, repeat=2):
        assert sum(matrix[i][j] for matrix in half_skew_matrices) == 0
    # The 12 and 13 curvature components generate the diagonal trace-zero algebra.
    assert tuple(form[0] for form in Z) == (1, 0, -1)
    assert tuple(form[1] for form in Z) == (0, 1, -1)


def check():
    assert sign(ORDER) == 1
    gram = tuple(tuple(cup(left, right) for right in Z) for left in Z)
    assert gram == ((2, -1, -1), (-1, 2, -1), (-1, -1, 2))
    assert tuple(map(sum, zip(*Z))) == (0,) * 6
    check_connection()

    metric = blocks(A, B)
    inverse_metric = blocks(inverse2(A), inverse2(B))
    identity = tuple(tuple(int(i == j) for j in AXES) for i in AXES)
    assert mul(metric, inverse_metric) == identity
    leading_minors = tuple(det(tuple(row[:n] for row in metric[:n])) for n in range(1, 5))
    assert leading_minors == (2, 3, 2, 1)
    volume = 1

    entry_forms = tuple(tuple(int(i == j) for j in range(6)) for i in range(6))
    star_columns = tuple(hodge2(form, inverse_metric, volume) for form in entry_forms)
    for pair, form, star_column in zip(PAIRS, entry_forms, star_columns):
        assert hodge2(star_column, inverse_metric, volume) == form
        complement = tuple(i for i in AXES if i not in pair)
        coefficient, support = clifford_product(pair, AXES)
        assert (support, -coefficient) == (complement, wedge_sign(pair, complement))

    reordered = tuple(
        tuple(skew(form)[ORDER[i]][ORDER[j]] for i, j in PAIRS) for form in Z
    )
    mixed = tuple(((form[1], form[2]), (form[3], form[4])) for form in reordered)
    assert mixed == (((1, 0), (0, -1)), ((0, 1), (1, 1)), ((-1, -1), (-1, 0)))
    assert all(form[0] == form[5] == 0 for form in reordered)
    for matrix in mixed:
        assert det(matrix) == -1
        assert mul(mul(matrix, inverse2(B)), transpose(matrix)) == A

    for epsilon in (1, -1):
        for form in reordered:
            curvature = tuple(epsilon * x for x in form)
            star = hodge2(curvature, inverse_metric, volume)
            assert star == curvature
            assert hodge2(curvature, inverse_metric, -volume) == tuple(-x for x in curvature)
            assert cup(curvature, curvature) == 2
            assert stress(curvature, metric, inverse_metric) == ((0, 0, 0, 0),) * 4
    # At the square metric the positive square of z_2 alone does not give self-duality.
    assert hodge2(reordered[1], identity, 1) != reordered[1]
    square_inverse = tuple(tuple(Fraction(x) for x in row) for row in identity)
    square_stresses = [stress(form, identity, square_inverse) for form in Z]
    square_total_stress = tuple(
        tuple(sum(tensor[i][j] for tensor in square_stresses) for j in AXES) for i in AXES
    )
    assert square_total_stress == ((0, 0, 0, 2), (0, 0, 2, 0), (0, 2, 0, 0), (2, 0, 0, 0))

    # The lattice pairing has zero diagonal and is symmetric. Thus the
    # square of every integral form is even, as required for SU(2) parity.
    for i, left in enumerate(entry_forms):
        assert cup(left, left) == 0
        for right in entry_forms[i + 1:]:
            assert cup(left, right) == cup(right, left)

    line_indices = tuple(index(form) for form in Z)
    assert line_indices == (1, 1, 1)
    assert tuple(index(tuple(-x for x in form)) for form in Z) == line_indices
    assert sum(cup(left, right) for left, right in combinations(Z, 2)) == -3
    # For signed SD curvature the negative spin action is zero, and any
    # nonzero component obstructs a parallel section in each summand.
    kernel_dimensions = tuple((int(ind), 0) for ind in line_indices)
    totals = tuple(map(sum, zip(*kernel_dimensions)))
    assert totals == (3, 0)

    # Fixed old zero-Gram example lambda=2e13, r=e14, tested only as an index probe.
    lam, r = (0, 2, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0)
    assert cup(lam, lam) == cup(lam, r) == cup(r, r) == 0
    old_summand_indices = {}
    for weight, (a, b) in SM_WEIGHTS.items():
        eta = tuple(a * x + b * y for x, y in zip(lam, r))
        by_sign = {}
        for epsilon, label in ((1, "3"), (-1, "bar3")):
            indices = []
            for form in Z:
                twisted = tuple(epsilon * x + y for x, y in zip(form, eta))
                line_index = index(twisted)
                assert line_index == 1 + epsilon * cup(form, eta)
                indices.append(int(line_index))
            assert sum(indices) == 3
            by_sign[label] = tuple(indices)
        old_summand_indices[weight] = by_sign
    assert old_summand_indices["u^c"] == {"3": (1, -3, 5), "bar3": (1, 5, -3)}

    return {
        "basis_original_2forms_1_based": ["12", "13", "14", "23", "24", "34"],
        "coordinate_order_1_based": [i + 1 for i in ORDER],
        "periods_original": Z,
        "periods_reordered": reordered,
        "wedge_gram": gram,
        "metric_reordered": metric,
        "inverse_metric_reordered": inverse_metric,
        "leading_principal_minors": leading_minors,
        "volume": volume,
        "mixed_matrices": mixed,
        "hodge2_reordered": transpose(star_columns),
        "line_stress_over_4pi_squared": [stress(form, metric, inverse_metric) for form in reordered],
        "square_metric_total_stress_over_4pi_squared_original": square_total_stress,
        "curvature_coefficient_trace": list(map(sum, zip(*Z))),
        "holonomy_lie_algebra_dimension": 2,
        "chern_number_c2": -3,
        "line_indices_each_sign": line_indices,
        "kernel_dimensions_each_line_either_sign": kernel_dimensions,
        "kernel_dimensions_each_trivial_sm_weight_either_rep": {weight: totals for weight in SM_WEIGHTS},
        "old_zero_gram_summand_indices": old_summand_indices,
    }


def exact_json_number(value):
    if isinstance(value, Fraction):
        return value.numerator if value.denominator == 1 else str(value)
    raise TypeError(type(value).__name__)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the exact checks are evaluated.")
    print(json.dumps(check(), sort_keys=True, separators=(",", ":"), default=exact_json_number))
