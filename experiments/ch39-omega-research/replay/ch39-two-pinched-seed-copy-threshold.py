"""Exact rational tests for the two-seed copy threshold in Chapter 39."""

import argparse
from fractions import Fraction
import json


def determinant(matrix):
    return matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]


def trace(matrix):
    return matrix[0][0] + matrix[1][1]


def scale(factor, matrix):
    return tuple(tuple(factor * value for value in row) for row in matrix)


def add(left, right):
    return tuple(tuple(x + y for x, y in zip(row_l, row_r)) for row_l, row_r in zip(left, right))


def subtract(left, right):
    return add(left, scale(-1, right))


def squared(matrix):
    return tuple(
        tuple(sum(matrix[i][k] * matrix[k][j] for k in range(2)) for j in range(2))
        for i in range(2)
    )


def quadratic(matrix, vector):
    return sum(vector[i] * matrix[i][j] * vector[j] for i in range(2) for j in range(2))


def assert_positive_definite(matrix):
    assert matrix[0][1] == matrix[1][0]
    assert matrix[0][0] > 0 and determinant(matrix) > 0


def pinched(slope):
    return ((Fraction(1), slope / 2), (slope / 2, slope**2))


def probe_ratio(a_squared, b_squared, vector):
    return quadratic(a_squared, vector) / quadratic(b_squared, vector)


def fixed_pair():
    a, b = pinched(Fraction(1)), pinched(Fraction(2))
    a_squared, b_squared = squared(a), squared(b)
    lower, upper = Fraction(2, 9), Fraction(9, 8)
    assert_positive_definite(subtract(a, scale(lower, b)))
    assert_positive_definite(subtract(scale(upper, b), a))
    large = probe_ratio(a_squared, b_squared, (3, -1))
    small = probe_ratio(a_squared, b_squared, (-1, 2))
    assert large / small == Fraction(260, 9) > (upper / lower) ** 2

    likelihood_min = (a[1][1] / b[1][1]) ** 3
    likelihood_max = (a[0][0] / b[0][0]) ** 3
    contrast = likelihood_max - likelihood_min
    target_a = scale(Fraction(1, 2), a_squared)
    emit_min = scale(1 / contrast, subtract(scale(likelihood_max, b_squared), target_a))
    emit_max = scale(1 / contrast, subtract(target_a, scale(likelihood_min, b_squared)))
    assert_positive_definite(emit_min)
    assert_positive_definite(emit_max)
    # The two tests act on the orthogonal words 111 and 000.
    trace_weight_min = trace(emit_min) / b[1][1] ** 3
    trace_weight_max = trace(emit_max) / b[0][0] ** 3
    assert 0 < trace_weight_min <= 1 and 0 < trace_weight_max <= 1
    output_a = add(scale(likelihood_min, emit_min), scale(likelihood_max, emit_max))
    output_b = add(emit_min, emit_max)
    assert output_a == target_a and output_b == b_squared
    success_a = trace(output_a) / trace(a) ** 3
    success_b = trace(output_b) / trace(b) ** 3
    assert (success_a, success_b) == (Fraction(5, 32), Fraction(19, 125))
    return {
        "excluded_input_copies": 2,
        "minimum_input_copies": 3,
        "two_copy_order_ratio_bound": (upper / lower) ** 2,
        "ratio_of_target_probes": large / small,
        "success_on_slope_1": success_a,
        "success_on_slope_2": success_b,
        "trace_spectrum_nonzero": [trace_weight_min, trace_weight_max],
    }


def pair_for_copy_cap(copies):
    slope = Fraction(1, 4 ** (copies + 1))
    a, b = pinched(slope), pinched(2 * slope)
    assert_positive_definite(subtract(a, scale(Fraction(1, 8), b)))
    assert_positive_definite(subtract(scale(2, b), a))
    a_squared, b_squared = squared(a), squared(b)
    large = probe_ratio(a_squared, b_squared, (1, 0))
    small = probe_ratio(a_squared, b_squared, (-slope / 2, 1))
    assert large >= Fraction(1, 4)
    assert 0 < small <= Fraction(9, 4) * slope**2
    assert large / small >= 1 / (9 * slope**2) > 16**copies
    return {
        "copy_cap": copies,
        "input_slopes": [slope, 2 * slope],
        "order_ratio_bound": 16**copies,
        "ratio_of_target_probes": large / small,
    }


def positive_integer(value):
    copies = int(value)
    if copies < 1:
        raise argparse.ArgumentTypeError("copy cap must be at least one")
    return copies


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("copies", type=positive_integer, nargs="*", default=[1, 2, 3, 4])
    args = parser.parse_args()
    report = {"fixed_pair": fixed_pair(), "copy_caps": [pair_for_copy_cap(k) for k in args.copies]}
    print(json.dumps(report, default=str, indent=2))


if __name__ == "__main__":
    main()
