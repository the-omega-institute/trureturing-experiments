"""Exact Jacobian and flat identities for the nested two-weak-leg comparison."""

from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, QQ, Rational, expand, eye, sqrt, symbols

source = Path(__file__).with_name("native-qian-strong-middle-last-replay.py")
rotations = run_path(str(source))["ROTATIONS"][1:]
identity = eye(3)
actions = [(rotation, (rotation-identity).nullspace()[0]) for rotation in rotations]


def verify_jacobians(meridian, angular, field, expected):
    metric = angular*identity + (Rational(1, 2)-angular)*(
        meridian*meridian.T/meridian.dot(meridian)
    )
    count = 0
    for (first, seed), (comparison, comparison_axis), (_, axis) in product(actions, repeat=3):
        if seed.cross(comparison_axis).is_zero_matrix:
            continue
        if not axis.dot(meridian) or axis.cross(meridian).is_zero_matrix:
            continue
        weak = (comparison-identity)*seed
        if weak.dot(axis) or weak.dot(meridian):
            continue

        covector = metric*axis
        first_row = (first.T-identity)*covector
        comparison_row = (comparison.T-identity)*covector
        assert not any(field.from_sympy(row.dot(seed)) for row in (first_row, comparison_row))
        determinant = seed.dot(first_row.cross(comparison_row))
        assert field.from_sympy(determinant) != field.zero
        count += 1
    assert count == expected
    print(f"Meridian {tuple(meridian)}: {count} invertible initial-right Jacobians.")


def verify_flat_identities():
    epsilon = symbols("epsilon")
    axis, strong_offset, leading_weak, native_weak, last_change, comparator_change = (
        Matrix(symbols(f"{name}:3")) for name in ("w", "m", "p", "u", "v", "q")
    )
    first = epsilon**2*native_weak
    middle = axis+epsilon*strong_offset
    last = -epsilon*leading_weak+epsilon**2*last_change
    compare_first = epsilon*leading_weak+epsilon**2*comparator_change
    compare_last = first+middle+last-compare_first
    total_change = comparator_change+last_change-native_weak

    native_area = first.cross(middle)+first.cross(last)+middle.cross(last)
    compare_area = compare_first.cross(compare_last)
    area_coefficient = (native_area-compare_area).applyfunc(lambda e: expand(e).coeff(epsilon, 2))
    assert (area_coefficient+total_change.cross(axis)).applyfunc(expand).is_zero_matrix

    clock_gap = sum(item.dot(item) for item in (first, middle, last)) - sum(
        item.dot(item) for item in (compare_first, compare_last)
    )
    expected_clock = (
        2*axis.dot(total_change)-4*axis.dot(last_change)
        + 4*strong_offset.dot(leading_weak)-4*leading_weak.dot(leading_weak)
    )
    assert expand(clock_gap).coeff(epsilon, 2) == expand(expected_clock)

    physical = Matrix([[symbols(f"g{min(i,j)}{max(i,j)}") for j in range(3)] for i in range(3)])
    first_right = first.dot(physical*middle)
    last_right = middle.dot(physical*last)
    compare_right = compare_first.dot(physical*compare_last)
    right_coefficient = expand(last_right+compare_right-first_right).coeff(epsilon, 2)
    expected_right = axis.dot(physical*total_change)-2*leading_weak.dot(physical*leading_weak)
    assert right_coefficient == expand(expected_right)
    print("Planar area, round-clock, and physical right-angle coefficients agree exactly.")


if __name__ == "__main__":
    verify_jacobians(Matrix([1, 1, 1]), (5-2*sqrt(6))/6, QQ.algebraic_field(sqrt(6)), 144)
    verify_jacobians(Matrix([1, 0, 0]), (3-2*sqrt(2))/4, QQ.algebraic_field(sqrt(2)), 128)
    verify_jacobians(Matrix([1, 1, 0]), (3-2*sqrt(2))/4, QQ.algebraic_field(sqrt(2)), 68)
    verify_flat_identities()
