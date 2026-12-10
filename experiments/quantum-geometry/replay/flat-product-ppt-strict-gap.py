"""Exact finite checks for the full-model PPT endpoint obstruction."""

from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def multiply(left, right):
    """Multiply monomial supports in F2[p,q]/(p**5,q**5)."""
    result = set()
    for (i, j), (k, ell) in product(left, right):
        power = (i + k, j + ell)
        if max(power) < 5:
            result.symmetric_difference_update({power})
    return result


def check_projective_class():
    p_inverse = {(i, 0) for i in range(4)}
    q_inverse = {(0, j) for j in range(4)}
    p_fifth = {(0, 0), (1, 0), (4, 0)}
    q_fifth = {(0, 0), (0, 1), (0, 4)}
    assert multiply(p_inverse, p_fifth) == {(0, 0)}
    assert multiply(q_inverse, q_fifth) == {(0, 0)}
    dual_class = multiply({(0, 0), (1, 0), (0, 1)}, multiply(p_inverse, q_inverse))
    assert {power for power in dual_class if sum(power) == 7} == {(4, 3), (3, 4)}
    print("Stiefel–Whitney inverse has degree-seven term p^4 q^3 + p^3 q^4.")


def coefficient(row, column):
    """Return formal coefficient and sign in the double-alternating basis."""
    i, a = row
    j, b = column
    if i == j or a == b:
        return None, 0
    first = tuple(sorted((i, j)))
    second = tuple(sorted((a, b)))
    sign = 1 if (i < j) == (a < b) else -1
    return (first, second), sign


def check_block_identities():
    axes = range(5)
    coordinates = list(product(axes, repeat=2))
    for (i, a), (j, b) in product(coordinates, repeat=2):
        key, sign = coefficient((i, a), (j, b))
        assert coefficient((j, b), (i, a)) == (key, sign)
        assert coefficient((i, b), (j, a)) == (key, -sign)
        if i == j or a == b:
            assert sign == 0

    # Coordinate form after arbitrary local orthonormal bases are aligned.
    plane, complement = range(2), range(2, 5)
    rectangle = list(product(plane, plane))
    side_a = list(product(plane, complement))
    side_b = list(product(complement, plane))
    inner = list(product(complement, complement))
    switched = {
        ((i, b), (j, a))
        for (i, a), (j, b) in product(side_a, side_b)
    }
    assert switched == set(product(rectangle, inner))
    assert len(side_a) + len(side_b) == 12 and len(inner) == 9

    shared_four_space = range(4)
    last_line = (4,)
    switched = {
        ((i, b), (j, a))
        for (i, a), (j, b) in product(
            product(complement, shared_four_space), product(plane, last_line)
        )
    }
    assert switched == set(
        product(product(complement, last_line), product(plane, shared_four_space))
    )
    print("Rectangle block exchanges hold coefficient by coefficient.")


def check_rational_gap():
    epsilon = Fraction(1, 100)
    first_rectangle_threshold = 1 - epsilon / 6
    first_leakage = epsilon / 3
    root_upper = Fraction(289, 5000)
    high_magnitude = Fraction(4949, 5000)
    second_rectangle_threshold = Fraction(109, 125)
    assert 9 + 3 * first_rectangle_threshold == 12 - epsilon / 2
    assert 12 - epsilon / 2 > 11 + 2 * epsilon
    assert 13 - 2 * epsilon > 12
    assert 1 - epsilon / 2 > Fraction(1, 2)
    assert Fraction(1, 2) < high_magnitude < 1
    assert high_magnitude * (1 - high_magnitude) > epsilon
    assert 1 - first_rectangle_threshold**2 <= first_leakage < root_upper**2
    assert high_magnitude**2 > (second_rectangle_threshold + 2 * root_upper) ** 2 + first_leakage
    assert high_magnitude**2 > 4 * (first_leakage + 1 - second_rectangle_threshold**2)
    raw_purity_bound = 49 - epsilon
    assert raw_purity_bound == Fraction(4899, 100)
    assert raw_purity_bound / 625 == Fraction(4899, 62500)
    print("The rational comparisons give the raw purity threshold 4899/100.")


def check_lower_witness():
    fixture = run_path(str(Path(__file__).with_name("flat-product-ppt-purity.py")))
    weights = dict.fromkeys(fixture["five_cyclic_rectangles"](), 1)
    fixture["check_attaining_gram"](5, weights, [1] * 5 + [2] * 10, Fraction(9, 125))
    print("Five disjoint unit rectangles attain raw purity 45.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run this exact replay with Python assertions enabled.")
    check_projective_class()
    check_block_identities()
    check_rational_gap()
    check_lower_witness()
