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


def endpoint_polynomial(defect):
    return 1 - 56 * defect + 80 * defect**2


def check_monotonicity_constants():
    epsilon = Fraction(1, 8)
    x = Fraction(3, 20)
    root = Fraction(9, 10)
    assert epsilon / 6 < x**2
    assert 1 - 2 * epsilon / 3 > root**2
    assert (1 - x**2) * (1 - 4 * epsilon / 3) > root**2
    assert root - 2 * x == Fraction(3, 5)
    assert 3 * x / root == Fraction(1, 2)
    upper_g_derivative = x * (6 + 4 * epsilon / 3) / root
    assert upper_g_derivative == Fraction(37, 36)
    assert upper_g_derivative + 4 * (root - 2 * x) * (3 * x / root - 2) < 0


def check_endpoint():
    # Insert d = (7 - 2 sqrt(11)) / 20 into the polynomial.
    rational = Fraction(7, 20)
    radical = -Fraction(1, 10)
    assert 1 - 56 * rational + 80 * (rational**2 + 11 * radical**2) == 0
    assert -56 * radical + 160 * rational * radical == 0
    assert radical < 0
    assert 0 < Fraction(11, 600) < Fraction(1, 48)
    assert endpoint_polynomial(Fraction(11, 600)) == Fraction(1, 4500)
    assert endpoint_polynomial(Fraction(1, 48)) < 0
    assert -56 + 160 * Fraction(1, 48) < 0
    assert 6 * Fraction(11, 600) == Fraction(11, 100)
    assert 6 * Fraction(1, 48) == Fraction(1, 8)
    raw_rational = 49 - 6 * rational
    raw_radical = -6 * radical
    assert raw_rational == Fraction(469, 10)
    assert raw_radical == Fraction(6, 10)
    assert raw_rational / 625 == Fraction(469, 6250)
    assert raw_radical / 625 == Fraction(6, 6250)


def check_two_singular_cutoff():
    epsilon = Fraction(3, 16)
    endpoint = Fraction(1, 4)
    assert 12 - 5 * epsilon / 2 > 11
    assert 12 + 2 * epsilon < 13
    assert endpoint * (1 - endpoint) == epsilon
    assert epsilon / 6 == endpoint**2 / 2
    assert 2 - Fraction(7, 13) / 4 == Fraction(97, 52) > Fraction(5, 4)
    assert Fraction(14, 13) - 1 > Fraction(49, 169) / 4

    skew_threshold = 1 - Fraction(7, 26) * (Fraction(1, 4) - 3 * endpoint**2) - endpoint
    tangent_rate = 1 - Fraction(21, 13) * endpoint
    assert skew_threshold == Fraction(305, 416)
    assert tangent_rate == Fraction(31, 52)
    endpoint_margin = 2 * skew_threshold**2 - Fraction(59, 52) + Fraction(29, 26) * endpoint**2
    slope_margin = 4 * skew_threshold * tangent_rate - Fraction(58, 26) * endpoint
    assert endpoint_margin == Fraction(881, 86528) > 0
    assert slope_margin == Fraction(6439, 5408) > 0
    assert 49 - epsilon == Fraction(781, 16)
    assert (49 - epsilon) / 625 == Fraction(781, 10000)
    assert Fraction(153, 48)**2 < 11
    print("Exact two-singular-value checks hold for raw purity below 781/16.")


def check_tighter_deficit_cutoff():
    endpoint = Fraction(127, 500)
    endpoint_squared = endpoint**2
    epsilon = 3 * endpoint_squared
    reserve_rate = Fraction(3, 2)
    remainder_cap = Fraction(1, 6)
    assert 12 - 5 * epsilon / 2 > 11 and 12 + 2 * epsilon < 13
    assert 1 - epsilon - (2 * epsilon)**2 > Fraction(9, 16)
    assert 2 * epsilon < reserve_rate / 2
    assert epsilon < remainder_cap * (reserve_rate - remainder_cap)

    remainder_ratio = remainder_cap / (reserve_rate - remainder_cap)
    deficit_coefficient = (4 + 6 * remainder_ratio) / 2
    maximum_deficit = 3 * (1 + remainder_ratio) * endpoint_squared
    assert remainder_ratio == Fraction(1, 8)
    assert deficit_coefficient == Fraction(19, 8)
    assert maximum_deficit == (1 + deficit_coefficient) * endpoint_squared < Fraction(1, 4)

    # The squared comparison for sqrt(1-u) has factor 3/20-u/5-u^2/25 after removing u^2.
    assert Fraction(3, 20) - maximum_deficit / 5 - maximum_deficit**2 / 25 > 0
    assert 1 - maximum_deficit / 2 - maximum_deficit**2 / 5 > 0
    assert 5 * endpoint < 2 - maximum_deficit / 2 - maximum_deficit**2 / 5
    assert 4 * (1 - maximum_deficit / 2) >= 3

    skew_threshold = 1 - endpoint - endpoint_squared / 4 - endpoint_squared**2 / 20
    product_derivative_cap = (2 * deficit_coefficient + Fraction(1, 2)) * maximum_deficit
    slope = 1 - 2 * endpoint * (deficit_coefficient / 4 + product_derivative_cap / 10)
    product_loss = (deficit_coefficient - 1) / 2 + (deficit_coefficient + 1)**2 * endpoint_squared / 3
    endpoint_margin = 2 * skew_threshold**2 - 1 - endpoint_squared
    slope_margin = 4 * skew_threshold * slope - 2 * endpoint * product_loss
    assert skew_threshold > 0 and slope > 0
    assert endpoint_margin > Fraction(29, 100000) and slope_margin > Fraction(139, 100)
    cutoff = (49 - epsilon) / 625
    assert cutoff == Fraction(12201613, 156250000) < Fraction(781, 10000)
    print(f"Tighter deficit cutoff is {cutoff}, with positive constant and slope margins.")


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
    check_monotonicity_constants()
    check_endpoint()
    print('Exact scalar checks hold for the strict PPT purity gap.')
    check_two_singular_cutoff()
    check_tighter_deficit_cutoff()
    check_lower_witness()
