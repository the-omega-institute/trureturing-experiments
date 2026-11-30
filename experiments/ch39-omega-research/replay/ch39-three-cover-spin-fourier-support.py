"""Exact endpoint and elliptic group-law replay for the explicit spin cover."""

import json
from fractions import Fraction
from math import gcd


def on_curve(point):
    x, y = point
    return y * y == x**3 - x + 1


def negate(point):
    if point is None:
        return None
    x, y = point
    return x, -y


def add(left, right):
    if left is None:
        return right
    if right is None:
        return left

    x_left, y_left = left
    x_right, y_right = right
    if x_left != x_right:
        slope = (y_right - y_left) / (x_right - x_left)
    elif y_left == -y_right:
        return None
    else:
        slope = (3 * x_left**2 - 1) / (2 * y_left)

    x_sum = slope**2 - x_left - x_right
    y_sum = slope * (x_left - x_sum) - y_left
    return x_sum, y_sum


def degree_zero_class(coefficients, points):
    """Map a divisor of degree zero to its Abel sum, with None denoting O."""
    assert sum(coefficients) == 0
    total = None
    for coefficient, point in zip(coefficients, points):
        term = point if coefficient >= 0 else negate(point)
        for _ in range(abs(coefficient)):
            total = add(total, term)
    return total


def format_point(point):
    if point is None:
        return "O"
    return [str(coordinate) for coordinate in point]


def main():
    if not __debug__:
        raise RuntimeError("Run without Python's optimization flags.")

    p = Fraction(1, 4), Fraction(7, 8)
    q = Fraction(0), Fraction(1)
    assert on_curve(p) and on_curve(q)
    slope = (3 * q[0] ** 2 - 1) / (2 * q[1])
    intercept = q[1] - slope * q[0]
    assert (slope, intercept) == (Fraction(-1, 2), Fraction(1))
    assert p[1] == intercept + slope * p[0]

    # x^3 - x + 1 minus the square of the tangent line, in ascending powers.
    intersection = (1 - intercept**2, -1 - 2 * slope * intercept, -slope**2, 1)
    assert intersection == (0, 0, -p[0], 1)
    assert p[0] != 0 and p[1] * q[1] != 0
    assert -16 * (4 * (-1) ** 3 + 27) == -368
    # The finite orders of f come from the intersection. Its pole comes from y.
    base_orders = (1, 2, -3)
    ramification_indices = tuple(3 // gcd(3, order) for order in base_orders)
    assert ramification_indices == (3, 3, 1)
    spin_allowance = (1, 1, 0)
    expected_divisors = ((0, 0, 0), (0, 1, -1), (1, 1, -2))
    phases = []
    characters = []
    for character in range(3):
        divisor = []
        for order, ramification, allowance in zip(
            base_orders, ramification_indices, spin_allowance
        ):
            order_t = ramification * order // 3
            assert 3 * order_t == ramification * order
            # a t^j is a section precisely when e ord(a) + j ord(t) >= -allowance.
            coefficient = (character * order_t + allowance) // ramification
            lowest_section_order = -ramification * coefficient + character * order_t
            assert lowest_section_order >= -allowance
            assert lowest_section_order - ramification < -allowance
            divisor.append(coefficient)

        assert tuple(divisor) == expected_divisors[character]
        line_class = degree_zero_class(divisor, (p, q, None))
        phase = negate(line_class)
        phases.append(phase)
        characters.append(
            {
                "character_exponent": character,
                "divisor_coefficients_P_Q_O": divisor,
                "line_class": format_point(line_class),
                "fourier_support": format_point(phase),
            }
        )

    twice_q = add(q, q)
    assert twice_q == (Fraction(1, 4), Fraction(-7, 8))
    assert on_curve(twice_q)
    assert twice_q[0].denominator > 1  # Nagell–Lutz excludes torsion.
    assert add(p, twice_q) is None
    assert tuple(phases) == (None, negate(q), q)
    assert len(set(phases)) == 3

    print(
        json.dumps(
            {
                "intersection_coefficients_ascending": [
                    str(coefficient) for coefficient in intersection
                ],
                "f_valuations_P_Q_O": base_orders,
                "ramification_indices": ramification_indices,
                "twice_Q": format_point(twice_q),
                "characters": characters,
                "distinct_fourier_support_points": len(set(phases)),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
