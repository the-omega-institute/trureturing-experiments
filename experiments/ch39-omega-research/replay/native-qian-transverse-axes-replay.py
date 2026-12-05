"""Verify the right-join obstruction along every fixed transverse Cayley axis."""

from collections import Counter
from itertools import product

from sympy import Poly, QQ, Rational, gcd, sqrt, symbols


X, Y = symbols("x y")
ROOT_SIX = sqrt(6)
FIELD = QQ.algebraic_field(ROOT_SIX)


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def difference(left, right):
    return tuple(a - b for a, b in zip(left, right))


def angular(left, right):
    return dot(left, right) - Rational(1, 3) * sum(left) * sum(right)


def metric(left, right):
    transverse = angular(left, right)
    return (Rational(5, 6) * transverse + Rational(1, 6) * sum(left) * sum(right), -transverse / 3)


def derivative(direction, left, right):
    radial = sum(direction) * angular(left, right)
    mixed = sum(right) * angular(direction, left) + sum(left) * angular(direction, right)
    return (-(2 * radial + mixed) / 9, (radial + mixed) / 9)


def connection(vector, test):
    first = derivative(vector, vector, test)
    second = derivative(test, vector, vector)
    return tuple(a - b / 2 for a, b in zip(first, second))


def rotate(shift, first_sign, second_sign, vector):
    signs = (first_sign, second_sign, first_sign * second_sign)
    return tuple(signs[i] * vector[(i - shift) % 3] for i in range(3))


def common_factors():
    leading = (X, Y, -X - Y)
    second = (-(X**2 + X * Y + Y**2) / 3,) * 3
    orbit = [
        (rotate(shift, a, b, leading), rotate(shift, a, b, second))
        for shift, a, b in product(range(3), (1, -1), (1, -1))
    ]
    assert len({u for u, _ in orbit}) == 12
    factor_counts = Counter()
    candidates = 0
    for (start, start_second), (mid, mid_second), (end, end_second) in product(orbit, repeat=3):
        if start == mid or mid == end:
            continue
        candidates += 1
        p, q = difference(mid, start), difference(end, mid)
        quadratic_parts = metric(p, q)
        quadratic = Poly((quadratic_parts[0] + ROOT_SIX * quadratic_parts[1]).subs(Y, 1), X, domain=FIELD)
        at_infinity = quadratic.nth(2) == 0
        if not at_infinity and quadratic.degree() == 0:
            continue

        p_second = difference(mid_second, start_second)
        q_second = difference(end_second, mid_second)
        cubic_parts = tuple(
            a + b + c + Rational(1, 2) * (d - e)
            for a, b, c, d, e in zip(metric(p_second, q), metric(p, q_second),
                                      derivative(mid, p, q), connection(q, p), connection(p, q))
        )
        cubic = Poly((cubic_parts[0] + ROOT_SIX * cubic_parts[1]).subs(Y, 1), X, domain=FIELD)
        if at_infinity:
            assert cubic.nth(3) != 0
        finite_gcd = gcd(quadratic, cubic)
        assert not finite_gcd.is_zero
        if finite_gcd.degree() > 0:
            factor_counts[finite_gcd.monic().as_expr()] += 1
    assert candidates == 1452
    assert factor_counts == {X**2 + X + 1: 12}


def check_moving_axis():
    leading = (X, 1, -X - 1)
    second = (-(X**2 + X + 1) / 3,) * 3
    # Identity, cyclic coordinate shift, and a coordinate half-turn.
    start, mid, end = leading, rotate(2, 1, 1, leading), rotate(0, 1, -1, leading)
    start_second, mid_second, end_second = second, rotate(2, 1, 1, second), rotate(0, 1, -1, second)
    p, q = difference(mid, start), difference(end, mid)
    real_part, root_part = metric(p, q)
    quadratic = Poly(real_part + ROOT_SIX * root_part, X, domain=FIELD)
    assert quadratic == Poly((5 - 2 * ROOT_SIX) * X * (1 - X) / 3, X, domain=FIELD)
    cubic_parts = tuple(
        a + b + c + Rational(1, 2) * (d - e)
        for a, b, c, d, e in zip(metric(difference(mid_second, start_second), q),
                                  metric(p, difference(end_second, mid_second)),
                                  derivative(mid, p, q), connection(q, p), connection(p, q))
    )
    cubic_at_zero = FIELD.from_sympy((cubic_parts[0] + ROOT_SIX * cubic_parts[1]).subs(X, 0))
    assert cubic_at_zero == FIELD.from_sympy((2 * ROOT_SIX - 5) / 9)


if __name__ == "__main__":
    common_factors()
    check_moving_axis()
    print("Every orbit join has a nonzero quadratic or cubic coefficient along every fixed real transverse axis.")
    print("Verified the simple leading root and cubic correction for the moving-axis right join.")
