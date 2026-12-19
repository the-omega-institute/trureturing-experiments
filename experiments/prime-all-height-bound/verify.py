#!/usr/bin/env python3
"""Verify a rational upper bound for the normalized all-height coefficient."""

from fractions import Fraction
from math import ceil, factorial, floor

TRIAL = (
    (100175, 84931, -20685, 1915, -57),
    (100149, 71687, -25145, 3212, -131),
)
DENOMINATOR = 100000
GRID = 512
CUTOFF = 27
SCALE = 10**24


def evaluate(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = value * x + coefficient
    return value


def multiply_intervals(first, second):
    products = [x * y for x in first for y in second]
    return min(products), max(products)


def polynomial_interval(coefficients, endpoints):
    lower, upper = 0, 0
    for coefficient in reversed(coefficients):
        lower, upper = multiply_intervals((lower, upper), endpoints)
        lower += coefficient
        upper += coefficient
    return lower, upper


def weighted_second_derivative(coefficients, decay):
    padded = [*coefficients, 0, 0]
    return [
        (k + 2) * (k + 1) * padded[k + 2]
        - 2 * decay * (k + 1) * padded[k + 1]
        + decay**2 * coefficient
        for k, coefficient in enumerate(coefficients)
    ]


def jth_exponential_sum(order, x):
    return sum(x**j / factorial(j) for j in range(order + 1))


def exponential_upper(x):
    assert 0 <= x < 42
    next_term = x**41 / factorial(41)
    return jth_exponential_sum(40, x) + next_term / (1 - x / 42)


def lower_grid(x):
    return Fraction(floor(x * SCALE), SCALE)


def upper_grid(x):
    return Fraction(ceil(x * SCALE), SCALE)


def decay_intervals():
    # The alternating series bounds exp(-1/(2*GRID)) on both sides.
    step = Fraction(-1, 2 * GRID)
    ratio_lower = jth_exponential_sum(9, step)
    ratio_upper = jth_exponential_sum(10, step)
    lower, upper = Fraction(1), Fraction(1)
    yield lower, upper
    for _ in range(GRID * CUTOFF):
        lower = lower_grid(lower * ratio_lower)
        upper = upper_grid(upper * ratio_upper)
        yield lower, upper


def triangle_polynomials(left, right):
    # R(v) = P(v) + exp(-v/2) Q(v). For A_k = 2^(k+1) k!,
    # int_0^v x^k exp(-x/2) dx = A_k(1 - exp(-v/2) T_k(v)),
    # where T_k(v) = sum_{j=0}^k (v/2)^j/j!.
    polynomial = [Fraction(0), Fraction(0), Fraction(1, 2)]
    exponential = [Fraction(0)] * (len(left) + len(right))
    for k, coefficient in enumerate(x + y for x, y in zip(left, right)):
        moment = 2 ** (k + 1) * factorial(k)
        next_moment = 2 ** (k + 2) * factorial(k + 1)
        polynomial[0] += coefficient * next_moment
        polynomial[1] -= coefficient * moment
        for j in range(k + 1):
            exponential[j + 1] += coefficient * moment / (2**j * factorial(j))
        for j in range(k + 2):
            exponential[j] -= coefficient * next_moment / (2**j * factorial(j))
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            degree = i + j + 1
            moment = x * y * factorial(i) * factorial(j) * 2 ** (degree + 1)
            polynomial[0] += moment
            for k in range(degree + 1):
                exponential[k] -= moment / (2**k * factorial(k))
    return polynomial, exponential


def negative_value_upper(polynomial, exponential, point, decay):
    first = multiply_intervals((evaluate(polynomial, point),) * 2, decay)
    second = multiply_intervals(
        (evaluate(exponential, point),) * 2, (decay[0] ** 2, decay[1] ** 2)
    )
    return max(0, -first[0] - second[0])


def negative_integral_upper(polynomial, exponential):
    # Write W(v) = exp(-v/2) R(v). A linear interpolant to W differs
    # pointwise by at most M (v-a)(b-v)/2 when |W''| <= M on [a,b].
    # Convexity of the negative part and integration give the cell bound.
    second_polynomial = weighted_second_derivative(polynomial, Fraction(1, 2))
    second_exponential = weighted_second_derivative(exponential, Fraction(1))
    width = Fraction(1, GRID)
    total = Fraction(0)
    left_point = Fraction(0)
    decay_grid = decay_intervals()
    left_decay = next(decay_grid)
    left_negative = negative_value_upper(polynomial, exponential, left_point, left_decay)
    for right_decay in decay_grid:
        right_point = left_point + width
        right_negative = negative_value_upper(polynomial, exponential, right_point, right_decay)
        endpoints = left_point, right_point
        decay = right_decay[0], left_decay[1]
        first = multiply_intervals(polynomial_interval(second_polynomial, endpoints), decay)
        second = multiply_intervals(
            polynomial_interval(second_exponential, endpoints), (decay[0] ** 2, decay[1] ** 2)
        )
        curvature = max(abs(first[0] + second[0]), abs(first[1] + second[1]))
        total += upper_grid(width * (left_negative + right_negative) / 2 + width**3 * curvature / 12)
        left_point, left_decay, left_negative = right_point, right_decay, right_negative
    return total


def verify():
    left, right = [tuple(Fraction(x, DENOMINATOR) for x in row) for row in TRIAL]
    budget = sum(
        sum(x * y * factorial(i + j) for i, x in enumerate(row) for j, y in enumerate(row))
        for row in (left, right)
    )
    assert 6 * budget <= CUTOFF
    # The published triangle estimate gives R(v) >= v^2/12 for v >= 6*budget.
    signed = 2 * (2 - sum(x * factorial(i) for i, x in enumerate(left))) * (
        2 - sum(y * factorial(j) for j, y in enumerate(right))
    )
    negative = negative_integral_upper(*triangle_polynomials(left, right))
    upper = upper_grid(exponential_upper(budget / 2) * (signed + 2 * negative))
    assert upper < Fraction(53931, 10000)
    print("energy =", budget)
    print("weighted negative-part integral upper bound =", negative)
    print("normalized coefficient upper bound =", upper)
    print("verified G < 53931/10000")


if __name__ == "__main__":
    verify()
