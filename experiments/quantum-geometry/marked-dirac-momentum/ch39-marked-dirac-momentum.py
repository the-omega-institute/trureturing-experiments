#!/usr/bin/env python3
"""Exact Laurent coefficients for the marked spatial Dirac bracket."""

from fractions import Fraction


ZERO = (Fraction(0), Fraction(0))
ONE = {0: (Fraction(1), Fraction(0))}


def combine(left, right, factor=1):
    result = left.copy()
    for mode, (real, imag) in right.items():
        old_real, old_imag = result.get(mode, ZERO)
        result[mode] = old_real + factor * real, old_imag + factor * imag
    return {mode: value for mode, value in result.items() if value != ZERO}


def product(left, right):
    result = {}
    for mode, (real, imag) in left.items():
        for other_mode, (other_real, other_imag) in right.items():
            term = real * other_real - imag * other_imag, real * other_imag + imag * other_real
            result = combine(result, {mode + other_mode: term})
    return result


def derivative(series):
    return {mode: (-mode * imag, mode * real) for mode, (real, imag) in series.items() if mode}


def cosine(n):
    return {n: (Fraction(1, 2), Fraction(0)), -n: (Fraction(1, 2), Fraction(0))}


def sine(n):
    return {n: (Fraction(0), Fraction(-1, 2)), -n: (Fraction(0), Fraction(1, 2))}


def mean(series):
    real, imag = series.get(0, ZERO)
    assert imag == 0
    return real


def field_bracket(first, second):
    return combine(product(first, derivative(second)), product(second, derivative(first)), -1)


def check_fixture(epsilon, momentum):
    jacobian = combine(ONE, cosine(1), epsilon)
    b, c, d = cosine(1), sine(2), sine(1)

    def compensate(field):
        return combine(field, ONE, -mean(product(jacobian, field)))

    def reduced_bracket(first, second):
        return field_bracket(compensate(first), compensate(second))

    def variation_of_mean(direction, field):
        variation = derivative(product(jacobian, compensate(direction)))
        return mean(product(variation, field))

    ordinary = field_bracket(b, c)
    assert ordinary == combine(combine({}, cosine(1), Fraction(3, 2)), cosine(3), Fraction(1, 2))
    corrected = reduced_bracket(b, c)
    assert corrected == combine(ordinary, cosine(2), -epsilon)
    momentum_density = combine({}, cosine(2), momentum)
    integrated_density = product(jacobian, momentum_density)
    assert mean(integrated_density) == 0
    assert mean(product(integrated_density, ordinary)) == epsilon * momentum / 2
    assert mean(product(integrated_density, corrected)) == 0

    frozen_sum, variation_sum = {}, {}
    for first, second, third in ((b, c, d), (c, d, b), (d, b, c)):
        frozen_sum = combine(frozen_sum, reduced_bracket(reduced_bracket(first, second), third))
        variation_sum = combine(variation_sum, derivative(second), -variation_of_mean(third, first))
        variation_sum = combine(variation_sum, derivative(first), variation_of_mean(third, second))
    expected = combine(combine({}, cosine(2), 2 - epsilon**2 / 2), cosine(1), -3 * epsilon / 4)
    assert frozen_sum == expected
    assert combine(frozen_sum, variation_sum) == {}


if __name__ == '__main__':
    for displacement in (Fraction(-1, 2), Fraction(1, 5), Fraction(3, 4)):
        check_fixture(displacement, Fraction(2, 7))
    print('marked compensation and exact Jacobiator cancellation verified')
