#!/usr/bin/env python3
"""Exact Laurent coefficients for the frozen material Jacobi defect."""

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


def euler(series):
    return {mode: (mode * real, mode * imag) for mode, (real, imag) in series.items() if mode}


def center(coframe, series):
    average = product(coframe, series).get(0, ZERO)
    return combine(series, {0: average}, -1)


def frozen_bracket(coframe, first, second, derivative_at_mode):
    first = center(coframe, first)
    second = center(coframe, second)
    return combine(
        product(first, derivative_at_mode(second)),
        product(second, derivative_at_mode(first)),
        -1,
    )


def cyclic_sum(coframe, first, second, third, derivative_at_mode):
    result = {}
    for f, g, h in ((first, second, third), (second, third, first), (third, first, second)):
        inner = frozen_bracket(coframe, f, g, derivative_at_mode)
        result = combine(result, frozen_bracket(coframe, inner, h, derivative_at_mode))
    return result


def check_fixture(n, terms):
    coframe = ONE
    # Every supplied sine or cosine has supremum norm one.
    lower_bound = 1 - sum(abs(amplitude) for amplitude, _ in terms)
    assert lower_bound > 0
    for amplitude, wave in terms:
        coframe = combine(coframe, wave, amplitude)
    assert coframe[0] == (1, 0)

    f, g, h = ({mode: (1, 0)} for mode in (n, -n, 2*n))
    a, b = product(coframe, f).get(0, ZERO)
    assert product(coframe, g).get(0, ZERO) == (a, -b)
    moment_norm_squared = a*a + b*b
    assert moment_norm_squared <= (1 - lower_bound)**2 < 1

    complex_jacobiator = cyclic_sum(coframe, f, g, h, euler)
    doubled = 4 * n*n * (1 - moment_norm_squared)
    assert complex_jacobiator[2*n] == (doubled, 0)
    assert set(complex_jacobiator) <= {-n, n, 2*n}
    spatial_jacobiator = cyclic_sum(coframe, f, g, h, derivative)
    assert spatial_jacobiator == combine({}, complex_jacobiator, -1)

    real_jacobiator = cyclic_sum(coframe, cosine(n), sine(n), cosine(2*n), derivative)
    sine_coefficient = 2 * n*n * (1 - moment_norm_squared)
    assert real_jacobiator[2*n] == (0, -sine_coefficient / 2)
    assert real_jacobiator[-2*n] == (0, sine_coefficient / 2)
    assert set(real_jacobiator) <= {-2*n, -n, n, 2*n}
    assert sine_coefficient > 0


if __name__ == '__main__':
    for n in (-5, -2, -1, 1, 2, 5):
        check_fixture(n, ())
        check_fixture(n, ((Fraction(2, 3), cosine(n)), (Fraction(1, 9), cosine(2*n))))
        check_fixture(n, (
            (Fraction(-1, 5), cosine(n)),
            (Fraction(2, 7), sine(n)),
            (Fraction(1, 11), cosine(2*n)),
            (Fraction(-1, 13), sine(3*n)),
        ))
    print('18 positive coframes: complex doubled coefficient and real witness verified exactly')
