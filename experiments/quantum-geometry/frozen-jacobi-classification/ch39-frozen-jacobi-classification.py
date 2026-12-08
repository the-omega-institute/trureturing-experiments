#!/usr/bin/env python3
"""Exact real-rational Laurent controls for the frozen Jacobi classification."""

from fractions import Fraction


def add(first, second, scale=1):
    result = dict(first)
    for frequency, coefficient in second.items():
        result[frequency] = result.get(frequency, 0) + scale * coefficient
    return {frequency: coefficient for frequency, coefficient in result.items() if coefficient}


def multiply(first, second):
    result = {}
    for i, x in first.items():
        for j, y in second.items():
            result[i + j] = result.get(i + j, 0) + x * y
    return result


def euler(series):
    return {frequency: frequency * coefficient for frequency, coefficient in series.items()}


def jacobiator(first, second, third, moment):
    def bracket(f, g):
        f_centered = add(f, {0: sum(c * moment(i) for i, c in f.items())}, -1)
        g_centered = add(g, {0: sum(c * moment(i) for i, c in g.items())}, -1)
        return add(multiply(f_centered, euler(g_centered)), multiply(g_centered, euler(f_centered)), -1)

    result = {}
    for f, g, h in ((first, second, third), (second, third, first), (third, first, second)):
        result = add(result, bracket(bracket(f, g), h))
    return result


def check_evaluation(value):
    first = {-3: Fraction(2, 7), 1: Fraction(4, 5), 4: Fraction(-3, 11)}
    second = {-5: Fraction(2, 9), 2: Fraction(5, 4)}
    third = {-1: Fraction(-5, 12), 0: Fraction(5, 6), 3: Fraction(7, 5)}
    assert not jacobiator(first, second, third, lambda j: value ** j)


def check_probability(weight):
    def moment(j):
        return weight + (1 - weight) * Fraction(-1) ** j

    for i, j in ((1, -1), (-3, 1), (1, 3), (2, 2), (0, -3)):
        for k in (-5, -2, 0, 2, 5):
            if k in (i, j):
                continue
            cyclic = jacobiator({i: 1}, {j: 1}, {k: 1}, moment)
            expected = -k * (j - i) * (moment(i + j) - moment(i) * moment(j))
            assert cyclic.get(k, 0) == expected
    doubled = jacobiator({1: 1}, {-1: 1}, {2: 1}, moment).get(2, 0)
    assert doubled == 16 * weight * (1 - weight)
    assert (doubled == 0) == (weight in (0, 1))


if __name__ == '__main__':
    for point in (Fraction(-2), Fraction(1), Fraction(3, 2)):
        check_evaluation(point)
    for mass in (Fraction(0), Fraction(1, 10), Fraction(1, 3), Fraction(3, 4), Fraction(1)):
        check_probability(mass)
    print('isolated Laurent coefficients and point-mass boundary verified exactly')
