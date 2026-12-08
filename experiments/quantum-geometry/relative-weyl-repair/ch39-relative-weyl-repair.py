#!/usr/bin/env python3
"""Exact polynomial checks for the relative Weyl correction."""

from fractions import Fraction as F
from math import factorial


def add(first, second, factor=1):
    result = dict(first)
    for exponents, value in second.items():
        result[exponents] = result.get(exponents, 0) + factor * value
    return {exponents: value for exponents, value in result.items() if value}


def multiply(first, second):
    result = {}
    for left, a in first.items():
        for right, b in second.items():
            powers = tuple(i + j for i, j in zip(left, right))
            result[powers] = result.get(powers, 0) + a * b
    return {powers: value for powers, value in result.items() if value}


def derivative(poly, variable):
    result = {}
    for exponents, value in poly.items():
        power = exponents[variable]
        if power:
            powers = list(exponents)
            powers[variable] -= 1
            result[tuple(powers)] = power * value
    return result


def coordinate(count, index):
    return {tuple(int(i == index) for i in range(count)): F(1)}


def powers(variable, exponent):
    count = len(next(iter(variable)))
    result = {(0,) * count: F(1)}
    for _ in range(exponent):
        result = multiply(result, variable)
    return result


def relative_correction(residual):
    size = len(residual)
    # A nonzero residual supplies the ambient polynomial coordinate count.
    count = next(len(term) for row in residual for poly in row for term in poly)
    result = []
    for j in range(size):
        correction = {}
        for i in range(size):
            integrated = {
                term: coefficient / (sum(term[:size]) + 2)
                for term, coefficient in residual[i][j].items()
            }
            correction = add(correction, multiply(coordinate(count, i), integrated))
        result.append(correction)
    return result


def check_relative_identity(residual):
    corrected = relative_correction(residual)
    for i, row in enumerate(residual):
        assert not any(not sum(term[:len(residual)]) for term in corrected[i])
        for j, entry in enumerate(row):
            assert add(derivative(corrected[j], i), derivative(corrected[i], j), -1) == entry
    return corrected


def test_discarded_pair():
    q2 = coordinate(2, 1)
    residual = (({}, add({}, powers(q2, 2), -1)), (powers(q2, 2), {}))
    first, second = check_relative_identity(residual)
    assert first == add({}, powers(q2, 3), F(1, 4))
    assert second == add({}, multiply(coordinate(2, 0), powers(q2, 2)), F(-1, 4))


def test_cubic_weyl():
    x, y = coordinate(4, 2), coordinate(4, 3)
    left, right = powers(x, 3), powers(y, 3)
    residual = {}
    hbar = F(5, 4)
    for order in range(1, 4):
        left, right = derivative(left, 2), derivative(right, 3)
        if order % 2:
            factor = (-1) ** (order // 2) * (hbar / 2) ** (order - 1) / factorial(order)
            residual = add(residual, multiply(left, right), factor)
    expected = add({}, multiply(powers(x, 2), powers(y, 2)), 9)
    expected = add(expected, {(0,) * 4: F(-3, 2) * hbar ** 2})
    assert residual == expected
    check_relative_identity((({}, residual), (add({}, residual, -1), {})))


def test_three_trace_rows():
    q0, q1, q2 = (coordinate(3, index) for index in range(3))
    potential = (
        multiply(q1, powers(q2, 2)),
        add(multiply(q0, q2), powers(q0, 3)),
        multiply(powers(q1, 2), q0),
    )
    residual = tuple(tuple(
        add(derivative(potential[j], i), derivative(potential[i], j), -1)
        for j in range(3)
    ) for i in range(3))
    check_relative_identity(residual)
    cyclic = add(add(derivative(residual[1][2], 0), derivative(residual[2][0], 1)),
                 derivative(residual[0][1], 2))
    assert not cyclic


if __name__ == '__main__':
    test_discarded_pair()
    test_cubic_weyl()
    test_three_trace_rows()
    print('relative repair, third-derivative Weyl term, and three-row closure verified exactly')
