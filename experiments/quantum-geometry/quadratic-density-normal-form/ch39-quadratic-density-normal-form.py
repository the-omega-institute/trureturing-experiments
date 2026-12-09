#!/usr/bin/env python3
"""Exact polynomial homotopy and dropped-pair control."""

from fractions import Fraction as F


def add(first, second):
    result = dict(first)
    for monomial, coefficient in second.items():
        result[monomial] = result.get(monomial, F(0)) + coefficient
    return {monomial: coefficient for monomial, coefficient in result.items() if coefficient}


def scale(poly, factor):
    return {monomial: coefficient * factor for monomial, coefficient in poly.items() if factor}


def multiply(first, second):
    result = {}
    for left, a in first.items():
        for right, b in second.items():
            powers = tuple(i + j for i, j in zip(left, right))
            result[powers] = result.get(powers, F(0)) + a * b
    return {monomial: coefficient for monomial, coefficient in result.items() if coefficient}


def derivative(poly, variable):
    result = {}
    for exponents, coefficient in poly.items():
        if exponents[variable]:
            powers = list(exponents)
            powers[variable] -= 1
            result[tuple(powers)] = coefficient * exponents[variable]
    return result


def bracket(first, second, pairs):
    result = {}
    for q, p in pairs:
        direct = multiply(derivative(first, q), derivative(second, p))
        reverse = multiply(derivative(first, p), derivative(second, q))
        result = add(result, add(direct, scale(reverse, -1)))
    return result


def restrict(poly):
    return {powers: coefficient for powers, coefficient in poly.items() if powers[2] == powers[5] == 0}


def check_fixture():
    variables = tuple({tuple(int(i == j) for i in range(6)): F(1)} for j in range(6))
    q1, q2, x, p1, p2, y = variables
    pairs = ((0, 3), (1, 4), (2, 5))
    generator = add(multiply(multiply(q1, q2), x), scale(multiply(multiply(q2, q2), y), F(1, 2)))
    rows = tuple(bracket(generator, p, pairs) for p in (p1, p2))
    assert derivative(rows[0], 1) == derivative(rows[1], 0)

    rebuilt = {}
    for q, row in zip((q1, q2), rows):
        integrated = {term: coefficient / (term[0] + term[1] + 1) for term, coefficient in row.items()}
        rebuilt = add(rebuilt, multiply(q, integrated))
    assert rebuilt == generator

    cubic = tuple(scale(bracket(generator, row, pairs), F(1, 2)) for row in rows)
    cross = add(bracket(p1, cubic[1], pairs), bracket(cubic[0], p2, pairs))
    assert not add(cross, bracket(*rows, pairs))
    assert all(not bracket(generator, term, pairs) for term in cubic)

    dropped = restrict(bracket(*rows, pairs[-1:]))
    assert dropped == multiply(q2, q2)
    retained_cross = add(
        bracket(p1, restrict(cubic[1]), pairs[:2]),
        bracket(restrict(cubic[0]), p2, pairs[:2]),
    )
    assert all(not restrict(row) for row in rows)
    assert retained_cross == scale(dropped, -1)


if __name__ == '__main__':
    check_fixture()
    print('cubic generator, full cancellation and dropped-pair residual verified exactly')
