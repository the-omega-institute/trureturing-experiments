#!/usr/bin/env python3
"""Exact fixed-harmonic and directional Wronskian controls."""

from fractions import Fraction
from itertools import product
from math import comb, factorial, isqrt


ROOTS = tuple(Fraction(1) + Fraction(j, 8) for j in range(6))
DIFFERENCE = tuple((-1)**j * comb(5, j) for j in range(6))


def material_gram(weights, epsilon, other_epsilon):
    values = tuple((root - epsilon / root, root - other_epsilon / root) for root in ROOTS)
    total = sum(weights)
    return (1, sum(w * q for w, (_, q) in zip(weights, values)) / total,
            sum(w * p for w, (p, _) in zip(weights, values)) / total,
            sum(w * p * q for w, (p, q) in zip(weights, values)) / total)


def check_matching():
    first, second = tuple(
        tuple(root**2 * (1 + sign * Fraction(value, 20)) for root, value in zip(ROOTS, DIFFERENCE))
        for sign in (1, -1)
    )
    assert all(weight > 0 for weight in first + second)
    assert sum(first) == sum(second)
    inverse_squares = (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(1))
    for epsilon, other_epsilon in product(inverse_squares, repeat=2):
        assert material_gram(first, epsilon, other_epsilon) == material_gram(second, epsilon, other_epsilon)
    radiation = tuple(tuple(weight * root**2 for weight, root in zip(weights, ROOTS))
                      for weights in (first, second))
    assert sum(radiation[0]) == sum(radiation[1])
    return radiation


def check_exposed_harmonic():
    support = ((0, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 2), (0, 0, -2))
    exposed = (0, 1, 0)
    assert all(p[1] < exposed[1] for p in support if p != exposed)
    doubled = tuple(2 * value for value in exposed)
    paths = [(p, q) for p, q in product(support, repeat=2)
             if tuple(a + b for a, b in zip(p, q)) == doubled]
    assert paths == [(exposed, exposed)]


def square_root_midpoint(square):
    scale = 10**24
    floor = isqrt(square * scale**2)
    assert floor**2 <= square * scale**2 < (floor + 1)**2
    return Fraction(2 * floor + 1, 2 * scale), Fraction(1, 2 * scale)


def sine_polynomial(value):
    return sum((-1)**degree * value**(2 * degree + 1) / factorial(2 * degree + 1)
               for degree in range(8))


def check_directional_wronskian(radiation):
    times = tuple(2 * root for root in ROOTS)
    first, second = radiation
    combined = tuple((a * b, t, u) for a, t in zip(first, times) for b, u in zip(second, times))
    expected_imaginary = sum(weight * (t - u) for weight, t, u in combined)
    assert expected_imaginary < 0
    for n in (32, 64, 128, 256, 512):
        middle, first_error = square_root_midpoint(n**2 + 1)
        last, last_error = square_root_midpoint(n**2 + 4)
        first_frequency, second_frequency = n - middle, middle - last
        assert abs(n * (first_frequency - second_frequency) - 1) < Fraction(10, n**2)
        estimate, error = Fraction(0), Fraction(0)
        for weight, t, u in combined:
            forward = t * first_frequency + u * second_frequency
            reverse = u * first_frequency + t * second_frequency
            estimate += weight * (sine_polynomial(forward) - sine_polynomial(reverse))
            remainder = (abs(forward)**17 + abs(reverse)**17) / factorial(17)
            propagation = (t + u) * (2 * first_error + last_error)
            error += weight * (remainder + propagation)
        assert n * (estimate + error) < 0
        assert abs(n * estimate - expected_imaginary) + n * error < 100 * abs(expected_imaginary) / n**2


if __name__ == '__main__':
    radiation_weights = check_matching()
    check_exposed_harmonic()
    check_directional_wronskian(radiation_weights)
    print('matched material moments, exposed harmonic, and signed radiation Wronskian verified')
