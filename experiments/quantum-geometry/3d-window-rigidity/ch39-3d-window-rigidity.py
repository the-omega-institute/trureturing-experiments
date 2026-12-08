#!/usr/bin/env python3
"""Exact polynomial controls for the directional Stieltjes and Volterra reduction."""

from fractions import Fraction as F


def add(left, right):
    degree = max(len(left), len(right))
    return tuple((left[i] if i < len(left) else 0) + (right[i] if i < len(right) else 0)
                 for i in range(degree))


def multiply(left, right):
    terms = [F(0)] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            terms[i + j] += x * y
    return tuple(terms)


def scale(polynomial, factor):
    return tuple(factor * item for item in polynomial)


def derivative(polynomial):
    return tuple(i * polynomial[i] for i in range(1, len(polynomial)))


def integral(polynomial):
    return sum(F(coefficient, j + 1) for j, coefficient in enumerate(polynomial))


def tail_integral(polynomial):
    return (integral(polynomial),) + tuple(-F(coefficient, j + 1)
                                            for j, coefficient in enumerate(polynomial))


def exact_equal(left, right):
    return all(entry == 0 for entry in add(left, scale(right, -1)))


def check_direction(q):
    # Affine monotone q and shifted Legendre degree five give exact leading
    # moments for θ=t and I_h=1. Set W=q² to test the residual moments of D.
    g = (-1, 30, -210, 560, -630, 252)
    powers = ((F(1),), q, multiply(q, q))
    for qr in powers:
        for degree in range(3):
            polynomial = multiply(qr, (0,) * degree + (F(1),))
            assert integral(multiply(g, polynomial)) == 0
    tail = tuple(tail_integral(multiply(g, qr)) for qr in powers)
    d = add(add(multiply(powers[2], tail[0]), scale(multiply(q, tail[1]), -2)), tail[2])
    bound = add(multiply(q, tail[0]), scale(tail[1], -1))
    assert exact_equal(derivative(d), scale(bound, 2 * q[1]))
    assert exact_equal(derivative(bound), scale(tail[0], q[1]))
    assert exact_equal(derivative(derivative(derivative(d))), scale(g, -2 * q[1]**2))
    moments = []
    polynomial = (F(1),)
    for _ in range(len(d)):
        moments.append(integral(multiply(polynomial, d)))
        polynomial = multiply(polynomial, q)
    assert any(moments)
    # For leading test h0=1, θ=t both signs have strict q covariance
    # and the quadratic P(x) has a negative discriminant.
    etheta = F(1, 2)
    mean_q = integral(q)
    discriminant = 4 * (mean_q**2 - integral(powers[2]))
    cross_covariance = integral(multiply(q, (0, 1))) - etheta * mean_q
    assert discriminant < 0
    assert cross_covariance * q[1] > 0
    return next(index for index, moment in enumerate(moments) if moment)


def main():
    increasing = check_direction((F(1), F(1)))
    decreasing = check_direction((F(2), F(-1)))
    print(f"Verified increasing and decreasing ratios, with first nonzero Stieltjes moments {increasing}, {decreasing}.")


if __name__ == "__main__":
    main()
