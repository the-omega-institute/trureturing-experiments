#!/usr/bin/env python3
"""Replay the sixth-order radiation out-vacuum coefficient with rational arithmetic."""

from fractions import Fraction
from math import prod


class Polynomial:
    """A polynomial in r = (ma / omega)^2 with exact rational coefficients."""

    def __init__(self, *coefficients):
        self.coefficients = tuple(map(Fraction, coefficients))

    def __add__(self, other):
        if not isinstance(other, Polynomial):
            other = Polynomial(other)
        left, right = self.coefficients, other.coefficients
        length = max(len(left), len(right))
        left += (0,) * (length - len(left))
        right += (0,) * (length - len(right))
        return Polynomial(*(a + b for a, b in zip(left, right)))

    __radd__ = __add__

    def __neg__(self):
        return Polynomial(*(-value for value in self.coefficients))

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Polynomial):
            other = Polynomial(other)
        left, right = self.coefficients, other.coefficients
        result = [Fraction(0)] * (len(left) + len(right) - 1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                result[i + j] += a * b
        return Polynomial(*result)

    __rmul__ = __mul__

    def derivative(self):
        return Polynomial(*(j * value for j, value in enumerate(self.coefficients) if j), 0)


R = Polynomial(0, 1)


def derivative_at_order(order, polynomial):
    """Apply eta d/d eta to d^order times a polynomial, with d = 1/(eta omega)."""
    return 2 * R * (1 - R) * polynomial.derivative() - order * (1 + R) * polynomial


def frequency_coefficients():
    """Return W/omega coefficients at orders two and four, and log-W slope terms."""
    half = Fraction(1, 2)
    quarter = Fraction(1, 4)
    # E(W)/omega^2 = (W/omega)^2 - 1 + d^2 * (eta B' / 2 - B / 2 - B^2 / 4).
    # Here B = eta W'/W, and eta omega'/omega = R.
    q2 = -half * (half * derivative_at_order(0, R) - half * R - quarter * R * R)
    b2 = derivative_at_order(2, q2)
    q4 = -half * (q2 * q2 + half * (derivative_at_order(2, b2) - (1 + R) * b2))
    b4 = derivative_at_order(4, q4 - half * q2 * q2)
    return q2, q4, b2, b4


def energy_sixth_order(xi):
    """Return the d^6 coefficient of the mode energy bracket divided by omega."""
    q2, q4, b2, b4 = frequency_coefficients()
    half = Fraction(1, 2)
    alpha = 6 * xi - 1
    # The bracket is (W + omega^2 / W)/2
    # plus (B^2 / 8 - alpha * (B + 1) / 2) / (eta^2 W).
    polynomial_zero = Fraction(1, 8) * R * R - half * alpha * (1 + R)
    slope = Fraction(1, 4) * R - half * alpha
    polynomial_two = slope * b2
    polynomial_four = slope * b4 + Fraction(1, 8) * b2 * b2
    return (q2 * q4 - half * q2 * q2 * q2 + polynomial_four
            - q2 * polynomial_two + (q2 * q2 - q4) * polynomial_zero)


def radial_moment(n):
    """Integrate X^2 (1 + X^2)^(-5/2-n) on X >= 0."""
    return Fraction(1, 3) * prod(Fraction(2 * j, 2 * j + 3) for j in range(1, n + 1))


def integrated_coefficient(xi):
    """Coefficient of hbar H^6 / (pi^2 m^2) in the proper energy density."""
    coefficients = energy_sixth_order(xi).coefficients
    # Spherical integration and the half-energy convention contribute 1/4.
    return sum(value * radial_moment(j) for j, value in enumerate(coefficients)) / 4


def main():
    fixtures = (
        (Fraction(0), Fraction(211, 10080)),
        (Fraction(1, 6), Fraction(2, 315)),
        (Fraction(211, 882), Fraction(0)),
        (Fraction(1), Fraction(-671, 10080)),
    )
    for xi, expected in fixtures:
        result = integrated_coefficient(xi)
        assert result == expected, (xi, result, expected)
        print(f"xi={xi}: proper energy coefficient {result}, pressure coefficient {3 * result}")


if __name__ == "__main__":
    main()
