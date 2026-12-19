#!/usr/bin/env python3
"""Verify a single-mass correction and the constant trace coefficient."""

from decimal import Decimal, localcontext
from fractions import Fraction
import math


def moment(entries, mass_power, coupling_power):
    return sum(weight * mass_squared**mass_power * alpha**coupling_power
               for weight, mass_squared, alpha in entries)


def difference(mass_squared, center, step, weights):
    return [(weight, mass_squared, center + index * step)
            for index, weight in enumerate(weights)]


def density(entries, curvature, frequency):
    # Exact pair measure after the change to frequency=2*sqrt(k^2+U),
    # with the common factor 1/8 omitted. Set a=1 and H=0 in this fixture.
    with localcontext() as context:
        context.prec = 50
        omega_squared = Decimal(frequency)**2
        result = Decimal(0)
        for weight, mass_squared, alpha in entries:
            mass = Decimal(mass_squared)
            coupling = Decimal(alpha.numerator) / Decimal(alpha.denominator)
            potential = mass + coupling * curvature
            vertex = mass - coupling * omega_squared / 2
            result += weight * vertex**2 * (1 - 4 * potential / omega_squared).sqrt()
        return result


def main():
    cubic_weights = (-1, 3, -3, 1)
    base = [(1, 1, Fraction(1, 5)), (-2, 2, Fraction(1, 5)), (1, 3, Fraction(1, 5))]
    base += difference(2, Fraction(2, 3), Fraction(-1, 2), cubic_weights)
    correction = difference(3, Fraction(-2, 7), Fraction(1, 2), cubic_weights)
    for degree in range(3):
        assert moment(correction, 0, degree) == 0
    assert moment(correction, 0, 3) == Fraction(3, 4)
    assert moment(correction, 0, 4) == Fraction(39, 28)

    entries = base + correction
    for mass_degree, alpha_degree in ((0, 2), (1, 1), (1, 2), (0, 3)):
        assert moment(entries, mass_degree, alpha_degree) == 0

    flat = (moment(entries, 2, 0) + 2 * moment(entries, 2, 1) - moment(entries, 2, 2) / 2)
    mixed = moment(entries, 1, 3)
    fourth = moment(entries, 0, 4)
    curvature = Fraction(-1, 3)
    expected = flat - curvature * mixed - curvature**2 * fourth / 2

    estimates = [float(density(entries, Decimal(-1) / 3, frequency))
                 for frequency in (16, 32, 64)]
    errors = [abs(estimate - float(expected)) for estimate in estimates]
    assert float(expected) > 0
    assert errors[2] < errors[1] < errors[0]
    assert math.isclose(estimates[-1], float(expected), rel_tol=0.002)
    print(f"moments {flat}, {mixed}, {fourth}")
    print(f"constant expected {float(expected):.10f}, exact row {estimates[-1]:.10f}")


if __name__ == "__main__":
    main()
