#!/usr/bin/env python3
"""Arb replay of finite heat-trace comparisons on two disjoint roots of A4."""

from fractions import Fraction
from functools import cache
from itertools import product
from math import lcm

from flint import arb, ctx

ctx.prec = 192
CUTOFF = 10


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def gaussian_bounds(z):
    # For |x| <= 1/2, the terms with n = ±j are at most exp(-z(j-1/2)^2).
    total = 1 + 2 * (-z / 4).exp() / (1 - (-2 * z).exp())
    start = arb(CUTOFF) + arb(1) / 2
    ratio = (-2 * z * (CUTOFF + 1)).exp()
    tail = 2 * (-z * start**2).exp() / (1 - ratio)
    # Drop the sum-zero constraint and sum over the five possible omitted coordinates.
    return 5 * tail * total**4


def direct_lattice(z, shifts):
    """Sum Q on the box in four free coordinates, with n5 fixed by sum zero."""
    denominator = lcm(*(shift.denominator for shift in shifts))
    numerators = [int(denominator * shift) for shift in shifts]
    indices = range(-CUTOFF, CUTOFF + 1)
    squares = [
        [(denominator * n + numerator)**2 for n in indices]
        for numerator in numerators[:4]
    ]

    @cache
    def weight(energy_numerator):
        return (-z * energy_numerator / denominator**2).exp()

    trace = arb(0)
    for i, j, k, ell in product(indices, repeat=4):
        fifth = numerators[4] - denominator * (i + j + k + ell)
        energy = (
            squares[0][i + CUTOFF]
            + squares[1][j + CUTOFF]
            + squares[2][k + CUTOFF]
            + squares[3][ell + CUTOFF]
            + fifth**2
        )
        trace += weight(energy)
    return trace


def constant_term(z, shifts):
    """Multiply five truncated Laurent polynomials and extract the constant."""
    coefficients = {0: arb(1)}
    for shift in shifts:
        x = arb(shift.numerator) / shift.denominator
        factor = {
            n: (-z * (n + x)**2).exp()
            for n in range(-CUTOFF, CUTOFF + 1)
        }
        next_coefficients = {}
        for exponent, coefficient in coefficients.items():
            for n, term in factor.items():
                power = exponent + n
                if power not in next_coefficients:
                    next_coefficients[power] = arb(0)
                next_coefficients[power] += coefficient * term
        coefficients = next_coefficients
    return coefficients[0]


@cache
def heat_trace(z, x, y):
    require(z > 0 and max(abs(x), abs(y)) <= Fraction(1, 2), "outside tail bound")
    shifts = (x, y, -y, Fraction(0), -x)
    z = arb(z)
    error = arb(0, gaussian_bounds(z).upper())
    direct = direct_lattice(z, shifts) + error
    constant = constant_term(z, shifts) + error
    require(direct.overlaps(constant), f"heat-trace enclosures disagree at {z}, {x}, {y}")
    return direct, constant


def check_positive(z, terms, label):
    margins = [arb(0), arb(0)]
    for sign, x, y in terms:
        for index, trace in enumerate(heat_trace(z, x, y)):
            margins[index] += sign * trace
    require(all(margin > 0 for margin in margins), f"{label} at z={z}: {margins}")
    direct, constant = margins
    print(f"z={z:2d} {label:<29} {direct.str(16)} | {constant.str(16)}")


def main():
    zero = Fraction(0)
    half = Fraction(1, 2)
    one_third = Fraction(1, 3)
    single_angles = (Fraction(1, 4), one_third, Fraction(5, 12), half)
    x0, x1 = Fraction(5, 16), half
    y0, y1 = Fraction(3, 8), Fraction(7, 16)

    print("Strict positive margins in the direct lattice | Laurent constant term")
    for z in (1, 3):
        for low, high in zip(single_angles, single_angles[1:]):
            check_positive(z, ((1, low, zero), (-1, high, zero)), f"{low} to {high}")
        check_positive(z, ((1, x0, y0), (-1, x1, y1)), "both roots")
        check_positive(
            z,
            ((1, x0, y0), (-1, x1, y0), (-1, x0, y1), (1, x1, y1)),
            "mixed finite difference",
        )

    check_positive(1, ((1, zero, half), (-1, one_third, one_third)), "crossed A minus B")
    check_positive(20, ((1, one_third, one_third), (-1, zero, half)), "crossed B minus A")
    print(f"Validated 12 strict margins by both sums at {ctx.prec}-bit precision")


if __name__ == "__main__":
    main()
