"""Bound the Fourier L1 norm of a parabolic window by rational arithmetic."""

from fractions import Fraction
from math import factorial


def main():
    subdivisions = 512
    degree = 20
    width = Fraction(10, subdivisions)
    coefficients = [Fraction((-1)**k * 3, factorial(2*k) * (2*k+1) * (2*k+3))
                    for k in range(degree + 1)]
    order = 2*degree + 2
    point_error = Fraction(3 * 10**order, factorial(order) * (order+1) * (order+3))
    midpoint_sum = Fraction(0)
    for j in range(subdivisions):
        squared = (width * (j + Fraction(1, 2)))**2
        value = Fraction(0)
        for coefficient in reversed(coefficients):
            value = value * squared + coefficient
        midpoint_sum += abs(value) + point_error

    # The Fourier transform and its absolute value are 3/8-Lipschitz.
    quadrature_error = Fraction(3, 8) * 10 * width / 4
    tail_bound = Fraction(3, 10) + Fraction(3, 200)
    bound = width * midpoint_sum + quadrature_error + tail_bound
    integral_ceiling = Fraction(611, 200)
    assert bound < integral_ceiling
    assert integral_ceiling / Fraction(99, 100) < Fraction(123, 125) * Fraction(314, 100)
    print("The parabolic positive-frequency Fourier integral is less than 611/200.")
    print("After shrinking by 99/100 and smoothing, the leading norm constant is below 123/125.")


if __name__ == "__main__":
    main()
