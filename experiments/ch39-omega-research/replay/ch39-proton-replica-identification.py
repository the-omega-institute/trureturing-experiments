"""Exact finite-copy contact readings for exchangeable orientation magnitudes."""

from fractions import Fraction
from math import comb, factorial

P = (1, 24, 90, 80, 15)


def multiply(left, right):
    result = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            result[i + j] += x * y
    return result


def legendre_coefficients(k):
    # Expand (1/k!) (d/dx)^k [x^k (x-1)^k] in the monomial basis.
    return [(-1)**(k-j) * comb(k, j) * comb(k+j, j) for j in range(k+1)]


def integral(polynomial):
    return sum(Fraction(a, i+1) for i, a in enumerate(polynomial))


def projected_moment(j, k):
    if j < k:
        return Fraction(0)
    return Fraction(factorial(j)**2, factorial(j-k)*factorial(j+k+1))


def main():
    for copies in range(1, 7):
        k = 4 * copies + 1
        h = legendre_coefficients(k)
        weight = [1]
        for r in range(copies + 2):
            direct = integral(multiply(weight, h))
            by_parts = sum(a * projected_moment(j, k) for j, a in enumerate(weight))
            assert direct == by_parts
            if r <= copies:
                assert direct == 0
            else:
                assert direct > 0
                if copies == 1:
                    assert direct == Fraction(815, 39)
                    assert (direct/10)**2 == Fraction(26569, 6084)
                print(f"copies={copies}, first visible at {r}, positive projection={direct}")
            weight = multiply(weight, P)


if __name__ == "__main__":
    main()
