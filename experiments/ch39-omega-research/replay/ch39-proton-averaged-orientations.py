"""Exact orientation averages of replicated static contact probes."""

from fractions import Fraction as Q
from math import comb, factorial

# Normalized single-site Berezin polynomial from ch39-proton-current-overlap-static.py.
P = (1, 24, 90, 80, 15)


def multiply(p, q):
    result = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            result[i+j] += x*y
    return result


def average(polynomial, dimension):
    return sum(Q(value, comb(dimension+j-1, j)) for j, value in enumerate(polynomial))


def main():
    assert sum(P) == 210 and Q(sum(i*c for i, c in enumerate(P)), sum(P)) == Q(12, 5)
    square = multiply(P, P)
    for dimension in range(1, 9):
        one = average(P, dimension)
        two = average(square, dimension)
        assert (two == one**2) == (dimension == 1)
        if dimension > 1:
            assert two > one**2
        if dimension <= 4:
            print("dimension, one site, shared two sites, normalized ratio:",
                  dimension, one, two, two/one**2)
    # Independent integration of the beta density against the coefficients.
    for dimension in range(2, 9):
        for j in range(17):
            moment = sum(Q((dimension-1)*(-1)**k*comb(dimension-2, k), j+k+1)
                         for k in range(dimension-1))
            assert moment == Q(factorial(j)*factorial(dimension-1), factorial(j+dimension-1))
    assert average(P, 2) == 66
    assert average(square, 2) == 7936
    assert average(square, 2)/average(P, 2)**2 == Q(1984, 1089)
    assert average(square, 1) == 210**2


if __name__ == "__main__":
    main()
