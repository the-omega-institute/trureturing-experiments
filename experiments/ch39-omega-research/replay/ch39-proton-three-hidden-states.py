"""Exact low-site Fourier tests using real pairs for Gaussian rationals."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def multiply(x, y):
    return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])


def moment(charges):
    total = [F(0), F(0)]
    for weight, x, y in ((F(1, 4), F(1), F(0)),
                         (F(3, 8), F(-1, 3), F(2, 3)),
                         (F(3, 8), F(-1, 3), F(-2, 3))):
        assert x*x + y*y <= 1
        value = (weight, F(0))
        for k in charges:
            if k:
                value = multiply(value, (x/4, k*y/4))
        total[0] += value[0]
        total[1] += value[1]
    return tuple(total)


if __name__ == "__main__":
    # Alternating binomial moments are the top finite difference.
    for m in range(1, 20):
        for k in range(m + 1):
            coefficient = sum((-1)**h * comb(m, h) * h**k for h in range(m + 1))
            assert coefficient == ((-1)**m * factorial(m) if k == m else 0)
    for order in (1, 2):
        for charges in product((-1, 0, 1), repeat=order):
            if sum(charges) % 3:
                assert moment(charges) == (0, 0)
    assert moment((1, -1)) == (F(1, 24), 0)
    triple = moment((1, 1, -1))
    assert triple == (F(1, 576), 0)
    print("Neutral pair harmonic:", moment((1, -1))[0])
    print("First charged three-site harmonic:", triple[0])
