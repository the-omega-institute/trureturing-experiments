"""Exact moments and CPTP controls for fixed rational midpoint labels."""
from fractions import Fraction as Q
from itertools import product
from math import floor, isqrt

if not __debug__:
    raise RuntimeError("Replay requires assertions.")


def check_moments(probabilities, axes, prepared, eta):
    assert all(p > 0 for p in probabilities) and sum(probabilities) == 1
    for components in zip(*axes):
        assert sum(p * entry for p, entry in zip(probabilities, components)) == 0
    for components in zip(*prepared):
        assert sum(p * entry for p, entry in zip(probabilities, components)) == 0
    for (x, y), (u, v) in zip(axes, prepared):
        assert x*x + y*y == 1
        assert u*u + v*v <= 1
    for i, j in product(range(2), repeat=2):
        actual = sum(p * output[i] * source[j]
                     for p, output, source in zip(probabilities, prepared, axes))
        assert actual == (eta if i == j else 0)


def interior(eta):
    n = floor(Q(4) / (Q(1, 2) - eta)) + 1
    q = Q(isqrt(n*n // 3), n)
    h, s = (1-q*q)/(1+q*q), 2*q/(1+q*q)
    assert Q(1, 2) < h < 1-eta
    axes = ((1, 0), (-h, s), (-h, -s))
    probabilities = (h/(1+h), Q(1, 2)/(1+h), Q(1, 2)/(1+h))
    prepared = tuple((eta*x/h, eta*y/(1-h)) for x, y in axes)
    check_moments(probabilities, axes, prepared, eta)


def main():
    eta = Q(1, 4)
    for coefficient in (Q(1, 2), 2*eta):
        assert min((1+2*coefficient)/4, (1-2*coefficient)/4, Q(1, 4)) >= 0
    assert Q(1, 2) * (2*eta) == eta
    for eta in (Q(17, 64), Q(1, 3), Q(3, 8), Q(499, 1000), Q(499999, 1000000)):
        interior(eta)
    axes = ((1, 0), (-1, 0), (0, 1), (0, -1))
    check_moments((Q(1, 4),) * 4, axes, axes, Q(1, 2))

    # For any rational first-stage rows with common squared length d>0
    # and mutual dot product -d/2, the squared minor is 3*d*d/4.
    # Its 3-adic valuation is odd, which rules out a rational determinant.
    assert Q(1) - Q(1, 2)**2 == Q(3, 4)
    print("five three-label rational interiors, rational two-label threshold, rational four-label boundary")
    print("squared unit trine minor:", Q(3, 4))


if __name__ == "__main__":
    main()
