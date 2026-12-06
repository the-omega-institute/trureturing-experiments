"""Replay the finite phase-probe variance certificate."""

from fractions import Fraction
from math import comb, factorial

from flint import arb, ctx


def arcsin_squared_coefficient(n):
    return Fraction(2 ** (2 * n - 1), n * n * comb(2 * n, n))


def cosine_coefficient(n, j):
    if j == 0:
        return Fraction(comb(2 * n, n), 4 ** n)
    return Fraction(2 * (-1) ** j * comb(2 * n, n - j), 4 ** n)


def polynomial_coefficients(order):
    coefficients = []
    for j in range(order + 1):
        coefficient = sum(
            (arcsin_squared_coefficient(n) * cosine_coefficient(n, j)
             for n in range(max(1, j), order + 1)),
            Fraction(0),
        )
        coefficients.append(coefficient)
    return coefficients


ctx.prec = 160
pi = arb.pi()
for order in (1, 4, 12, 24, 48):
    for n in range(1, order + 1):
        values = [cosine_coefficient(n, j) for j in range(n + 1)]
        assert sum(abs(value) for value in values) == 1
        assert sum(values) == 0
    coefficients = polynomial_coefficients(order)
    assert all((-1) ** j * coefficient > 0
               for j, coefficient in enumerate(coefficients))
    absolute_cosine_sum = sum(abs(c) for c in coefficients[1:])
    bound = arb(absolute_cosine_sum.numerator) / absolute_cosine_sum.denominator
    assert bound < pi ** 2 / 6

    # At a=pi/4 the analytic nonnegative truncation error is largest at x=1.
    value = sum((arcsin_squared_coefficient(n) / 2 ** n
                 for n in range(1, order + 1)), Fraction(0))
    endpoint = (16 / pi ** 2) * arb(value.numerator) / value.denominator
    tail_bound = arb(4) / 2 ** (order + 1)
    assert 0 < 1 - endpoint < tail_bound
    print(f"N={order}; normalized nonconstant coefficient sum < 8/3; "
          f"endpoint error={1-endpoint}; bound={tail_bound}")

# Sharp continuum CDF-energy examples: half-endpoints vs midpoint, and
# uniform mass vs half-endpoints. The numbers below are rational.
assert 1 ** 2 == 2 * Fraction(1, 2)
assert Fraction(2, 3) ** 2 == Fraction(8, 3) * Fraction(1, 6)

# Positive sampling weights in the sharp variance interpolation identity.
for order in (8, 64, 256):
    weight_sum_rational = sum(
        (4 * Fraction(n * n, 1) / (Fraction(n * n, 1) - Fraction(1, 4)) ** 2
         for n in range(1, order + 1)),
        Fraction(0),
    )
    weight_sum = arb(weight_sum_rational.numerator) / weight_sum_rational.denominator / pi ** 2
    tail = 4 / (pi ** 2 * order * (1 - 1 / (arb(4) * (order + 1) ** 2)) ** 2)
    assert weight_sum < 1 < weight_sum + tail

# Alternating Bessel-density series verifies the extremizing law's mass
# and second moment. Each polynomial integral is an exact rational number.
a = pi / 2
for k, expected in ((0, arb(1)), (1, 1 - 2 / pi)):
    partial = arb(0)
    for m in range(15):
        moment = sum(
            (Fraction((-1) ** j * 2 * comb(m, j), 2 * (k + j) + 1)
             for j in range(m + 1)),
            Fraction(0),
        )
        term = ((a ** 2 / 4) ** (m + 1) *
                arb(moment.numerator) / moment.denominator /
                (factorial(m) * factorial(m + 1)))
        partial += term if m % 2 == 0 else -term
        if m == 13:
            lower = partial
    assert lower < expected < partial
    print(f"Bessel density moment {2*k}: {expected}")
print("Sharp full-phase variance constant:", 2 / pi)
