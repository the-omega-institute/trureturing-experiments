"""Exact Legendre CDF energies and minimal-latitude analyzer replay."""

from fractions import Fraction
from math import gcd


def derivative(poly):
    return [i * poly[i] for i in range(1, len(poly))]


def evaluate(poly, x):
    value = Fraction(0)
    for coefficient in reversed(poly):
        value = value * x + coefficient
    return value


def legendre_polynomials(max_degree):
    polys = [[Fraction(1)], [Fraction(0), Fraction(1)]]
    for degree in range(1, max_degree):
        nxt = [Fraction(0)] * (degree + 2)
        for i, coefficient in enumerate(polys[degree]):
            nxt[i + 1] += (2 * degree + 1) * coefficient / (degree + 1)
        for i, coefficient in enumerate(polys[degree - 1]):
            nxt[i] -= degree * coefficient / (degree + 1)
        polys.append(nxt)
    return polys


def integrate_product(left, right):
    return sum(
        (a * b * Fraction(2, i + j + 1)
         for i, a in enumerate(left) for j, b in enumerate(right)
         if (i + j) % 2 == 0),
        Fraction(0),
    )


MAX_DEGREE = 16
polys = legendre_polynomials(MAX_DEGREE + 1)
for degree in range(1, MAX_DEGREE + 1):
    antiderivative = [Fraction(0)] * len(polys[degree + 1])
    for i, term in enumerate(polys[degree + 1]):
        antiderivative[i] += term / (2 * (2 * degree + 1))
    for i, term in enumerate(polys[degree - 1]):
        antiderivative[i] -= term / (2 * (2 * degree + 1))
    assert derivative(antiderivative) == [p / 2 for p in polys[degree]]
    assert evaluate(antiderivative, Fraction(-1)) == 0
    assert evaluate(antiderivative, Fraction(1)) == 0
    assert integrate_product(antiderivative, antiderivative) == Fraction(
        1, (2 * degree - 1) * (2 * degree + 1) * (2 * degree + 3)
    )

# A rational latitude avoiding every associated Legendre zero up to L
# gives one explicit minimal analyzer ring, with 2L+1 azimuths.
for band in (1, 2, 4, 8, 16):
    derivatives = []
    for degree in range(1, band + 1):
        polynomial = polys[degree]
        for order in range(degree + 1):
            derivatives.append(polynomial)
            polynomial = derivative(polynomial)
    chosen = None
    for denominator in range(3, 150):
        if chosen is not None:
            break
        for numerator in range(1, denominator):
            if gcd(numerator, denominator) != 1:
                continue
            latitude = Fraction(numerator, denominator)
            if all(evaluate(poly, latitude) != 0 for poly in derivatives):
                chosen = latitude
                break
    assert chosen is not None
    axes = 2 * band + 1
    for degree in range(1, band + 1):
        assert len({m % axes for m in range(-degree, degree + 1)}) == 2 * degree + 1
    print(f"L={band}: verified analyzer ring with {axes} axes, "
          f"CDF inverse norm squared={(2*band-1)*(2*band+1)*(2*band+3)}")

# Native coordinate-axis mounting misses the harmonic x1*x2.
for axis in ((1, 0, 0), (-1, 0, 0), (0, 1, 0),
             (0, -1, 0), (0, 0, 1), (0, 0, -1)):
    assert axis[0] * axis[1] == 0

print("Exact harmonic CDF energies and native blind direction verified.")
