"""Exact local root certificate for square rational polynomial systems."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import prod


@dataclass(frozen=True)
class Certificate:
    radius: Fraction
    residual_bound: Fraction
    contraction_bound: Fraction

    @property
    def image_radius(self):
        return self.residual_bound + self.radius * self.contraction_bound

    @property
    def interior_margin(self):
        return self.radius - self.image_radius

    @property
    def certified(self):
        return self.interior_margin > 0


def _rational(x):
    if not isinstance(x, (int, Fraction)):
        raise TypeError("use int or Fraction for exact rational input")
    return Fraction(x)


def _inverse(matrix):
    n = len(matrix)
    rows = [list(row) + [Fraction(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    for j in range(n):
        pivot = next((i for i in range(j, n) if rows[i][j]), None)
        if pivot is None:
            raise ValueError("Jacobian at the center is singular")
        rows[j], rows[pivot] = rows[pivot], rows[j]
        divisor = rows[j][j]
        rows[j] = [x / divisor for x in rows[j]]
        for i in range(n):
            factor = rows[i][j]
            if i != j and factor:
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def certify(polynomials, center, radius):
    """Certify a unique real zero in the closed infinity-norm box.

    Each polynomial is a dict mapping tuples of nonnegative powers to
    coefficients. All scalars must be ints or Fractions. A singular center
    Jacobian raises ValueError. For an invertible center Jacobian, inspect
    the returned Certificate.certified and its exact rational margins.

    Write R = J(center)^(-1) and T(x) = x - R F(x). A positive interior
    margin implies T maps the box strictly into itself and has Lipschitz
    constant < 1 there. Banach's theorem gives existence and uniqueness
    in this box. An unsuccessful bound leaves the box undecided.
    """
    z = tuple(map(_rational, center))
    r = _rational(radius)
    n = len(z)
    if not n or len(polynomials) != n or r <= 0:
        raise ValueError("require a nonempty square system and positive radius")
    upper = tuple(abs(x) + r for x in z)

    @lru_cache(maxsize=None)
    def values(powers):
        active = [(i, e) for i, e in enumerate(powers) if e]
        at_center = prod(z[i] ** e for i, e in active)
        at_upper = prod(upper[i] ** e for i, e in active)
        return at_center, at_upper

    residual = []
    jacobian = []
    row_variation = []
    for polynomial in polynomials:
        f = Fraction(0)
        gradient = [Fraction(0)] * n
        variation = Fraction(0)
        for powers, coefficient in polynomial.items():
            if (not isinstance(powers, tuple) or len(powers) != n
                    or any(not isinstance(e, int) or e < 0 for e in powers)):
                raise ValueError("invalid monomial exponent tuple")
            coefficient = _rational(coefficient)
            f += coefficient * values(powers)[0]
            for j, exponent in enumerate(powers):
                if not exponent:
                    continue
                reduced = powers[:j] + (exponent - 1,) + powers[j + 1:]
                monomial, majorant = values(reduced)
                factor = coefficient * exponent
                gradient[j] += factor * monomial
                # Expand (z+h)^reduced about z termwise. All nonconstant
                # terms in absolute value sum to at most this difference.
                variation += abs(factor) * (majorant - abs(monomial))
        residual.append(f)
        jacobian.append(gradient)
        row_variation.append(variation)

    inverse = _inverse(jacobian)
    shift = max(abs(sum(a * b for a, b in zip(row, residual))) for row in inverse)
    # R J(z) = I, and row_variation bounds each row sum of |J(x)-J(z)|.
    contraction = max(sum(abs(a) * b for a, b in zip(row, row_variation))
                      for row in inverse)
    return Certificate(r, shift, contraction)
